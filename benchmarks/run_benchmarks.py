#!/usr/bin/env python3
"""Simulation benchmark of wafel (experiments V1-V7 of docs/VALIDATION.md).

    python3 benchmarks/run_benchmarks.py [--quick] [--jobs N] [--only v1,v3] [--outdir DIR]
                                         [--no-figures] [--report]

Writes one tab-separated table per experiment table into --outdir (default
benchmarks/results, or benchmarks/results_quick with --quick), a summary.json, a
run_info.json (timings, versions, grids) and figures into benchmarks/figures (or
benchmarks/figures_quick). Every task is seeded from its design factors, so results are
identical for any --jobs. With --report, docs/VALIDATION.md is regenerated from the
tables afterwards (benchmarks/make_report.py; with --quick the report goes to
results_quick/VALIDATION_quick.md instead, so the full report is never overwritten by a
quick run).

Library calls only (normalise -> estimate_noise -> segment -> fit_and_call); all caller
settings are schema.Config defaults except where an experiment varies one explicitly
(V7: seg_penalty).
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import datetime  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from multiprocessing import get_context  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "src"))

import pandas as pd  # noqa: E402

from wbench import experiments as X  # noqa: E402

#: rough relative cost, used only to start expensive tasks first
_COST = dict(v8=6.0, v2=10.0, v3=2.0, v4=1.6, v5=1.5, v6=1.5, v7=4.0, v1=1.2)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="coarse grids (a few minutes)")
    ap.add_argument("--jobs", type=int, default=1, help="worker processes (default 1)")
    ap.add_argument("--only", default="", help="comma-separated experiments, e.g. v1,v3")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--figdir", default=None)
    ap.add_argument("--no-figures", action="store_true")
    ap.add_argument("--report", action="store_true", help="regenerate docs/VALIDATION.md afterwards")
    args = ap.parse_args(argv)

    suffix = "_quick" if args.quick else ""
    outdir = Path(args.outdir or HERE / f"results{suffix}")
    figdir = Path(args.figdir or HERE / f"figures{suffix}")
    outdir.mkdir(parents=True, exist_ok=True)
    exps = [e.strip() for e in args.only.split(",") if e.strip()] or list(X.GRIDS)
    for e in exps:
        if e not in X.GRIDS:
            ap.error(f"unknown experiment {e!r}; choose from {sorted(X.GRIDS)}")

    tasks = []
    for e in exps:
        for t in X.GRIDS[e](args.quick):
            tasks.append(t)
    for i, t in enumerate(tasks):
        t["task_id"] = i
    order = sorted(range(len(tasks)), key=lambda i: -_COST[tasks[i]["exp"]])
    print(f"{len(tasks)} tasks ({', '.join(f'{e}: {sum(t['exp'] == e for t in tasks)}' for e in exps)}), "
          f"jobs={args.jobs}", flush=True)

    t_start = time.time()
    results: dict[int, dict] = {}
    per_exp_time: dict[str, float] = {e: 0.0 for e in exps}
    done = 0
    if args.jobs > 1:
        ctx = get_context("fork")
        with ctx.Pool(args.jobs, maxtasksperchild=20) as pool:
            for i, out in pool.imap_unordered(_run_indexed, [(i, tasks[i]) for i in order]):
                results[i] = out
                done += 1
                _progress(done, len(tasks), tasks[i], out, t_start, per_exp_time)
    else:
        for i in order:
            _, out = _run_indexed((i, tasks[i]))
            results[i] = out
            done += 1
            _progress(done, len(tasks), tasks[i], out, t_start, per_exp_time)
    wall = time.time() - t_start

    tables: dict[str, list] = {}
    for i in range(len(tasks)):
        for name, rows in results[i].items():
            tables.setdefault(name, []).extend(rows)
    written = []
    for name, rows in sorted(tables.items()):
        df = pd.DataFrame(rows)
        lead = [c for c in ("task_id", "status", "error") if c in df.columns]
        df = df[lead + [c for c in df.columns if c not in lead]].sort_values("task_id", kind="stable")
        p = outdir / f"{name}.tsv"
        df.to_csv(p, sep="\t", index=False, float_format="%.6g")
        written.append(p.name)
    n_err = sum(1 for i in range(len(tasks)) for rows in results[i].values() for r in rows
                if r.get("status") == "error")
    now = datetime.datetime.now().isoformat(timespec="seconds")
    n_by_exp = {e: sum(t["exp"] == e for t in tasks) for e in exps}
    info = dict(
        finished=now, quick=args.quick, jobs=args.jobs, experiments=exps, n_tasks=len(tasks),
        wall_seconds=round(wall, 1), error_rows=n_err, tables=written, python=platform.python_version(),
        machine=platform.machine(), wafel_version=_wafel_version(),
        by_experiment={e: dict(finished=now, n_tasks=n_by_exp[e], jobs=args.jobs, quick=args.quick,
                               cpu_seconds=round(per_exp_time[e], 1)) for e in exps},
    )
    prev = outdir / "run_info.json"
    if prev.exists() and set(exps) != set(X.GRIDS):  # partial rerun: keep the other experiments' entries
        old = json.loads(prev.read_text())
        merged = dict(old.get("by_experiment", {}))
        merged.update(info["by_experiment"])
        info["by_experiment"] = merged
        info["partial_rerun_of"] = exps
    info["n_tasks_all"] = sum(v["n_tasks"] for v in info["by_experiment"].values())
    info["cpu_seconds_all"] = round(sum(v["cpu_seconds"] for v in info["by_experiment"].values()), 1)
    prev.write_text(json.dumps(info, indent=2))
    print(f"wrote {len(written)} tables to {outdir} in {wall:.0f} s wall", flush=True)

    from wbench import summarise
    summ = summarise.summarise(outdir)
    (outdir / "summary.json").write_text(json.dumps(summ, indent=2, default=float))
    if not args.no_figures:
        from wbench import figures
        figdir.mkdir(parents=True, exist_ok=True)
        made = figures.make_all(outdir, figdir)
        print(f"wrote {len(made)} figures to {figdir}", flush=True)
    if args.report:
        import make_report
        out_md = (outdir / "VALIDATION_quick.md") if args.quick else (HERE.parent / "docs" / "VALIDATION.md")
        make_report.main(["--results", str(outdir), "--figdir", str(figdir), "--out", str(out_md)])
    return 0


def _run_indexed(arg):
    i, task = arg
    return i, X.run_task(dict(task))


def _progress(done, n, task, out, t_start, per_exp_time):
    rows = [r for rs in out.values() for r in rs]
    dt = rows[0]["t_task"] if rows else 0.0
    per_exp_time[task["exp"]] = per_exp_time.get(task["exp"], 0.0) + dt
    st = {r.get("status") for r in rows}
    if done % 10 == 0 or done == n or "error" in st:
        print(f"[{done}/{n}] {time.time() - t_start:6.0f}s  {task['exp']} task {task['task_id']} "
              f"{dt:5.1f}s status={','.join(sorted(map(str, st)))}", flush=True)


def _wafel_version() -> str:
    try:
        import wafel
        return getattr(wafel, "__version__", "unknown")
    except Exception:  # noqa: BLE001
        return "unknown"


if __name__ == "__main__":
    sys.exit(main())
