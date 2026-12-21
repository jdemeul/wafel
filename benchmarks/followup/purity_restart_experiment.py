"""Purity over-estimate under a heavy subclonal burden: with and without restarts.

With a third of the genome in subclonal copy-neutral LOH, wafel 0.2.0 fitted purity near
0.79 for a true 0.70 (benchmark V4). This script reproduces the comparison behind the fix
(`Config.purity_restarts`, docs/DESIGN.md section 4.5).

Every genome of benchmark experiments V1, V2, V3, V4 and V6 (364 genomes) is simulated
and segmented once; what the fit needs is kept in one pickle per genome. The fit alone is
then run twice on each: with `purity_restarts=()` (the behaviour before the fix) and with
the defaults.

Run from the repository root (about 25 min on two cores, most of it the simulation):

    python benchmarks/followup/purity_restart_experiment.py --jobs 2

Table written next to this file: purity_restarts.csv, one row per genome and setting
(setting, design factors, true and fitted purity and ploidy, fit class, flags of the
leading solution, false subclonal Mb and segments, events and events detected).

The restart rule was chosen on those 364 genomes, so they cannot show that it holds
elsewhere. `--holdout` runs the same comparison on 208 genomes that played no part in
that choice and writes purity_restarts_holdout.csv (about 15 min on two cores):

- `new_seeds`: the V3 and V4 designs again with replicate numbers 2 and 3, hence new
  seeds (184 genomes);
- `new_designs`: V4-type genomes (nine 20 Mb subclonal gains or copy-neutral LOH) at
  purity 0.5 and 0.85 with cell fractions 0.15, 0.25 and 0.4 (24 genomes).
"""
from __future__ import annotations

import argparse
import pickle
import sys
import tempfile
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # benchmarks/, for wbench

from wafel import fit as wfit  # noqa: E402
from wafel import simulate as sim  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import evaluate as ev  # noqa: E402
from wbench import experiments as ex  # noqa: E402

SETTINGS = {"no_restarts": dict(purity_restarts=()), "restarts": {}}
DESIGN_KEYS = ("set", "exp", "key", "seed", "purity", "depth", "mode", "profile", "wgd", "burden", "type", "ccf",
               "ccfs", "n50", "condition", "design", "rep")


def all_tasks() -> list[dict]:
    out = []
    for name, fn in (("v1", ex.tasks_v1), ("v2", ex.tasks_v2), ("v3", ex.tasks_v3), ("v4", ex.tasks_v4),
                     ("v6", ex.tasks_v6)):
        out += [dict(t, key=f"{name}_{i:03d}", set="benchmark") for i, t in enumerate(fn(False))]
    return out


def holdout_tasks() -> list[dict]:
    """Genomes that played no part in choosing the restart rule (see the module docstring)."""
    out = []
    for i, t in enumerate(ex.tasks_v3(False)):
        rep = t["rep"] + 2
        out.append(dict(t, rep=rep, seed=ex.seed_of("v3", t["type"], t["ccf"], t["depth"], t["purity"], rep),
                        key=f"h3_{i:03d}", set="new_seeds"))
    for i, t in enumerate(ex.tasks_v4(False)):
        rep = t["rep"] + 2
        out.append(dict(t, rep=rep, seed=ex.seed_of("v4", t["n50"], t["type"], rep), key=f"h4_{i:03d}",
                        set="new_seeds"))
    i = 0
    for purity in (0.5, 0.85):
        for n50 in ex.PHASE_N50:
            for typ in ("gain", "cnloh"):
                out.append(dict(exp="v4", n50=n50, type=typ, rep=0, ccfs=[0.15, 0.25, 0.4], copies=3, length_mb=20,
                                depth=30, purity=purity, seed=ex.seed_of("v4_holdout", purity, n50, typ),
                                key=f"hd_{i:03d}", set="new_designs"))
                i += 1
    return out


def simulate(task: dict):
    """(simulation, designed events or None), exactly as the benchmark's runner does."""
    e = task["exp"]
    if e == "v1":
        g, prof = ex._mini_clonal_profile(task["seed"], task["profile"] == "flat")
        matched = task["mode"] == "matched"
        return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not matched,
                            normal_depth=30.0 if matched else None, seed=task["seed"]), None
    if e == "v2":
        g = sim.genome("hg38")
        rng = np.random.default_rng(task["seed"])
        n_sub = 0 if task["burden"] == "none" else 6
        ccfs = tuple(np.round(rng.uniform(0.15, 0.85, max(n_sub, 1)), 2))
        prof = sim.random_profile(rng, g, n_clonal=20, n_subclonal=n_sub, ccfs=ccfs, wgd=task["wgd"])
        return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=True,
                            seed=task["seed"]), None
    if e in ("v3", "v4"):
        _, edf, res, _, _ = ex._run_events(task)
        return res, edf
    kw, _ = ex.V6_CONDITIONS[task["condition"]]
    if task["design"] == "clonal":
        g, prof = ex._mini_clonal_profile(task["seed"], flat=False)
        skw = dict(purity=task["purity"], depth=30.0, tumour_only=True, seed=task["seed"])
        skw.update(kw)
        return sim.simulate(prof, g, **skw), None
    _, edf, res, _, _ = ex._run_events(task, sim_kw=kw)
    return res, edf


def build(args) -> str:
    """Simulate and segment one genome; keep segments, pieces, noise, config and truth."""
    task, cache = args
    path = Path(cache) / f"{task['key']}.pkl"
    if not path.exists():
        res, edf = simulate(task)
        chain = ev.run_chain(res, Config())
        keep = dict(task=task, segs=chain["segs"], pieces=chain["pieces"], noise=chain["noise"],
                    cfg=chain["cfg"], params=res.params, truth=res.truth_segments, edf=edf)
        tmp = path.with_suffix(".tmp")
        with open(tmp, "wb") as fh:
            pickle.dump(keep, fh)
        tmp.rename(path)
    return str(path)


def fit(args) -> dict:
    """fit_and_call on a cached genome under one setting (the fit only)."""
    path, setting = args
    with open(path, "rb") as fh:
        c = pickle.load(fh)
    cfg = replace(c["cfg"], **SETTINGS[setting])
    row = dict({k: c["task"].get(k) for k in DESIGN_KEYS}, setting=setting)
    row["set"] = row["set"] or "benchmark"
    if isinstance(row["ccfs"], (list, tuple)):
        row["ccfs"] = ";".join(map(str, row["ccfs"]))
    fr = wfit.fit_and_call(c["segs"], c["pieces"], c["noise"], cfg)
    m = ev.fit_metrics(fr, c["params"])
    gm = ev.genome_metrics(fr.calls, c["truth"], cfg, exclude=c["edf"])
    row.update({k: m[k] for k in ("true_purity", "true_ploidy", "purity_hat", "ploidy_hat", "fit_ok", "fit_class",
                                  "truth_rank", "rank1_flags", "nonaberrant")})
    row.update(mb_subclonal_fp=gm["mb_subclonal_fp"], n_subclonal_fp=gm["n_subclonal_fp"])
    if c["edf"] is not None:
        det = [ev.event_metrics(fr.calls, e, cfg)["detected"] for _, e in c["edf"].iterrows()]
        row.update(n_events=len(det), n_detected=int(np.sum(det)))
    return row


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--cache", type=Path, default=None, help="directory for the per-genome pickles (default: temporary)")
    ap.add_argument("--outdir", type=Path, default=HERE)
    ap.add_argument("--holdout", action="store_true",
                    help="run the 208 held-out genomes instead and write purity_restarts_holdout.csv")
    args = ap.parse_args()
    tasks = holdout_tasks() if args.holdout else all_tasks()
    name = "purity_restarts_holdout.csv" if args.holdout else "purity_restarts.csv"
    tmp = None
    if args.cache is None:
        tmp = tempfile.TemporaryDirectory(prefix="wafel_purity_")
        args.cache = Path(tmp.name)
    args.cache.mkdir(parents=True, exist_ok=True)
    with Pool(args.jobs) as pool:
        paths = pool.map(build, [(t, str(args.cache)) for t in tasks], chunksize=1)
        rows = pool.map(fit, [(p, s) for s in SETTINGS for p in paths], chunksize=2)
    out = pd.DataFrame(rows)
    out.to_csv(args.outdir / name, index=False)
    restarted = out["rank1_flags"].fillna("").astype(str).str.contains("purity_restart")
    print(out.assign(restarted=restarted).groupby(["set", "exp", "setting"], sort=False).agg(
        genomes=("key", "size"), fits_correct=("fit_ok", "sum"), restarted=("restarted", "sum"),
        false_subclonal_mb=("mb_subclonal_fp", "sum"), events_detected=("n_detected", "sum"),
        events=("n_events", "sum")).round(0).to_string())
    if tmp is not None:
        tmp.cleanup()


if __name__ == "__main__":
    main()
