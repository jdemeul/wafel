"""Fit the cached V9a, V9b and V10 genomes with whatever ``wafel`` is on the import path.

The count tables were simulated once (benchmarks/cache/realike/<set>/, built by
run_benchmarks.py --only v9a,v9b,v10). This script never simulates: a missing cache file
is an error, so every source tree fits exactly the same data. It does not put this
tree's src/ on the path, so with PYTHONPATH pointing at another clone the caller of that
clone is used (the scoring code, benchmarks/wbench, is this tree's):

    PYTHONPATH=/path/to/other/clone/src python benchmarks/realike/fit_cached.py \
        --only v9a,v9b,v10 --set dev --jobs 2 --outdir /some/dir [--config key=value ...]

Writes the same tables as run_benchmarks.py (v9a_genomes.tsv, v9b_genomes.tsv,
v9b_events.tsv, v10_genomes.tsv), a run_info.json with the path and version of the wafel
used, and the summary tables (wbench/realike_summary.py) under OUTDIR/summary/.
``--config`` overrides fields of schema.Config (values parsed as Python literals).
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import ast  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from dataclasses import replace  # noqa: E402
from multiprocessing import get_context  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # benchmarks/, for wbench

import pandas as pd  # noqa: E402

import wafel  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import realike as RL  # noqa: E402
from wbench import realike_summary  # noqa: E402

_CFG = None
_COV = None


def _fit(path):
    return RL.fit_cached(path, _CFG, covariate=_COV)


def main(argv=None) -> int:
    global _CFG, _COV
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--only", default="v9a,v9b,v10")
    ap.add_argument("--set", default="dev", choices=RL.SETS)
    ap.add_argument("--cache-dir", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--config", action="append", default=[], help="Config override key=value")
    ap.add_argument("--covariate", default=None,
                    help="cached covariate track given to the caller as --covariates (e.g. rt_0.9; V9 only)")
    a = ap.parse_args(argv)
    _COV = a.covariate
    over = {}
    for kv in a.config:
        k, v = kv.split("=", 1)
        try:
            over[k] = ast.literal_eval(v)
        except (ValueError, SyntaxError):
            over[k] = v
    _CFG = replace(Config(), **over)
    exps = [e.strip() for e in a.only.split(",") if e.strip()]
    paths = []
    for e in exps:
        for t in RL.GRIDS[e](a.set):
            p = RL.cache_path(t, a.cache_dir)
            if not p.exists():
                ap.error(f"missing cache file {p}; build it with run_benchmarks.py --only {e} --set {a.set}")
            paths.append(p)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    tables: dict[str, list] = {}
    if a.jobs > 1:
        with get_context("fork").Pool(a.jobs, maxtasksperchild=10) as pool:
            res = pool.map(_fit, paths, chunksize=1)
    else:
        res = [_fit(p) for p in paths]
    for r in res:
        for k, rows in r.items():
            tables.setdefault(k, []).extend(rows)
    for k, rows in tables.items():
        pd.DataFrame(rows).to_csv(out / f"{k}.tsv", sep="\t", index=False, float_format="%.6g")
    info = dict(wafel_file=wafel.__file__, wafel_version=getattr(wafel, "__version__", "unknown"),
                set=a.set, experiments=exps, n_genomes=len(paths), config_overrides=over, covariate=a.covariate,
                cache_dir=str(a.cache_dir or RL.CACHE_DIR), wall_seconds=round(time.time() - t0, 1), jobs=a.jobs)
    (out / "run_info.json").write_text(json.dumps(info, indent=2, default=str))
    realike_summary.write(out)
    print(f"fitted {len(paths)} genomes in {info['wall_seconds']} s with {wafel.__file__}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
