"""Check that the simulator's defaults are unchanged: bins and hap tables of benchmark
tasks (V1 tumour-only and matched, V3, V8 matched, and a V2 hg38 genome) must equal those of another
source tree.

    # 1. tables of the reference tree (wafel 0.2.0 = commit 827e594, as a git worktree)
    PYTHONPATH=/path/to/ref/src:benchmarks python benchmarks/realike/check_defaults.py dump REF_DIR
    # 2. tables of this tree, then the comparison
    python benchmarks/realike/check_defaults.py dump NEW_DIR
    python benchmarks/realike/check_defaults.py compare REF_DIR NEW_DIR

The wbench task runners of the tree being tested build the profiles, so the designs must
not have changed between the trees either.
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if str(HERE.parent) not in sys.path:
    sys.path.append(str(HERE.parent))  # a wbench on PYTHONPATH (another tree) wins

#: (experiment, index into its full grid)
TASKS = [("v1", 5), ("v1", 6), ("v3", 17), ("v8", 4), ("v2", 7)]


def _simulate(task):
    from wafel import simulate as sim
    from wbench import designs
    from wbench import experiments as X
    e = task["exp"]
    if e == "v1":
        g, prof = X._mini_clonal_profile(task["seed"], task["profile"] == "flat")
        m = task["mode"] == "matched"
        return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not m,
                            normal_depth=30.0 if m else None, seed=task["seed"])
    if e == "v2":
        g = sim.genome("hg38")
        rng = np.random.default_rng(task["seed"])
        n_sub = 0 if task["burden"] == "none" else 6
        ccfs = tuple(np.round(rng.uniform(0.15, 0.85, max(n_sub, 1)), 2))
        prof = sim.random_profile(rng, g, n_clonal=20, n_subclonal=n_sub, ccfs=ccfs, wgd=task["wgd"])
        return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=True,
                            seed=task["seed"])
    if e == "v3":
        return X._run_events(task)[2]
    g, prof, _, _ = designs.homdel_genome(task["rep"])
    m = task["mode"] == "matched"
    return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not m,
                        normal_depth=30.0 if m else None, seed=task["seed"])


def dump(outdir: Path) -> None:
    from wbench import experiments as X
    outdir.mkdir(parents=True, exist_ok=True)
    for e, i in TASKS:
        task = X.GRIDS[e](False)[i]
        res = _simulate(task)
        with open(outdir / f"{e}_{i}.pkl", "wb") as fh:
            pickle.dump(dict(task=task, bins=res.bins, hap=res.hap, normal_bins=res.normal_bins,
                             truth=res.truth_segments), fh)
        print(e, i, len(res.bins), len(res.hap), flush=True)


def compare(a: Path, b: Path) -> int:
    bad = 0
    for e, i in TASKS:
        x = pickle.load(open(a / f"{e}_{i}.pkl", "rb"))
        y = pickle.load(open(b / f"{e}_{i}.pkl", "rb"))
        for k in ("bins", "hap", "normal_bins", "truth"):
            if x[k] is None and y[k] is None:
                same = True
            else:
                try:
                    pd.testing.assert_frame_equal(x[k], y[k], check_exact=True)
                    same = True
                except AssertionError:
                    same = False
            n = 0 if x[k] is None else len(x[k])
            print(f"{e} task {i} ({x['task'].get('mode', 'tumour_only')}): {k:12s} rows {n:7d} identical={same}")
            bad += not same
    print("all identical" if bad == 0 else f"{bad} tables differ")
    return int(bad > 0)


if __name__ == "__main__":
    if sys.argv[1] == "dump":
        dump(Path(sys.argv[2]))
    else:
        sys.exit(compare(Path(sys.argv[2]), Path(sys.argv[3])))
