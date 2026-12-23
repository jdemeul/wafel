"""The parsimony tie-break with and without moves to a higher ploidy (gate R1 of 0.3.0).

`Config.parsimony_tiebreak` decides which accepted solutions within 10% of the smallest
distance the tie-break may move to the front for calling less of the genome subclonal:
"any" (wafel 0.2.0), "down" (only a ploidy of at most 1.25 times the leader's) or "off".
This script fits the cached genomes of the purity restart experiment
(`purity_restart_experiment.py --cache DIR`, with and without `--holdout`) under all
three settings. Nothing is simulated or segmented again: the segments, pieces and noise
of each pickle are fitted as they are, with the pickled Config and only
`parsimony_tiebreak` changed.

Run from the repository root (about 10 min per setting and 572 genomes, one process):

    python benchmarks/followup/ranking_rule_experiment.py \
        --cache CHAINS_DIR --cache HOLDOUT_DIR --jobs 1

Table written next to this file: ranking_rule.csv, one row per genome and setting, with
the columns of purity_restarts.csv (`set` is "benchmark", "new_seeds" or "new_designs")
and three more: `tiebreak_fired` (some listed solution carries `fewer_subclonal`),
`frac_subclonal_hat` (of the leading solution) and `fit_seconds`.
"""
from __future__ import annotations

import argparse
import pickle
import sys
import time
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # benchmarks/, for wbench

from wafel import fit as wfit  # noqa: E402
from wbench import evaluate as ev  # noqa: E402

SETTINGS = ("any", "down", "off")
DESIGN_KEYS = ("set", "exp", "key", "seed", "purity", "depth", "mode", "profile", "wgd", "burden", "type", "ccf",
               "ccfs", "n50", "condition", "design", "rep")


def fit_one(args) -> dict:
    """fit_and_call on a cached genome with one value of parsimony_tiebreak."""
    path, setting = args
    with open(path, "rb") as fh:
        c = pickle.load(fh)
    cfg = replace(c["cfg"], parsimony_tiebreak=setting)
    row = dict({k: c["task"].get(k) for k in DESIGN_KEYS}, setting=setting)
    row["set"] = row["set"] or "benchmark"
    if isinstance(row["ccfs"], (list, tuple)):
        row["ccfs"] = ";".join(map(str, row["ccfs"]))
    t0 = time.perf_counter()
    fr = wfit.fit_and_call(c["segs"], c["pieces"], c["noise"], cfg)
    row["fit_seconds"] = round(time.perf_counter() - t0, 2)
    m = ev.fit_metrics(fr, c["params"])
    gm = ev.genome_metrics(fr.calls, c["truth"], cfg, exclude=c["edf"])
    row.update({k: m[k] for k in ("true_purity", "true_ploidy", "purity_hat", "ploidy_hat", "fit_ok", "fit_class",
                                  "truth_rank", "rank1_flags", "nonaberrant")})
    row.update(mb_subclonal_fp=gm["mb_subclonal_fp"], n_subclonal_fp=gm["n_subclonal_fp"])
    if c["edf"] is not None:
        det = [ev.event_metrics(fr.calls, e, cfg)["detected"] for _, e in c["edf"].iterrows()]
        row.update(n_events=len(det), n_detected=int(np.sum(det)))
    row["tiebreak_fired"] = bool(fr.solutions["flags"].astype(str).str.contains("fewer_subclonal").any())
    row["frac_subclonal_hat"] = float(fr.solutions["frac_subclonal"].iloc[0])
    return row


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache", type=Path, action="append", required=True,
                    help="directory of per-genome pickles (repeat for several)")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--settings", nargs="+", default=list(SETTINGS), choices=SETTINGS)
    ap.add_argument("--out", type=Path, default=HERE / "ranking_rule.csv")
    args = ap.parse_args()
    paths = sorted(str(p) for d in args.cache for p in Path(d).glob("*.pkl"))
    if not paths:
        raise SystemExit("no pickles found in " + ", ".join(map(str, args.cache)))
    jobs = [(p, s) for s in args.settings for p in paths]
    if args.jobs > 1:
        with Pool(args.jobs) as pool:
            rows = pool.map(fit_one, jobs, chunksize=2)
    else:
        rows = []
        for i, j in enumerate(jobs, 1):
            rows.append(fit_one(j))
            if i % 50 == 0:
                print(f"{i} of {len(jobs)} fits", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)
    print(out.groupby(["set", "exp", "setting"], sort=False).agg(
        genomes=("key", "size"), fits_correct=("fit_ok", "sum"), tiebreak_fired=("tiebreak_fired", "sum"),
        false_subclonal_mb=("mb_subclonal_fp", "sum")).round(0).to_string())


if __name__ == "__main__":
    main()
