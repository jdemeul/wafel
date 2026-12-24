"""Gate C1 of 0.3.0, GC part: depth residual in the extreme GC fifths, tumour-only.

For V2 genomes (random hg38 tumours, tumour-only, simulated as the benchmark does),
normalise and segment with and without Config.covariate_refit and measure, over unmasked
autosomal bins of segments of 3 Mb or more, the median of the log depth ratio around the
median of its segment in the lowest and the highest fifth of GC (of the bin, and of GC
over 1 Mb). Table: one row per genome, setting and GC scale.

    python benchmarks/followup/gc_residual.py --every 5 --out gc_residual.csv
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from wafel import normalise as nz, pipeline  # noqa: E402
from wafel import simulate as sim  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import experiments as X  # noqa: E402


def simulate_v2(task):
    g = sim.genome("hg38")
    rng = np.random.default_rng(task["seed"])
    n_sub = 0 if task["burden"] == "none" else 6
    ccfs = tuple(np.round(rng.uniform(0.15, 0.85, max(n_sub, 1)), 2))
    prof = sim.random_profile(rng, g, n_clonal=20, n_subclonal=n_sub, ccfs=ccfs, wgd=task["wgd"])
    return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=True, seed=task["seed"])


def fifths(bins: pd.DataFrame, segs: pd.DataFrame) -> list[dict]:
    b = bins.reset_index(drop=True)
    sidx = nz._segment_index(b, segs.reset_index(drop=True))
    long_seg = (segs["end"] - segs["start"]).to_numpy() >= 3_000_000
    ok = (~b["mask"].to_numpy(bool)) & nz._autosomal(b["chrom"]) & (sidx >= 0) & (b["ratio"].to_numpy(float) > 0)
    ok &= np.where(sidx >= 0, long_seg[np.maximum(sidx, 0)], False)
    ly = np.log(b["ratio"].to_numpy(float))
    res = np.full(len(b), np.nan)
    med = pd.Series(ly[ok]).groupby(sidx[ok]).median()
    res[ok] = ly[ok] - med.reindex(sidx[ok]).to_numpy()
    gc = b["gc"].to_numpy(float)
    gc1 = nz.window_mean(gc, b["n_valid"].to_numpy(float), pd.factorize(b["chrom"])[0],
                         b["start"].to_numpy(np.int64), int(np.median(b["end"] - b["start"])), 1_000_000)
    out = []
    for scale, x in (("bin", gc), ("1mb", gc1)):
        sel = ok & np.isfinite(x)
        q = np.quantile(x[sel], [0.2, 0.8])
        lo = np.median(res[sel & (x <= q[0])])
        hi = np.median(res[sel & (x >= q[1])])
        out.append(dict(scale=scale, low_fifth_pct=100 * (np.exp(lo) - 1), high_fifth_pct=100 * (np.exp(hi) - 1)))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--every", type=int, default=5)
    ap.add_argument("--out", type=Path, default=HERE / "gc_residual.csv")
    a = ap.parse_args()
    rows = []
    tasks = X.tasks_v2(False)[:: a.every]
    for k, t in enumerate(tasks, 1):
        res = simulate_v2(t)
        for refit in (False, True):
            cfg = replace(Config(), covariate_refit=refit)
            bins, noise, segs, _ = pipeline.segment_tables(res.bins, res.hap, cfg, normal_bins=None)
            for r in fifths(bins, segs):
                rows.append(dict(task=k, purity=t["purity"], depth=t["depth"], wgd=t["wgd"], burden=t["burden"],
                                 covariate_refit=refit, **r))
        print(f"{k} of {len(tasks)}", flush=True)
        pd.DataFrame(rows).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
