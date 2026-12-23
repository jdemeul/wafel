"""Depth statistics measured on the real counts, computed the same way on simulated ones.

``gc_wave_corr``: Pearson r between the log depth ratio of 1 Mb windows and their mean
GC, both centred per segment, over segments of 5 Mb or more. Inputs: the normalised bins
of ``normalise.normalise`` (columns chrom, start, gc, ratio, mask) and wafel's segments.
Windows are the 1 Mb grid (start // 1 Mb) within a segment; a window needs 50 or more
unmasked bins with a finite, positive ratio. Also returns the slope (log ratio per unit
GC) and the SD of the centred window GC.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

WINDOW = 1_000_000
MIN_SEG = 5_000_000
MIN_BINS = 50


def gc_wave_corr(bins: pd.DataFrame, segs: pd.DataFrame, min_seg: int = MIN_SEG) -> dict:
    b = bins
    ok = np.isfinite(b["ratio"].to_numpy(float)) & (b["ratio"].to_numpy(float) > 0) & np.isfinite(b["gc"].to_numpy(float))
    if "mask" in b:
        ok &= ~b["mask"].to_numpy(bool)
    b = b[ok]
    rows = []
    for s in segs[(segs["end"] - segs["start"]) >= min_seg].itertuples():
        x = b[(b["chrom"] == s.chrom) & (b["start"] >= s.start) & (b["start"] < s.end)]
        if x.empty:
            continue
        w = x.groupby(x["start"] // WINDOW).agg(r=("ratio", "mean"), gc=("gc", "mean"), n=("ratio", "size"))
        w = w[w["n"] >= MIN_BINS]
        if len(w) < 3:
            continue
        lr = np.log(w["r"].to_numpy())
        g = w["gc"].to_numpy()
        rows.append(np.c_[lr - lr.mean(), g - g.mean()])
    if not rows:
        return dict(gc_r=np.nan, gc_slope=np.nan, gc_sd=np.nan, n_windows=0)
    a = np.vstack(rows)
    r = float(np.corrcoef(a[:, 0], a[:, 1])[0, 1])
    slope = float(np.dot(a[:, 0], a[:, 1]) / np.dot(a[:, 1], a[:, 1]))
    return dict(gc_r=r, gc_slope=slope, gc_sd=float(a[:, 1].std()), lr_sd=float(a[:, 0].std()), n_windows=len(a))
