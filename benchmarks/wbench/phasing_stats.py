"""Phasing-error statistics of haplotagged counts in clonal LOH, as measured on real data.

In clonal LOH at purity 1 every molecule comes from one haplotype, so any molecule with
the other label is a phasing or tagging error. The statistics, fixed here once:

- Region: clonal truth rows with no minor copy (n_min1 = 0, n_maj1 > 0), a heterozygous
  germline, and 3 Mb or more; only hap rows (bin x phase set) whose bin lies wholly
  inside such a row count.
- Window: a 100 kb stretch of the genome grid (start // 100 kb) together with one phase
  set; its tagged molecules are the summed n_h1 + n_h2 of its hap rows. Windows with 20
  or more tagged molecules are evaluable.
- **Mixed window**: an evaluable window in which the minority label holds more than 10%
  of the tagged molecules. (The real-data report does not define the term; 10% is the
  cut it used for 500 kb pieces in the same analysis. Single-molecule errors alone
  rarely reach it: at an error of 1%, a window of 20 molecules has a chance of 0.001 and
  one of 120, typical of LOH at 30x, of 3e-10.)
- **Switches per 10 Mb**: within a phase set, the majority label of consecutive
  evaluable windows that are not mixed is compared; every change counts as one switch.
  Mixed windows are skipped, so a burst of scrambled labels does not count. Denominator:
  the summed distance between the starts of the compared windows.
- **Minor share per phase set**: for every phase set, the smaller of its summed n_h1 and
  n_h2 within the region; pooled over phase sets (sum of minors / sum of tagged).
- **Minor share inside wafel's pieces**: the same on the ``pieces`` table of
  ``segment.segment`` (pieces wholly inside the region), pooled.
- **Minority share by cut** (``minority_by_cut``, as measured on the real counts):
  pieces are phase set by wafel segment, for segments wholly inside clonal LOH truth;
  uncut, or cut into stretches of 500, 50 or 10 kb (by bin start); for each piece the
  smaller of n_h1 and n_h2, pooled over pieces (sum of minorities / sum of tagged).
  Reported for all such segments and for segments of 10 Mb or more.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

WINDOW = 100_000
MIN_MOLECULES = 20
MIXED_MINOR = 0.10
MIN_REGION = 3_000_000


def loh_regions(truth: pd.DataFrame, min_len: int = MIN_REGION) -> pd.DataFrame:
    t = truth
    clonal = ~(t["frac2"].fillna(0.0) > 0)
    het = (t["germ_a"] == 1) & (t["germ_b"] == 1)
    loh = clonal & het & (t["n_min1"] == 0) & (t["n_maj1"] > 0) & ((t["end"] - t["start"]) >= min_len)
    return t.loc[loh, ["chrom", "start", "end"]].reset_index(drop=True)


def _inside(df: pd.DataFrame, reg: pd.DataFrame) -> np.ndarray:
    keep = np.zeros(len(df), bool)
    for chrom, r in reg.groupby("chrom", sort=False):
        sel = np.flatnonzero(df["chrom"].to_numpy() == chrom)
        if sel.size == 0:
            continue
        s = df["start"].to_numpy()[sel]
        e = df["end"].to_numpy()[sel]
        rs, re = r["start"].to_numpy(), r["end"].to_numpy()
        o = np.argsort(rs)
        rs, re = rs[o], re[o]
        k = np.searchsorted(rs, s, side="right") - 1
        ok = (k >= 0) & (e <= re[np.maximum(k, 0)])
        keep[sel[ok]] = True
    return keep


def window_table(hap: pd.DataFrame, reg: pd.DataFrame, window: int = WINDOW) -> pd.DataFrame:
    h = hap[_inside(hap, reg)]
    w = h.assign(win=h["start"] // window)
    return (w.groupby(["chrom", "ps", "win"], sort=True)[["n_h1", "n_h2"]].sum().reset_index())


def phasing_stats(hap: pd.DataFrame, truth: pd.DataFrame, pieces: pd.DataFrame | None = None,
                  window: int = WINDOW, min_mol: float = MIN_MOLECULES, mixed_minor: float = MIXED_MINOR) -> dict:
    reg = loh_regions(truth)
    out = dict(loh_mb=float((reg["end"] - reg["start"]).sum()) / 1e6)
    wt = window_table(hap, reg, window)
    n = (wt["n_h1"] + wt["n_h2"]).to_numpy(float)
    mn = np.minimum(wt["n_h1"], wt["n_h2"]).to_numpy(float)
    ev = n >= min_mol
    mixed = ev & (mn > mixed_minor * n)
    out.update(n_windows=int(ev.sum()), n_mixed=int(mixed.sum()),
               mixed_pct=100.0 * mixed.sum() / max(ev.sum(), 1))
    # switches between consecutive clean windows of one phase set
    clean = wt[ev & ~mixed].assign(maj=lambda d: d["n_h1"] > d["n_h2"])
    n_sw, dist = 0, 0.0
    for _, g in clean.groupby(["chrom", "ps"], sort=False):
        if len(g) < 2:
            continue
        m = g["maj"].to_numpy()
        n_sw += int(np.sum(m[1:] != m[:-1]))
        dist += float(np.diff(g["win"].to_numpy()).sum()) * window
    out.update(n_switches=n_sw, switch_mb=dist / 1e6, switches_per_10mb=10.0 * n_sw / max(dist / 1e6, 1e-9))
    # minor share per phase set
    h = hap[_inside(hap, reg)]
    ps = h.groupby(["chrom", "ps"])[["n_h1", "n_h2"]].sum()
    tot = (ps["n_h1"] + ps["n_h2"]).to_numpy(float)
    pmin = np.minimum(ps["n_h1"], ps["n_h2"]).to_numpy(float)
    out.update(n_phase_sets=int(len(ps)), minor_ps_pct=100.0 * pmin.sum() / max(tot.sum(), 1),
               minor_ps_median_pct=100.0 * float(np.median(pmin / np.maximum(tot, 1))) if len(ps) else np.nan)
    if pieces is not None:
        p = pieces[_inside(pieces, reg)]
        pt = (p["n_h1"] + p["n_h2"]).to_numpy(float)
        pm = np.minimum(p["n_h1"], p["n_h2"]).to_numpy(float)
        out.update(n_pieces=int(len(p)), minor_pieces_pct=100.0 * pm.sum() / max(pt.sum(), 1))
    return out


CUTS = {"uncut": None, "500kb": 500_000, "50kb": 50_000, "10kb": 10_000}


def minority_by_cut(hap: pd.DataFrame, segs: pd.DataFrame, truth: pd.DataFrame, min_seg: int = 0) -> dict:
    reg = loh_regions(truth, min_len=0)
    sg = segs[_inside(segs, reg) & ((segs["end"] - segs["start"]) >= min_seg)][["chrom", "start", "end"]]
    sg = sg.reset_index(drop=True)
    out = {}
    h = hap.copy()
    h["seg"] = -1
    for chrom, g in sg.groupby("chrom", sort=False):
        sel = np.flatnonzero(h["chrom"].to_numpy() == chrom)
        if sel.size == 0:
            continue
        s = h["start"].to_numpy()[sel]
        e = h["end"].to_numpy()[sel]
        o = np.argsort(g["start"].to_numpy())
        gs, ge, gi = g["start"].to_numpy()[o], g["end"].to_numpy()[o], g.index.to_numpy()[o]
        k = np.searchsorted(gs, s, side="right") - 1
        ok = (k >= 0) & (e <= ge[np.maximum(k, 0)])
        h.loc[h.index[sel[ok]], "seg"] = gi[k[ok]]
    h = h[h["seg"] >= 0]
    out["n_segments"] = len(sg)
    out["mb_segments"] = float((sg["end"] - sg["start"]).sum()) / 1e6
    for name, cut in CUTS.items():
        key = ["seg", "ps"] if cut is None else ["seg", "ps", h["start"] // cut]
        a = h.groupby(key)[["n_h1", "n_h2"]].sum()
        tot = float((a["n_h1"] + a["n_h2"]).sum())
        out[f"minority_{name}_pct"] = 100.0 * float(np.minimum(a["n_h1"], a["n_h2"]).sum()) / max(tot, 1.0)
    return out


def phase_set_sizes(hap: pd.DataFrame, phaselets: pd.DataFrame) -> pd.DataFrame:
    """Phase sets by tagged molecules (classes 200-1,000, 1,000-5,000, over 5,000): number
    and median length (Mb), as reported for the real normals."""
    n = hap.groupby(["chrom", "ps"])[["n_h1", "n_h2"]].sum().sum(axis=1).rename("n").reset_index()
    ph = phaselets.assign(len_mb=(phaselets["end"] - phaselets["start"]) / 1e6)[["chrom", "ps", "len_mb"]]
    m = n.merge(ph, on=["chrom", "ps"], how="left")
    rows = []
    for lo, hi in ((200, 1000), (1000, 5000), (5000, np.inf)):
        x = m[(m["n"] >= lo) & (m["n"] < hi)]
        rows.append(dict(cls=f"{lo}-{hi}", n_sets=len(x), median_len_mb=float(x["len_mb"].median()) if len(x) else np.nan))
    return pd.DataFrame(rows)


#: length classes of inverted stretches (kb, inclusive), as reported for the real counts
STRETCH_CLASSES_KB = ((10, 10), (20, 30), (40, 100), (110, 300), (310, 1000), (1010, np.inf))


def stretch_stats(hap: pd.DataFrame, segs: pd.DataFrame, truth: pd.DataFrame, min_piece: float = 200,
                  big_piece: float = 500) -> dict:
    """Structure of label errors in clonal LOH, as measured on the real counts.

    Pieces: phase set by wafel segment, segments wholly inside clonal LOH truth, 200 or
    more tagged molecules. Bins are the 10 kb hap rows of a piece in order; a bin's
    majority is its larger label (ties and empty bins are skipped and do not break a
    run). An inverted stretch is a run of bins whose majority is opposite to the piece's;
    its length is from the start of its first to the end of its last bin.
    - bin_minority_pct: molecules against the majority of their own bin, pooled;
    - stretches_per_mb: stretches per Mb of piece span (first bin start to last bin end);
    - stretch_mol_pct: molecules in stretch bins, of all molecules of the pieces;
    - edge_pct: stretches that include the first or last bin of their piece;
    - len_<class>_pct: share of stretches by length class (STRETCH_CLASSES_KB);
    - pieces_over10_pct: pieces of 500 or more molecules whose minority exceeds 10%, and
      minority_in_over10_pct: their share of all minority molecules of those pieces;
      piece_minority_median_pct: median minority share of those pieces.
    """
    reg = loh_regions(truth, min_len=0)
    sg = segs[_inside(segs, reg)][["chrom", "start", "end"]].reset_index(drop=True)
    h = hap[_inside(hap, sg)].copy()
    # segment of each hap row
    h["seg"] = -1
    for chrom, g in sg.groupby("chrom", sort=False):
        sel = np.flatnonzero(h["chrom"].to_numpy() == chrom)
        o = np.argsort(g["start"].to_numpy())
        gs, gi = g["start"].to_numpy()[o], g.index.to_numpy()[o]
        k = np.searchsorted(gs, h["start"].to_numpy()[sel], side="right") - 1
        h.iloc[sel, h.columns.get_loc("seg")] = gi[np.maximum(k, 0)]
    h = h.sort_values(["seg", "ps", "start"])
    n_bins_min = bin_tot = 0.0
    n_str, span, mol_str, mol_all, n_edge = 0, 0.0, 0.0, 0.0, 0
    lens = []
    pmin, ptot = [], []
    for _, p in h.groupby(["seg", "ps"], sort=False):
        a, b = p["n_h1"].to_numpy(float), p["n_h2"].to_numpy(float)
        tot = a.sum() + b.sum()
        if tot < min_piece:
            continue
        mn = min(a.sum(), b.sum())
        if tot >= big_piece:
            pmin.append(mn)
            ptot.append(tot)
        n_bins_min += np.minimum(a, b).sum()
        bin_tot += tot
        mol_all += tot
        st, en = p["start"].to_numpy(), p["end"].to_numpy()
        span += float(en[-1] - st[0])
        maj_a = a.sum() >= b.sum()
        inv = np.where(a == b, -1, np.where(a > b, (not maj_a), maj_a).astype(int))
        idx = np.flatnonzero(inv >= 0)
        if idx.size == 0:
            continue
        v = inv[idx]
        # runs of v == 1 over informative bins
        edges = np.flatnonzero(np.diff(np.r_[0, v, 0]))
        for r0, r1 in zip(edges[::2], edges[1::2]):
            i0, i1 = idx[r0], idx[r1 - 1]
            n_str += 1
            lens.append((en[i1] - st[i0]) / 1000.0)
            mol_str += (a[i0:i1 + 1] + b[i0:i1 + 1]).sum()
            n_edge += int(r0 == 0 or r1 == v.size)
    lens = np.asarray(lens)
    out = dict(bin_minority_pct=100.0 * n_bins_min / max(bin_tot, 1), stretches_per_mb=n_str / max(span / 1e6, 1e-9),
               n_stretches=n_str, stretch_mol_pct=100.0 * mol_str / max(mol_all, 1),
               edge_pct=100.0 * n_edge / max(n_str, 1))
    for lo, hi in STRETCH_CLASSES_KB:
        name = f"{lo}" if lo == hi else (f"{lo}-{hi:g}" if np.isfinite(hi) else f"over{lo - 10}")
        out[f"len_{name}kb_pct"] = 100.0 * float(np.sum((lens >= lo) & (lens <= hi))) / max(lens.size, 1)
    pmin, ptot = np.asarray(pmin), np.asarray(ptot)
    if ptot.size:
        sh = pmin / ptot
        over = sh > 0.10
        out.update(pieces_over10_pct=100.0 * over.mean(), minority_in_over10_pct=100.0 * pmin[over].sum() / max(pmin.sum(), 1),
                   piece_minority_median_pct=100.0 * float(np.median(sh)), n_pieces_500=int(ptot.size))
    return out
