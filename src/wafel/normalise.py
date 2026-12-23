"""Depth normalisation, masking and noise estimation (docs/DESIGN.md, 4.3).

``normalise`` adds ``expected``, ``ratio`` (= depth / expected, autosomal median 1),
``mask`` and ``n_reads_normal`` to the bins table. ``estimate_noise`` estimates the
depth overdispersion ``kappa`` and the dispersion factor ``phi_b`` of haplotagged
molecule fractions.

GC correction and copy-number confounding
------------------------------------------
The GC curve is fitted on depth divided by a running median of the GC-corrected depth
(1 Mb window, per chromosome, unmasked bins only), iterated: the running median removes
the copy-number level (robust to breakpoints), and because it is taken of the already
corrected depth it does not absorb GC variation at the isochore scale, so the curve
converges to the full GC effect. The curve itself is the median of that ratio in GC
quantile strata, smoothed and interpolated; it is fitted on unmasked autosomal bins.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

from wafel.schema import Config
from wafel.segment import is_sex_chrom

# --------------------------------------------------------------------------- #
# named constants
# --------------------------------------------------------------------------- #
#: number of GC quantile strata for the GC curve (about 6,000 autosomal bins per
#: stratum at 10 kb, so each median is precise to well under 1%)
_GC_STRATA = 50
#: ... but at least this many fit bins per stratum, so small genomes get fewer strata
_GC_MIN_BINS_PER_STRATUM = 100
#: below this many strata (500 fit bins) no GC curve is fitted (warning, no correction)
_GC_MIN_STRATA = 5
#: extra strata of this many bins in each tail (4 per tail, finer than the 2% quantile
#: strata): the GC response is steepest at the extremes, where wide strata under-correct
_GC_TAIL_BINS = 100
_GC_TAIL_STRATA = 4
#: knots per local quadratic when smoothing the GC curve (odd)
_GC_SMOOTH_KNOTS = 7
#: running-median window used to remove the copy-number level before fitting GC
_GC_RUNMED_BP = 1_000_000
#: (level, GC curve) refits stop when the curve, evaluated on a fixed grid of GC values
#: between the 1st and 99th percentile of the fitted bins, changes by less than this
#: (relative). The grid excludes the extrapolated extremes, where single bins made the
#: maximum over all bins oscillate. The error shrinks geometrically by the fraction of
#: GC variance slower than the running-median window, so a few to ten iterations are
#: needed; after _GC_DAMP_AFTER iterations updates are damped (geometric mean of old and
#: new curve), and after _GC_MAX_ITER the last curve is kept with a warning.
_GC_TOL = 1e-3
_GC_DAMP_AFTER = 10
_GC_MAX_ITER = 30
_GC_CHECK_GRID = 25
#: a normal bin is an outlier when its GC-corrected depth deviates from its local
#: running median by more than this many robust SDs (germline CNVs, collapsed repeats);
#: at 30x a bin's relative SD is about 0.2, so this flags only gross artefacts
_NORMAL_OUTLIER_Z = 6.0
#: in the matched normal, a sex-chromosome region below this fraction of the autosomal
#: level is treated as one germline copy (between 0.5 and 1 on the log scale)
_HALF_COPY_LEVEL = 0.71
#: ... and below this as absent from the germline (Y in a female): expected depth 0
_ABSENT_LEVEL = 0.15
#: super-bin width for the noise estimates (several read lengths, so neighbours share
#: few molecules)
_SUPERBIN_BP = 100_000
#: MAD -> SD for a normal distribution
_MAD_TO_SD = 1.4826
#: E[L^3] / (E[L^2] E[L]) of aligned read lengths; exp(2 sigma^2) = 1.13 for a lognormal
#: with sigma = 0.25, typical of size-selected HiFi libraries (enters a ~10% correction)
_LEN_MOMENT_RATIO = 1.13
#: super-bins of one phase set need this many tagged molecules each for the phi_b
#: estimate (normal approximation to the binomial difference)
_MIN_TAGGED_SUPERBIN = 20.0
#: minimum number of adjacent phased super-bin pairs for a phi_b estimate
_MIN_PAIRS_HAP = 10
#: infer_sex: Y present if its median depth per base exceeds this fraction of autosomes
_Y_PRESENT = 0.2
#: infer_sex: X is one copy if its median depth per base is below this fraction ...
_X_ONE_COPY = 0.75
#: ... and its haplotagged fraction is below this fraction of the autosomal one
_X_TAGGED_REL = 0.2


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _autosomal(chrom: pd.Series) -> np.ndarray:
    return np.array([is_sex_chrom(c) is None for c in chrom])


def _running_median(values: np.ndarray, groups: np.ndarray, sel: np.ndarray, window: int) -> np.ndarray:
    """Running median of values[sel] within each group (chromosome); NaN elsewhere."""
    out = np.full(values.size, np.nan)
    window = max(3, window | 1)
    for g in np.unique(groups[sel]):
        idx = np.flatnonzero(sel & (groups == g))
        out[idx] = median_filter(values[idx], size=min(window, (idx.size | 1)), mode="nearest")
    return out


def _fit_curve(y: np.ndarray, gc: np.ndarray, fit: np.ndarray) -> tuple[np.ndarray, np.ndarray] | None:
    """Medians of y in GC strata: knots (gc, value); None if too few bins.

    Strata are GC quantiles (up to ``_GC_STRATA``, at least
    ``_GC_MIN_BINS_PER_STRATUM`` bins each) plus finer strata of ``_GC_TAIL_BINS`` bins
    in each tail. Knot values are smoothed by local weighted quadratic fits.
    """
    g, v = gc[fit], y[fit]
    ok = np.isfinite(g) & np.isfinite(v)
    g, v = g[ok], v[ok]
    n_strata = min(_GC_STRATA, g.size // _GC_MIN_BINS_PER_STRATUM)
    if n_strata < _GC_MIN_STRATA:
        return None
    q = np.linspace(0, 1, n_strata + 1)
    tail = _GC_TAIL_BINS / g.size * np.arange(1, _GC_TAIL_STRATA + 1)
    tail = tail[tail <= q[1] - _GC_TAIL_BINS / g.size]  # every tail stratum >= _GC_TAIL_BINS
    q = np.unique(np.r_[q, tail, 1 - tail])
    edges = np.quantile(g, q)
    ns = q.size - 1
    k = np.clip(np.searchsorted(edges, g, side="right") - 1, 0, ns - 1)
    order = np.argsort(k, kind="stable")
    bounds = np.searchsorted(k[order], np.arange(ns + 1))
    spans = [(a, b) for a, b in zip(bounds[:-1], bounds[1:]) if b > a]
    xs = np.array([np.median(g[order[a:b]]) for a, b in spans])
    ys = np.array([np.median(v[order[a:b]]) for a, b in spans])
    ws = np.array([b - a for a, b in spans], float)
    sm = _local_quadratic(xs, ys, ws)
    xs, idx = np.unique(xs, return_index=True)
    return xs, sm[idx]


def _local_quadratic(xs: np.ndarray, ys: np.ndarray, ws: np.ndarray) -> np.ndarray:
    """Smooth knot values by a weighted quadratic fit over the _GC_SMOOTH_KNOTS nearest
    knots (by index) of each knot; handles the unequal spacing of the tail strata."""
    n = xs.size
    half = _GC_SMOOTH_KNOTS // 2
    out = ys.copy()
    if n < _GC_SMOOTH_KNOTS:
        return out
    for i in range(n):
        lo = min(max(i - half, 0), n - _GC_SMOOTH_KNOTS)
        sl = slice(lo, lo + _GC_SMOOTH_KNOTS)
        coef = np.polyfit(xs[sl] - xs[i], ys[sl], 2, w=np.sqrt(ws[sl]))
        out[i] = coef[-1]
    return out


def _eval_curve(gc: np.ndarray, xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
    """Piecewise-linear curve through the knots, extrapolated linearly from the end
    knots (the outer strata are wide, so a flat extrapolation under-corrects them),
    and kept within [0.5, 2] x the end-knot value."""
    out = np.interp(gc, xs, ys)
    lo, hi = gc < xs[0], gc > xs[-1]
    s_lo = (ys[1] - ys[0]) / (xs[1] - xs[0])
    s_hi = (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
    out[lo] = np.clip(ys[0] + s_lo * (gc[lo] - xs[0]), 0.5 * ys[0], 2 * ys[0])
    out[hi] = np.clip(ys[-1] + s_hi * (gc[hi] - xs[-1]), 0.5 * ys[-1], 2 * ys[-1])
    return out


def _gc_correct(depth_density, gc, chrom_codes, fit, sel, bin_size, what="tumour"):
    """Per-bin GC factor (median 1 over fit bins) for depth per valid base.

    Never raises on non-convergence: warns and keeps the last (damped) curve. With too
    few fit bins for a curve, warns and returns no correction (all ones).
    """
    window = int(round(_GC_RUNMED_BP / bin_size))
    curve = np.ones(depth_density.size)
    gfit = gc[fit & np.isfinite(gc)]
    if gfit.size == 0:
        warnings.warn(f"no bins to fit the {what} GC curve: GC correction skipped", stacklevel=3)
        return curve
    check = np.linspace(*np.quantile(gfit, [0.01, 0.99]), _GC_CHECK_GRID)
    old_c = np.ones(check.size)
    for it in range(_GC_MAX_ITER):
        with np.errstate(invalid="ignore", divide="ignore"):
            level = _running_median(depth_density / curve, chrom_codes, sel, window)
            y = depth_density / level
        knots = _fit_curve(y, gc, fit & (level > 0))
        if knots is None:
            warnings.warn(f"too few bins ({int(fit.sum())}) to fit the {what} GC curve: "
                          "GC correction skipped", stacklevel=3)
            return np.ones(depth_density.size)
        xs, ys = knots
        new = _eval_curve(gc, xs, ys)
        ref = np.nanmedian(new[fit])
        new /= ref
        new_c = _eval_curve(check, xs, ys) / ref
        if it >= _GC_DAMP_AFTER:
            new = np.sqrt(new * curve)
            new_c = np.sqrt(new_c * old_c)
        change = np.max(np.abs(new_c / old_c - 1.0))
        curve, old_c = new, new_c
        if change < _GC_TOL:
            return curve
    warnings.warn(f"{what} GC curve did not converge in {_GC_MAX_ITER} iterations "
                  f"(last relative change {change:.2g}); keeping the last curve", stacklevel=3)
    return curve


def _blacklist_mask(bins: pd.DataFrame, blacklist: pd.DataFrame) -> np.ndarray:
    out = np.zeros(len(bins), bool)
    for c, grp in blacklist.groupby("chrom"):
        idx = np.flatnonzero((bins.chrom == c).to_numpy())
        if idx.size == 0:
            continue
        st = bins.start.to_numpy()[idx]
        en = bins.end.to_numpy()[idx]
        i0 = np.searchsorted(en, grp.start.to_numpy(), side="right")
        i1 = np.searchsorted(st, grp.end.to_numpy(), side="left")
        diff = np.zeros(idx.size + 1, int)
        np.add.at(diff, i0, 1)
        np.add.at(diff, i1, -1)
        out[idx] = np.cumsum(diff)[:-1] > 0
    return out


def _check_aligned(a: pd.DataFrame, b: pd.DataFrame, what: str) -> None:
    if len(a) != len(b) or not (
        (a.chrom.to_numpy() == b.chrom.to_numpy()).all()
        and (a.start.to_numpy() == b.start.to_numpy()).all()
    ):
        raise ValueError(f"{what} bins are not aligned with the tumour bins")


# --------------------------------------------------------------------------- #
# public API
# --------------------------------------------------------------------------- #
def normalise(
    bins: pd.DataFrame,
    normal_bins: pd.DataFrame | None = None,
    pon: pd.DataFrame | None = None,
    cfg: Config | None = None,
    blacklist: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Return a copy of ``bins`` with ``expected``, ``ratio`` and ``mask``.

    Mask: n_valid / bin length < cfg.min_valid_frac; low-MAPQ fraction >
    cfg.max_lowmapq_frac; expected depth zero (or not finite); blacklist overlap; with a
    normal, bins where the normal's GC-corrected depth is a gross outlier.

    Expected depth is proportional to n_valid x tumour GC curve, times (with a normal in
    ``ratio`` mode) the normal's GC-corrected depth expressed per diploid genome (male X
    and Y non-PAR levels, detected from the normal itself, are doubled; regions absent
    from the normal get expected 0), times (with ``pon``: chrom, start, end, expected)
    the panel's expected depth relative to its autosomal median. ``ratio`` = depth /
    expected has an unmasked autosomal median of 1.
    """
    cfg = cfg or Config()
    out = bins.reset_index(drop=True).copy()
    n = len(out)
    blen = (out.end - out.start).to_numpy(float)
    bin_size = int(np.median(blen))
    n_valid = out.n_valid.to_numpy(float)
    gc = out.gc.to_numpy(float)
    chrom_codes = pd.factorize(out.chrom)[0]
    auto = _autosomal(out.chrom)

    tot = (out.n_reads + out.n_lowmapq).to_numpy(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        lowmap = np.where(tot > 0, out.n_lowmapq.to_numpy(float) / tot, 0.0)
    mask = (n_valid / blen < cfg.min_valid_frac) | (lowmap > cfg.max_lowmapq_frac)
    if blacklist is not None and len(blacklist):
        mask |= _blacklist_mask(out, blacklist)
    use_gc = bool(np.isfinite(gc[n_valid > 0]).any())
    if use_gc:
        mask |= ~np.isfinite(gc)
    else:
        warnings.warn("no GC content in bins (count run without a reference): "
                      "GC correction skipped", stacklevel=2)

    pon_f = np.ones(n)
    if pon is not None:
        p = out[["chrom", "start", "end"]].merge(pon[["chrom", "start", "end", "expected"]],
                                                 on=["chrom", "start", "end"], how="left")
        pv = p.expected.to_numpy(float)
        ref = np.nanmedian(pv[auto & ~mask & (pv > 0)])
        pon_f = np.nan_to_num(pv / ref, nan=0.0)

    with np.errstate(invalid="ignore", divide="ignore"):
        dens_t = out.depth.to_numpy(float) / n_valid / pon_f
    fit = auto & ~mask & (pon_f > 0)
    curve_t = (_gc_correct(dens_t, gc, chrom_codes, fit, ~mask & (pon_f > 0), bin_size)
               if use_gc else np.ones(n))
    exp_raw = n_valid * curve_t * pon_f

    if normal_bins is not None:
        nb = normal_bins.reset_index(drop=True)
        _check_aligned(out, nb, "normal")
        with np.errstate(invalid="ignore", divide="ignore"):
            dens_n = nb.depth.to_numpy(float) / n_valid
        curve_n = _gc_correct(dens_n, gc, chrom_codes, fit, ~mask, bin_size, "normal") if use_gc else np.ones(n)
        nc = dens_n / curve_n
        level = _running_median(nc, chrom_codes, ~mask, int(round(_GC_RUNMED_BP / bin_size)))
        ref = np.nanmedian(nc[fit])
        with np.errstate(invalid="ignore", divide="ignore"):
            resid = nc / level - 1.0
        sd = _MAD_TO_SD * np.nanmedian(np.abs(resid[fit] - np.nanmedian(resid[fit])))
        mask |= ~mask & (np.abs(resid) > _NORMAL_OUTLIER_Z * sd)
        rel = level / ref
        sexc = ~auto
        germ = np.where(sexc & (rel < _HALF_COPY_LEVEL), 0.5, 1.0)
        absent = sexc & ~(rel >= _ABSENT_LEVEL)
        if cfg.normal_mode == "ratio":
            with np.errstate(invalid="ignore", divide="ignore"):
                exp_raw = curve_t * (nc / ref) * n_valid / germ * pon_f
            exp_raw[absent] = 0.0
        elif cfg.normal_mode != "mask":
            raise ValueError(f"unknown normal_mode {cfg.normal_mode!r}")

    exp_raw = np.where(np.isfinite(exp_raw), exp_raw, 0.0)
    mask |= ~(exp_raw > 0)
    depth = out.depth.to_numpy(float)
    sel = auto & ~mask
    if not sel.any():
        raise ValueError("no unmasked autosomal bins")
    with np.errstate(invalid="ignore", divide="ignore"):
        med = np.median(depth[sel] / exp_raw[sel])
    if not med > 0:
        raise ValueError("median autosomal depth ratio is zero")
    expected = exp_raw * med
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.where(expected > 0, depth / expected, np.nan)
    out["expected"] = expected
    out["ratio"] = ratio
    out["mask"] = mask
    # the normal's molecules enter the ratio's sampling error only in ratio mode
    out["n_reads_normal"] = (normal_bins.n_reads.to_numpy(float)
                             if normal_bins is not None and cfg.normal_mode == "ratio"
                             else np.full(n, np.nan))
    out.attrs.update(dict(gc_corrected=use_gc, normal_mode=(cfg.normal_mode if normal_bins is not None else None),
                          pon=pon is not None, n_masked=int(mask.sum())))
    return out


def infer_sex(bins: pd.DataFrame, normal_bins: pd.DataFrame | None = None) -> str:
    """Guess "XX" or "XY" from depth and haplotagging on the sex chromosomes.

    Heuristic, on the normal when given (germline), else on the tumour:
    1. Y present (median depth per valid base on Y > 0.2 x autosomal) -> "XY".
    2. Else X looks single-copy (median depth per base < 0.75 x autosomal) and nearly
       untaggable (tagged fraction < 0.2 x autosomal, i.e. no hets) -> "XY".
    3. Else "XX".
    Tumour-only, a male tumour that lost Y is still called XY by rule 2; a female tumour
    with high-purity whole-X LOH and loss looks like rule 2 and is miscalled XY.
    """
    b = (normal_bins if normal_bins is not None else bins).reset_index(drop=True)
    ok = (b.n_valid > 0).to_numpy()
    with np.errstate(invalid="ignore", divide="ignore"):
        dens = (b.depth / b.n_valid).to_numpy(float)
        tagged = ((b.n_h1 + b.n_h2) / b.n_reads).to_numpy(float)
    kind = np.array([is_sex_chrom(c) or "A" for c in b.chrom])
    a_sel = ok & (kind == "A")
    if not a_sel.any():
        raise ValueError("no autosomal bins")
    auto_d = np.median(dens[a_sel])
    y_sel = ok & (kind == "Y")
    if y_sel.any() and np.median(dens[y_sel]) > _Y_PRESENT * auto_d:
        return "XY"
    x_sel = ok & (kind == "X")
    if not x_sel.any():
        return "XX"
    x_rel = np.median(dens[x_sel]) / auto_d
    t_auto = np.nanmedian(tagged[a_sel])
    t_x = np.nanmedian(tagged[x_sel])
    if x_rel < _X_ONE_COPY and not (t_x >= _X_TAGGED_REL * t_auto):
        return "XY"
    return "XX"


def estimate_noise(bins: pd.DataFrame, hap: pd.DataFrame, cfg: Config | None = None) -> dict:
    """Estimate kappa (depth) and phi_b (haplotype fraction) from adjacent super-bins.

    Returns {"kappa", "phi_b", "rho_bb", ...diagnostics}; ``rho_bb`` is the fixed prior
    ``cfg.rho_bb`` (not estimated).

    kappa: for adjacent fully-unmasked 100 kb super-bins of one chromosome,
    d = (r1 - r2) / (rbar sqrt(1/n1 + 1/n2 [+ 1/m1 + 1/m2])) (m = the normal's molecules,
    in ratio mode, ``n_reads_normal``) has variance kappa (1 - c) when both share a
    copy-number state, so kappa = (1.4826 MAD(d))^2 / (1 - c). The correction
    c = E[L^3] / (2 W E[L^2]) (about 0.085 for 15 kb reads and W = 100 kb) has two
    parts: molecules straddling a window edge make neighbours covary by E[L^3]/6 per
    unit rate (first-order correlation E[L^3] / (6 W E[L^2])), AND they lower each
    window's own variance below W E[L^2] by E[L^3]/3 (two edges, E[L^3]/6 each), whereas
    kappa must describe long segments (variance kappa / n, kappa = E[L^2] / E[L]^2).
    Var(d) is therefore 2 (W E[L^2] - E[L^3]/3 - E[L^3]/6) = 2 W E[L^2] (1 - c).
    E[L^3]/E[L^2] is approximated by Lbar x 1.13, Lbar = depth / molecules.

    phi_b: for adjacent super-bins within one phase set, each with >= 20 tagged
    molecules, z = (f1 - f2) / sqrt(p (1 - p) (1/n1 + 1/n2)) (p pooled);
    phi_b = (1.4826 MAD(z))^2, floored at cfg.phi_min. With too few such pairs (no or
    sparse haplotagging) phi_b is the floor and a warning is issued.
    """
    cfg = cfg or Config()
    b = bins.reset_index(drop=True)
    for c in ("expected", "mask"):
        if c not in b.columns:
            raise ValueError("bins must be normalised first")
    bin_size = int(np.median((b.end - b.start).to_numpy()))
    k = max(1, int(round(_SUPERBIN_BP / bin_size)))
    chrom_codes = pd.factorize(b.chrom)[0]
    sb = b.start.to_numpy(np.int64) // (k * bin_size)
    n_norm = (b.n_reads_normal.to_numpy(float) if "n_reads_normal" in b.columns
              else np.full(len(b), np.nan))
    g = pd.DataFrame({"c": chrom_codes, "sb": sb, "depth": b.depth.to_numpy(float),
                      "expected": b.expected.to_numpy(float), "n": b.n_reads.to_numpy(float),
                      "m": n_norm, "bad": b["mask"].to_numpy(bool), "one": 1})
    agg = g.groupby(["c", "sb"], sort=True).agg(
        depth=("depth", "sum"), expected=("expected", "sum"), n=("n", "sum"),
        m=("m", lambda v: v.sum(min_count=1)), bad=("bad", "any"), cnt=("one", "sum"))
    agg = agg[(~agg.bad) & (agg.cnt == k) & (agg.n > 0)].reset_index()
    r = (agg.depth / agg.expected).to_numpy()
    cc, sbb, nn = agg.c.to_numpy(), agg.sb.to_numpy(), agg.n.to_numpy()
    mm = agg.m.to_numpy(float)
    pair = (cc[1:] == cc[:-1]) & (sbb[1:] == sbb[:-1] + 1)
    r1, r2 = r[:-1][pair], r[1:][pair]
    inv = 1 / nn[:-1][pair] + 1 / nn[1:][pair]
    m1, m2 = mm[:-1][pair], mm[1:][pair]
    with np.errstate(invalid="ignore", divide="ignore"):
        inv_m = np.where(np.isfinite(m1) & np.isfinite(m2) & (m1 > 0) & (m2 > 0),
                         1 / m1 + 1 / m2, 0.0)
    rbar = 0.5 * (r1 + r2)
    okp = rbar > 0
    d = (r1 - r2)[okp] / (rbar[okp] * np.sqrt(inv[okp] + inv_m[okp]))
    if d.size < 10:
        raise ValueError("too few adjacent super-bin pairs to estimate kappa")
    kappa_mad = float((_MAD_TO_SD * np.median(np.abs(d - np.median(d)))) ** 2)
    lbar = float(agg.depth.sum() / agg.n.sum())
    corr = lbar * _LEN_MOMENT_RATIO / (2.0 * k * bin_size)
    kappa_raw = kappa_mad / (1.0 - corr)

    # phi_b: haplotype-fraction dispersion between adjacent super-bins of one phase set
    phi_raw, n_hpairs = np.nan, 0
    if len(hap):
        good = pd.DataFrame({"c": cc, "sb": sbb, "good": True})
        hb = hap.merge(b[["chrom", "start"]].assign(c=chrom_codes, bad=b["mask"].to_numpy(bool)),
                       on=["chrom", "start"], how="inner")
        hb = hb[~hb.bad]
        hb = hb.assign(sb=hb.start.to_numpy(np.int64) // (k * bin_size), n=hb.n_h1 + hb.n_h2)
        ha = hb.groupby(["c", "ps", "sb"], sort=True).agg(a=("n_h1", "sum"), n=("n", "sum")).reset_index()
        ha = ha[ha.n >= _MIN_TAGGED_SUPERBIN].merge(good, on=["c", "sb"], how="inner")
        ha = ha.sort_values(["c", "ps", "sb"]).reset_index(drop=True)
        if len(ha) > 1:
            hc, hps, hsb = ha.c.to_numpy(), ha.ps.to_numpy(), ha.sb.to_numpy()
            hp = (hc[1:] == hc[:-1]) & (hps[1:] == hps[:-1]) & (hsb[1:] == hsb[:-1] + 1)
            n_hpairs = int(hp.sum())
            if n_hpairs >= _MIN_PAIRS_HAP:
                a1, n1 = ha.a.to_numpy()[:-1][hp], ha.n.to_numpy()[:-1][hp]
                a2, n2 = ha.a.to_numpy()[1:][hp], ha.n.to_numpy()[1:][hp]
                p = (a1 + a2) / (n1 + n2)
                v = np.clip(p * (1 - p), 1e-6, None)
                z = (a1 / n1 - a2 / n2) / np.sqrt(v * (1 / n1 + 1 / n2))
                phi_raw = float((_MAD_TO_SD * np.median(np.abs(z - np.median(z)))) ** 2)
    if np.isfinite(phi_raw):
        phi_b = max(phi_raw, cfg.phi_min)
    else:
        phi_b = cfg.phi_min
        warnings.warn(f"too few phased super-bin pairs ({n_hpairs}) to estimate phi_b; "
                      "using its floor", stacklevel=2)
    return dict(kappa=max(kappa_raw, cfg.kappa_min), phi_b=phi_b, rho_bb=cfg.rho_bb,
                kappa_raw=kappa_raw, kappa_mad=kappa_mad, kappa_corr=corr, phi_b_raw=phi_raw,
                n_pairs_depth=int(d.size), n_pairs_hap=n_hpairs, superbin_bp=k * bin_size,
                mean_aligned_len=lbar, ratio_mode=bool(np.any(inv_m > 0)))


# --------------------------------------------------------------------------- #
# covariates fitted within segments (Config.covariate_refit, docs/DESIGN.md 4.3)
# --------------------------------------------------------------------------- #
#: GC is also used averaged over this centred window (ASCAT corrects GC at several
#: scales: GC content is correlated over megabases and so is its effect on depth)
COV_GC_WINDOW_BP = 1_000_000
#: covariates are fitted on window means of this width, where the sampling SD of the
#: depth ratio (about 3% at 30x) no longer dominates the effects sought (a few %)
COV_WINDOW_BP = 1_000_000
#: a window enters the fit only if at least half of its bins are unmasked in one segment
COV_MIN_WINDOW_FRAC = 0.5
#: only segments of this length or more are used: their median is a stable level, and
#: there are several windows to centre within
COV_MIN_SEGMENT_BP = 3_000_000
#: Huber's constant (in robust SDs of the window residuals): windows of a subclone or
#: a missed breakpoint inside a segment get less weight, not none
COV_HUBER_K = 1.345
#: iterations of the Huber fit (IRLS) and of the alternation between the bin-scale GC
#: curve and the linear window-scale terms (each converges in a few)
COV_IRLS_ITER = 20
COV_BACKFIT_ITER = 3
#: no linear fit with fewer windows than this
COV_MIN_WINDOWS = 20


def window_mean(values: np.ndarray, weights: np.ndarray, chrom_codes: np.ndarray, starts: np.ndarray,
                bin_size: int, window_bp: int) -> np.ndarray:
    """Weighted mean of ``values`` over a centred window of ``window_bp`` per chromosome
    (bins with a non-finite value or zero weight are left out); NaN where none is left."""
    k = max(1, int(round(window_bp / bin_size)))
    half = k // 2
    out = np.full(values.size, np.nan)
    ok = np.isfinite(values) & (weights > 0)
    for c in np.unique(chrom_codes):
        idx = np.flatnonzero(chrom_codes == c)
        pos = (starts[idx] // bin_size).astype(np.int64)
        pos -= pos.min()
        m = int(pos.max()) + 1
        vw = np.zeros(m)
        ww = np.zeros(m)
        o = ok[idx]
        np.add.at(vw, pos[o], values[idx][o] * weights[idx][o])
        np.add.at(ww, pos[o], weights[idx][o])
        cv = np.r_[0.0, np.cumsum(vw)]
        cw = np.r_[0.0, np.cumsum(ww)]
        lo = np.clip(pos - half, 0, m)
        hi = np.clip(pos - half + k, 0, m)
        num, den = cv[hi] - cv[lo], cw[hi] - cw[lo]
        with np.errstate(invalid="ignore", divide="ignore"):
            out[idx] = np.where(den > 0, num / den, np.nan)
    return out


def bin_covariates(bins: pd.DataFrame, table: pd.DataFrame) -> pd.DataFrame:
    """Covariates of a (chrom, start, end, value columns...) table on the bins: the mean
    of the intervals overlapping each bin, weighted by the overlap; NaN where none does."""
    for c in ("chrom", "start", "end"):
        if c not in table.columns:
            raise ValueError(f"covariate table lacks column {c!r}")
    names = [c for c in table.columns if c not in ("chrom", "start", "end")]
    if not names:
        raise ValueError("covariate table has no value columns after chrom, start, end")
    b = bins.reset_index(drop=True)
    out = {nm: np.full(len(b), np.nan) for nm in names}
    t = table.assign(chrom=table["chrom"].astype(str))
    for chrom, grp in t.groupby("chrom", sort=False):
        idx = np.flatnonzero((b["chrom"] == chrom).to_numpy())
        if idx.size == 0:
            continue
        bs, be = b["start"].to_numpy(np.int64)[idx], b["end"].to_numpy(np.int64)[idx]
        ts, te = grp["start"].to_numpy(np.int64), grp["end"].to_numpy(np.int64)
        i0 = np.searchsorted(be, ts, side="right")
        i1 = np.searchsorted(bs, te, side="left")
        cnt = np.maximum(i1 - i0, 0)
        row = np.repeat(np.arange(len(grp)), cnt)
        rel = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        bi = np.repeat(i0, cnt) + rel
        ov = (np.minimum(be[bi], te[row]) - np.maximum(bs[bi], ts[row])).astype(float)
        for nm in names:
            v = pd.to_numeric(grp[nm], errors="coerce").to_numpy(float)[row]
            ok = np.isfinite(v) & (ov > 0)
            num = np.zeros(idx.size)
            den = np.zeros(idx.size)
            np.add.at(num, bi[ok], v[ok] * ov[ok])
            np.add.at(den, bi[ok], ov[ok])
            with np.errstate(invalid="ignore", divide="ignore"):
                out[nm][idx] = np.where(den > 0, num / den, np.nan)
    return pd.DataFrame(out)


def _huber_wls(y: np.ndarray, x: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Huber regression without intercept (columns of x centred): (beta, SE, final weights).

    Weights ``w`` are relative precisions (molecules); the robust scale is the MAD of the
    weighted residuals. SEs are those of the final weighted least-squares step.
    """
    p = x.shape[1]
    wn = w / np.mean(w)
    hw = np.ones_like(y)
    beta = np.zeros(p)
    for _ in range(COV_IRLS_ITER):
        ww = wn * hw
        xtw = x.T * ww
        beta_new = np.linalg.lstsq(xtw @ x, xtw @ y, rcond=None)[0]
        res = (y - x @ beta_new) * np.sqrt(wn)
        s = _MAD_TO_SD * np.median(np.abs(res - np.median(res)))
        s = s if s > 0 else (np.std(res) if np.std(res) > 0 else 1.0)
        u = np.abs(res) / (COV_HUBER_K * s)
        hw = np.where(u <= 1.0, 1.0, 1.0 / np.maximum(u, 1e-12))
        done = np.max(np.abs(beta_new - beta)) < 1e-6
        beta = beta_new
        if done:
            break
    ww = wn * hw
    xtw = x.T * ww
    res = y - x @ beta
    dof = max(y.size - p, 1)
    s2 = float(np.sum(ww * res**2) / dof)
    try:
        cov = s2 * np.linalg.inv(xtw @ x)
        se = np.sqrt(np.clip(np.diag(cov), 0.0, None))
    except np.linalg.LinAlgError:
        se = np.full(p, np.nan)
    return beta, se, ww


def _segment_index(bins: pd.DataFrame, segments: pd.DataFrame) -> np.ndarray:
    """Row of ``segments`` containing each bin (by start), -1 if none."""
    out = np.full(len(bins), -1, np.int64)
    seg = segments.reset_index(drop=True)
    for chrom, grp in seg.groupby("chrom", sort=False):
        idx = np.flatnonzero((bins["chrom"] == chrom).to_numpy())
        if idx.size == 0:
            continue
        g = grp.sort_values("start")
        st, en = g["start"].to_numpy(np.int64), g["end"].to_numpy(np.int64)
        pos = bins["start"].to_numpy(np.int64)[idx]
        k = np.searchsorted(st, pos, side="right") - 1
        ok = (k >= 0) & (pos < en[np.maximum(k, 0)])
        out[idx[ok]] = g.index.to_numpy()[k[ok]]
    return out


def covariate_refit(bins: pd.DataFrame, segments: pd.DataFrame, cfg: Config | None = None,
                    covariates: pd.DataFrame | None = None) -> pd.DataFrame:
    """Refit the depth covariates within segments; returns a copy of normalised ``bins``.

    ``normalise`` fits its GC curve to depth over a 1 Mb running median, which takes part
    of a megabase-scale GC effect with it. Here the effects are fitted to the residuals of
    log depth ratio from the median of their segment (segments of COV_MIN_SEGMENT_BP or
    more; autosomes; unmasked bins), where copy number is constant by construction:

    1. the bin-scale GC curve, as in ``normalise`` (medians in GC strata), refitted to the
       bin residuals;
    2. linear terms on the log scale in GC averaged over a centred 1 Mb window
       (``gc_1mb``) and in each column of ``covariates`` (already on the bins, e.g. from
       :func:`bin_covariates`), fitted by Huber regression to 1 Mb window means weighted
       by molecules, with window and covariate both centred per segment.

    The two steps alternate COV_BACKFIT_ITER times. The correction is applied to every
    bin, linear terms around the genome-wide mean of each covariate (bins without a
    value are not corrected for it), and ``expected`` and ``ratio`` are rescaled so that
    the unmasked autosomal median ratio is 1 again. ``attrs["covariates"]`` records the
    names, slopes with SE, variance explained between windows and the window count.
    """
    cfg = cfg or Config()
    out = bins.reset_index(drop=True).copy()
    n = len(out)
    blen = (out["end"] - out["start"]).to_numpy(float)
    bin_size = int(np.median(blen))
    chrom_codes = pd.factorize(out["chrom"])[0]
    starts = out["start"].to_numpy(np.int64)
    auto = _autosomal(out["chrom"])
    mask = out["mask"].to_numpy(bool)
    ratio = out["ratio"].to_numpy(float)
    depth = out["depth"].to_numpy(float)
    expected = out["expected"].to_numpy(float)
    gc = out["gc"].to_numpy(float)
    n_valid = out["n_valid"].to_numpy(float)
    nreads = out["n_reads"].to_numpy(float)

    seg = segments.reset_index(drop=True)
    sidx = _segment_index(out, seg)
    long_seg = ((seg["end"] - seg["start"]).to_numpy(float) >= COV_MIN_SEGMENT_BP)
    use = (~mask) & auto & (sidx >= 0) & np.isfinite(ratio) & (ratio > 0)
    use &= np.where(sidx >= 0, long_seg[np.maximum(sidx, 0)], False)

    cov = {}
    use_gc = bool(np.isfinite(gc[use]).sum() > 0)
    if use_gc:
        cov["gc_1mb"] = window_mean(gc, n_valid, chrom_codes, starts, bin_size, COV_GC_WINDOW_BP)
    if covariates is not None:
        cv = covariates.reset_index(drop=True)
        if len(cv) != n:
            raise ValueError("covariates must have one row per bin")
        for c in cv.columns:
            if c in cov:
                raise ValueError(f"covariate name {c!r} is reserved")
            cov[c] = cv[c].to_numpy(float)
    names = list(cov)
    means = {k: float(np.nanmean(v[~mask & np.isfinite(v)])) if np.isfinite(v[~mask]).any() else np.nan
             for k, v in cov.items()}

    y = np.full(n, np.nan)
    y[use] = np.log(ratio[use])
    # per-segment median of the bins' log ratio
    seg_med = pd.Series(y[use]).groupby(sidx[use]).median()
    yc = np.full(n, np.nan)
    yc[use] = y[use] - seg_med.reindex(sidx[use]).to_numpy()

    # windows: (segment, 1 Mb window)
    win = np.where(use, sidx * 100_000 + (starts // COV_WINDOW_BP), -1)
    k_win = max(1, int(round(COV_WINDOW_BP / bin_size)))

    log_gc = np.zeros(n)
    lin = np.zeros(n)
    beta = np.zeros(len(names))
    se = np.full(len(names), np.nan)
    r2 = np.nan
    n_windows = 0
    gc_curve_ok = False
    for _ in range(COV_BACKFIT_ITER):
        # 1. bin-scale GC curve on the bin residuals without the linear part
        if use_gc:
            knots = _fit_curve(np.exp(yc - lin), gc, use & np.isfinite(gc))
            if knots is not None:
                curve = _eval_curve(np.where(np.isfinite(gc), gc, np.nanmedian(gc[use])), *knots)
                ref = np.nanmedian(curve[use])
                log_gc = np.log(np.clip(curve / ref, 1e-3, None))
                gc_curve_ok = True
        if not names:
            break
        # 2. linear terms on window means of the residual depth after the GC curve
        wdf = pd.DataFrame({"win": win[use], "seg": sidx[use], "d": depth[use],
                            "e": expected[use] * np.exp(log_gc[use]), "n": nreads[use], "one": 1})
        for j, k in enumerate(names):
            wdf[k] = cov[k][use]
        agg = wdf.groupby("win").agg(seg=("seg", "first"), d=("d", "sum"), e=("e", "sum"), n=("n", "sum"),
                                     cnt=("one", "sum"), **{k: (k, "mean") for k in names})
        agg = agg[(agg["cnt"] >= COV_MIN_WINDOW_FRAC * k_win) & (agg["e"] > 0) & (agg["d"] > 0) & (agg["n"] > 0)]
        agg = agg.dropna(subset=names)
        if len(agg) < COV_MIN_WINDOWS:
            break
        ly = np.log(agg["d"] / agg["e"]).to_numpy(float)
        w = agg["n"].to_numpy(float)
        g = agg["seg"].to_numpy()
        # centre per segment (weighted means): within-segment regression
        sw = pd.Series(w).groupby(g).transform("sum").to_numpy()

        def centre(v):
            return v - pd.Series(v * w).groupby(g).transform("sum").to_numpy() / sw

        yy = centre(ly)
        xx = np.column_stack([centre(agg[k].to_numpy(float)) for k in names])
        keep = np.ptp(xx, axis=0) > 0
        beta = np.zeros(len(names))
        se = np.full(len(names), np.nan)
        if keep.any():
            b_k, se_k, _ = _huber_wls(yy, xx[:, keep], w)
            beta[keep], se[keep] = b_k, se_k
        res = yy - xx @ beta
        r2 = float(1.0 - np.sum(w * res**2) / np.sum(w * yy**2)) if np.sum(w * yy**2) > 0 else np.nan
        n_windows = int(len(agg))
        lin = np.zeros(n)
        for j, k in enumerate(names):
            v = cov[k]
            lin += np.where(np.isfinite(v), beta[j] * (v - means[k]), 0.0)

    factor = np.exp(log_gc + lin)
    new_exp = expected * factor
    sel = auto & ~mask & (new_exp > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        med = float(np.median(depth[sel] / new_exp[sel])) if sel.any() else 1.0
    new_exp = new_exp * med
    with np.errstate(invalid="ignore", divide="ignore"):
        out["expected"] = new_exp
        out["ratio"] = np.where(new_exp > 0, depth / new_exp, np.nan)
    info = dict(applied=True, gc_curve_refit=gc_curve_ok, names=names,
                slopes={k: float(beta[j]) for j, k in enumerate(names)},
                se={k: float(se[j]) for j, k in enumerate(names)},
                means={k: means[k] for k in names},
                variance_explained=r2, n_windows=n_windows,
                n_segments_used=int(len(np.unique(sidx[use]))) if use.any() else 0,
                window_bp=COV_WINDOW_BP, min_segment_bp=COV_MIN_SEGMENT_BP)
    out.attrs = dict(bins.attrs)
    out.attrs["covariates"] = info
    return out


# --------------------------------------------------------------------------- #
# depth waves (Config.systematic_allowance)
# --------------------------------------------------------------------------- #
#: windows of the wave estimates
WAVE_WINDOW_BP = 1_000_000
#: lag estimate: windows this far apart on one chromosome (about the shortest scale of
#: replication-timing waves; copy-number steps between them are rare and the MAD is
#: robust to them)
WAVE_LAG_BP = 5_000_000
#: within-segment estimate: only segments of this length or more
WAVE_MIN_SEGMENT_BP = 10_000_000


def _windows(bins: pd.DataFrame, sidx: np.ndarray | None = None) -> pd.DataFrame:
    """1 Mb window sums of depth, expected depth and molecules over unmasked autosomal
    bins: one row per (chromosome, window[, segment]) with at least half its bins."""
    b = bins.reset_index(drop=True)
    bin_size = int(np.median((b["end"] - b["start"]).to_numpy()))
    k = max(1, int(round(WAVE_WINDOW_BP / bin_size)))
    use = (~b["mask"].to_numpy(bool)) & _autosomal(b["chrom"]) & (b["expected"].to_numpy(float) > 0)
    df = pd.DataFrame({"c": pd.factorize(b["chrom"])[0], "w": b["start"].to_numpy(np.int64) // WAVE_WINDOW_BP,
                       "s": -1 if sidx is None else sidx,
                       "d": b["depth"].to_numpy(float), "e": b["expected"].to_numpy(float),
                       "n": b["n_reads"].to_numpy(float),
                       "m": (b["n_reads_normal"].to_numpy(float) if "n_reads_normal" in b.columns
                             else np.full(len(b), np.nan)), "one": 1})[use]
    if sidx is not None:
        df = df[df["s"] >= 0]
    agg = df.groupby(["c", "w", "s"], sort=True).agg(
        d=("d", "sum"), e=("e", "sum"), n=("n", "sum"), m=("m", lambda v: v.sum(min_count=1)),
        cnt=("one", "sum")).reset_index()
    agg = agg[(agg["cnt"] >= 0.5 * k) & (agg["d"] > 0) & (agg["e"] > 0) & (agg["n"] > 0)]
    return agg.reset_index(drop=True)


def _sampling_var(agg: pd.DataFrame, kappa: float) -> np.ndarray:
    m = agg["m"].to_numpy(float)
    inv_m = np.where(np.isfinite(m) & (m > 0), 1.0 / np.where(m > 0, m, 1.0), 0.0)
    return kappa * (1.0 / agg["n"].to_numpy(float) + inv_m)


def estimate_waves(bins: pd.DataFrame, segments: pd.DataFrame, noise: dict, lag_pairs: str = "chromosome") -> dict:
    """Relative SD of systematic depth variation between megabases (``sigma_wave``).

    The larger of two estimates, each net of the sampling variance that ``kappa``
    predicts for a 1 Mb window (kappa / molecules, plus the normal's in ratio mode),
    floored at 0:

    - ``sigma_wave_lag``: log depth ratio of 1 Mb windows 5 Mb apart on one chromosome
      (``lag_pairs`` "chromosome", Config.wave_lag_pairs) or inside one segment
      ("segment"); (1.4826 MAD of the differences)^2 / 2. Blind to structure longer
      than about 10 Mb. Across copy-number steps the MAD is robust only while few pairs
      straddle one; the estimate of the other kind is kept as a diagnostic
      (``sigma_wave_lag_chromosome`` / ``sigma_wave_lag_segment``).
    - ``sigma_wave_seg``: 1 Mb windows of segments of 10 Mb or more, log ratio around the
      median of their segment; (1.4826 MAD)^2.
    """
    if lag_pairs not in ("chromosome", "segment"):
        raise ValueError(f"wave_lag_pairs must be 'chromosome' or 'segment', not {lag_pairs!r}")
    kappa = float(noise["kappa"])
    out = dict(sigma_wave_lag=np.nan, sigma_wave_seg=np.nan, n_windows_lag=0, n_windows_seg=0,
               sigma_wave_lag_chromosome=np.nan, sigma_wave_lag_segment=np.nan, wave_lag_pairs=lag_pairs)
    agg = _windows(bins)
    if len(agg):
        ly = np.log(agg["d"] / agg["e"]).to_numpy(float)
        sv = _sampling_var(agg, kappa)
        key = {(c, w): i for i, (c, w) in enumerate(zip(agg["c"], agg["w"]))}
        lag = WAVE_LAG_BP // WAVE_WINDOW_BP
        pairs = [(i, key[(c, w + lag)]) for i, (c, w) in enumerate(zip(agg["c"], agg["w"])) if (c, w + lag) in key]
        if len(pairs) >= 10:
            i, j = np.array(pairs).T
            dd = ly[i] - ly[j]
            sid = _segment_index(bins.reset_index(drop=True), segments.reset_index(drop=True))
            b = bins.reset_index(drop=True)
            key_s = pd.Series(sid, index=pd.MultiIndex.from_arrays(
                [pd.factorize(b["chrom"])[0], b["start"].to_numpy(np.int64) // WAVE_WINDOW_BP])).groupby(level=[0, 1]).agg(
                lambda x: int(x.iloc[0]) if (x == x.iloc[0]).all() else -1)
            si = key_s.reindex(list(zip(agg["c"], agg["w"]))).to_numpy()
            same = (si[i] == si[j]) & (si[i] >= 0)
            for kind, sel in (("chromosome", np.ones(dd.size, bool)), ("segment", same)):
                if sel.sum() < 10:
                    continue
                d2 = dd[sel]
                sd = _MAD_TO_SD * np.median(np.abs(d2 - np.median(d2)))
                v = sd**2 / 2.0 - float(np.median(0.5 * (sv[i][sel] + sv[j][sel])))
                out[f"sigma_wave_lag_{kind}"] = float(np.sqrt(max(v, 0.0)))
                if kind == lag_pairs:
                    out.update(sigma_wave_lag=out[f"sigma_wave_lag_{kind}"], n_windows_lag=int(sel.sum()))
    seg = segments.reset_index(drop=True)
    long_seg = (seg["end"] - seg["start"]).to_numpy(float) >= WAVE_MIN_SEGMENT_BP
    if long_seg.any():
        sidx = _segment_index(bins.reset_index(drop=True), seg)
        sidx = np.where((sidx >= 0) & long_seg[np.maximum(sidx, 0)], sidx, -1)
        agg = _windows(bins, sidx)
        if len(agg) >= 10:
            ly = np.log(agg["d"] / agg["e"]).to_numpy(float)
            res = ly - pd.Series(ly).groupby(agg["s"].to_numpy()).transform("median").to_numpy()
            sd = _MAD_TO_SD * np.median(np.abs(res - np.median(res)))
            v = sd**2 - float(np.median(_sampling_var(agg, kappa)))
            out.update(sigma_wave_seg=float(np.sqrt(max(v, 0.0))), n_windows_seg=int(len(agg)))
    vals = [x for x in (out["sigma_wave_lag"], out["sigma_wave_seg"]) if np.isfinite(x)]
    out["sigma_wave"] = float(max(vals)) if vals else 0.0
    return out


#: flip-share diagnostic: windows of this width, of at least this many tagged molecules,
#: show an orientation when one haplotype leads by this many binomial SDs (p < 0.01)
FLIP_WINDOW_BP = 100_000
FLIP_MIN_TAGGED = 20.0
FLIP_Z = 2.576
#: ... and a phase set counts when at least this many of its windows show one
FLIP_MIN_WINDOWS = 3


def estimate_flip_share(bins: pd.DataFrame, hap: pd.DataFrame) -> dict:
    """Diagnostic share of tagged molecules whose labels look switched (not used in the
    model; Config.flip_frac is a fixed setting).

    In 100 kb windows of one phase set that show an orientation (one haplotype ahead by
    FLIP_Z binomial SDs), the share of molecules in windows whose orientation is opposite
    to the majority of their phase set (by molecules), over phase sets with at least
    FLIP_MIN_WINDOWS such windows. A true change of the major haplotype at a breakpoint
    inside a phase set counts too, so this is an upper bound on label switches.
    """
    out = dict(flip_frac_est=np.nan, flip_frac_est_phase_sets=0)
    if hap is None or not len(hap):
        return out
    b = bins.reset_index(drop=True)
    good = b.loc[~b["mask"].to_numpy(bool), ["chrom", "start"]]
    h = hap.merge(good, on=["chrom", "start"], how="inner")
    if not len(h):
        return out
    h = h.assign(w=h["start"].to_numpy(np.int64) // FLIP_WINDOW_BP)
    a = h.groupby(["chrom", "ps", "w"], sort=False).agg(h1=("n_h1", "sum"), h2=("n_h2", "sum")).reset_index()
    a["n"] = a["h1"] + a["h2"]
    a = a[a["n"] >= FLIP_MIN_TAGGED]
    z = (a["h1"] - a["h2"]) / np.sqrt(a["n"])
    a = a[np.abs(z) > FLIP_Z].assign(o=np.sign(a["h1"] - a["h2"]))
    if not len(a):
        return out
    cnt = a.groupby(["chrom", "ps"])["o"].transform("size")
    a = a[cnt >= FLIP_MIN_WINDOWS]
    if not len(a):
        return out
    pos = a.assign(np_=np.where(a["o"] > 0, a["n"], 0.0), nn_=np.where(a["o"] < 0, a["n"], 0.0))
    g = pos.groupby(["chrom", "ps"]).agg(p=("np_", "sum"), q=("nn_", "sum"))
    flipped = np.minimum(g["p"], g["q"]).sum()
    total = (g["p"] + g["q"]).sum()
    out.update(flip_frac_est=float(flipped / total) if total > 0 else np.nan, flip_frac_est_phase_sets=int(len(g)))
    return out
