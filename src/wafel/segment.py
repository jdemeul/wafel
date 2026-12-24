"""Two-pass segmentation of normalised bins and haplotype counts (docs/DESIGN.md, 4.4).

Pass 1 proposes candidate breakpoints with an exact penalised least-squares fit (PELT)
of two variance-scaled tracks: sqrt(depth ratio) and the signed haplotype fraction of
each bin's dominant phase set. Candidates are joined by phase-set boundaries and any
supplied (e.g. SV) breakpoints; the runs of unmasked bins between candidates are
*atoms*. Pass 2 is an exact optimal partitioning over atoms of the full likelihood
(Gaussian depth + phaselet-orientation-marginalised haplotype likelihood from
``wafel.lik``), with a BIC-like penalty per segment.
"""
from __future__ import annotations

import numba
import numpy as np
import pandas as pd

from wafel import lik
from wafel.schema import PIECE_COLUMNS, SEGMENT_COLUMNS, Config

# --------------------------------------------------------------------------- #
# pseudo-autosomal regions (0-based half-open), keyed by Config.genome
# --------------------------------------------------------------------------- #
PARS: dict[str, dict[str, list[tuple[int, int]]]] = {
    # GRCh38 (Ensembl/UCSC PAR annotation)
    "hg38": {"X": [(10_000, 2_781_479), (155_701_382, 156_030_895)],
             "Y": [(10_000, 2_781_479), (56_887_902, 57_217_415)]},
    # GRCh37
    "hg19": {"X": [(60_000, 2_699_520), (154_931_043, 155_260_560)],
             "Y": [(10_000, 2_649_520), (59_034_049, 59_363_566)]},
    # T2T-CHM13v2.0
    "hs1": {"X": [(0, 2_394_410), (153_925_834, 154_259_566)],
            "Y": [(0, 2_458_320), (62_122_809, 62_460_029)]},
    # the simulator's test genome has no PARs
    "mini": {},
}

# --------------------------------------------------------------------------- #
# named constants
# --------------------------------------------------------------------------- #
#: width of the super-bins used to estimate the long-run variance of the depth track;
#: wide enough (several read lengths) that reads shared between neighbours do not matter
_SUPERBIN_BP = 100_000
#: MAD -> SD for a normal distribution
_MAD_TO_SD = 1.4826
#: bins whose dominant phase set has fewer tagged molecules than this get zero weight in
#: the pass-1 haplotype track (the binomial variance 0.25/n is poor below it)
_MIN_TAGGED_BIN = 4.0
#: an atom's orientation is "confident" when its posterior is beyond this (or 1 - this):
#: same-phase-set atoms with confident, opposite orientations are kept as separate
#: pieces (a phase switch error)
_ORIENT_CONFIDENT = 0.99
#: pass-1 and phase-set candidates within this many bins of a supplied breakpoint are
#: dropped in its favour: an SV caller's position is exact, whereas depth and haplotype
#: steps are blurred over about one read length (1.5 bins at 15 kb / 10 kb)
_SUPPLIED_EXCLUSION_BINS = 2
#: desert run detection: runs of "low-tag" bins separated by at most this many other
#: bins are joined (stray tagged molecules or a partially tagged edge bin must not
#: break a desert)
_DESERT_MAX_INTERRUPT = 2


def is_sex_chrom(chrom: str) -> str | None:
    """'X' or 'Y' for a sex chromosome under either naming, else None."""
    c = str(chrom).removeprefix("chr")
    return c if c in ("X", "Y") else None


def _pars_for(genome: str, chrom: str) -> list[tuple[int, int]]:
    if genome not in PARS:
        raise ValueError(f"no PAR table for genome {genome!r}; known: {sorted(PARS)}")
    return PARS[genome].get(str(chrom).removeprefix("chr"), [])


def normal_cn(chrom: str, start: int, end: int, sex: str, genome: str) -> int:
    """Germline copy number of a region: 1 on male X/Y outside the PARs, else 2.

    A region counts as PAR if more than half of it lies in a PAR.
    """
    if sex == "XY" and is_sex_chrom(chrom) is not None:
        ov = sum(max(0, min(end, e) - max(start, s)) for s, e in _pars_for(genome, chrom))
        return 2 if ov > 0.5 * (end - start) else 1
    if genome not in PARS:
        raise ValueError(f"no PAR table for genome {genome!r}; known: {sorted(PARS)}")
    return 2


# --------------------------------------------------------------------------- #
# pass 1: two-track PELT
# --------------------------------------------------------------------------- #
@numba.njit(cache=True)
def _pelt_two_track(x, xh, wh, sig2_d, pen, min_len):
    """Exact penalised least squares of two tracks with PELT pruning.

    Cost of bins [s, t): SSE of ``x`` about its mean / sig2_d + 4 * weighted SSE of
    ``xh`` (weights ``wh``, variance 0.25 / wh) about its weighted mean. Pruning is
    delayed by ``min_len`` so the minimum segment length keeps the search exact.
    Returns the sorted interior breakpoints (start indices of segments 2..k).
    """
    n = x.shape[0]
    c1 = np.zeros(n + 1)
    c2 = np.zeros(n + 1)
    h0 = np.zeros(n + 1)
    h1 = np.zeros(n + 1)
    h2 = np.zeros(n + 1)
    for i in range(n):
        c1[i + 1] = c1[i] + x[i]
        c2[i + 1] = c2[i] + x[i] * x[i]
        h0[i + 1] = h0[i] + wh[i]
        h1[i + 1] = h1[i] + wh[i] * xh[i]
        h2[i + 1] = h2[i] + wh[i] * xh[i] * xh[i]
    F = np.full(n + 1, np.inf)
    F[0] = -pen
    last = np.zeros(n + 1, np.int64)
    cand = np.empty(n + 1, np.int64)
    kill = np.empty(n + 1, np.int64)
    vals = np.empty(n + 1)
    nc = 0
    big = n + 10
    for t in range(min_len, n + 1):
        s_new = t - min_len
        if s_new == 0 or s_new >= min_len:
            cand[nc] = s_new
            kill[nc] = big
            nc += 1
        best = np.inf
        arg = 0
        m = 0
        for k in range(nc):  # drop candidates whose pruning has matured
            if kill[k] <= t:
                continue
            cand[m] = cand[k]
            kill[m] = kill[k]
            m += 1
        nc = m
        for k in range(nc):
            s = cand[k]
            ln = t - s
            if ln < min_len:
                vals[k] = np.inf
                continue
            d1 = c1[t] - c1[s]
            cost = (c2[t] - c2[s] - d1 * d1 / ln) / sig2_d
            hw = h0[t] - h0[s]
            if hw > 0:
                e1 = h1[t] - h1[s]
                cost += 4.0 * (h2[t] - h2[s] - e1 * e1 / hw)
            v = F[s] + cost
            vals[k] = v
            if v < best:
                best = v
                arg = s
        if nc == 0 or not np.isfinite(best):
            continue
        F[t] = best + pen
        last[t] = arg
        for k in range(nc):
            if kill[k] == big and np.isfinite(vals[k]) and vals[k] > F[t]:
                kill[k] = t + min_len
    if not np.isfinite(F[n]):
        return np.zeros(0, np.int64)
    out = []
    t = n
    while t > 0:
        s = last[t]
        if s > 0:
            out.append(s)
        t = s
    res = np.empty(len(out), np.int64)
    for i in range(len(out)):
        res[i] = out[len(out) - 1 - i]
    return res


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _long_run_var(values: list[np.ndarray], k: int) -> float:
    """Bin-level long-run variance from MAD of adjacent super-bin mean differences."""
    diffs = []
    for v in values:
        m = v.size // k
        if m < 2:
            continue
        means = v[: m * k].reshape(m, k).mean(axis=1)
        diffs.append(np.diff(means))
    if not diffs:
        raise ValueError("too few unmasked bins to estimate the depth-track noise")
    d = np.concatenate(diffs)
    mad = np.median(np.abs(d - np.median(d)))
    return float(k * (_MAD_TO_SD * mad) ** 2 / 2.0)


def _pass2_dp(dep_r, dep_w, cum_ll, beta):
    """Exact optimal partitioning of atoms (numpy; PELT pruning with K = 0).

    dep_r, dep_w: atom depth ratios and precisions; cum_ll: [A + 1, G] cumulative
    haplotype log-likelihood on the b grid. Returns segment start atoms (incl. 0).
    """
    A = dep_r.size
    S0 = np.r_[0.0, np.cumsum(dep_w)]
    S1 = np.r_[0.0, np.cumsum(dep_w * dep_r)]
    S2 = np.r_[0.0, np.cumsum(dep_w * dep_r * dep_r)]
    F = np.empty(A + 1)
    F[0] = -beta
    last = np.zeros(A + 1, np.int64)
    R = np.array([0], np.int64)
    for j in range(1, A + 1):
        s0 = S0[j] - S0[R]
        s1 = S1[j] - S1[R]
        s2 = S2[j] - S2[R]
        with np.errstate(invalid="ignore", divide="ignore"):
            cd = np.where(s0 > 0, s2 - s1 * s1 / s0, 0.0)
        ch = -2.0 * (cum_ll[j][None, :] - cum_ll[R]).max(axis=1)
        v = F[R] + cd + ch
        k = int(np.argmin(v))
        F[j] = v[k] + beta
        last[j] = R[k]
        R = np.r_[R[v <= F[j]], j]
    starts = []
    j = A
    while j > 0:
        starts.append(int(last[j]))
        j = int(last[j])
    return np.array(starts[::-1], np.int64)


def _split_switches(a, n, b_seg, rho_bb, eps):
    """Group same-phase-set atom pieces (in atom order) into pieces, splitting where
    confident orientations disagree. Returns a group label per input row."""
    post = lik.orientation_posterior(a, n, b_seg, rho_bb, eps) if b_seg > 0.5 else np.full(a.size, 0.5)
    sign = np.where(post > _ORIENT_CONFIDENT, 1, np.where(post < 1 - _ORIENT_CONFIDENT, -1, 0))
    grp = np.zeros(a.size, np.int64)
    g, cur = 0, 0
    for i in range(a.size):
        if sign[i] != 0:
            if cur != 0 and sign[i] != cur:
                g += 1
            cur = sign[i]
        grp[i] = g
    return grp


# --------------------------------------------------------------------------- #
# main entry point
# --------------------------------------------------------------------------- #
def _rle(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Run-length encoding: (values, lengths)."""
    if x.size == 0:
        return x.copy(), np.zeros(0, np.int64)
    st = np.flatnonzero(np.r_[True, x[1:] != x[:-1]])
    return x[st], np.diff(np.r_[st, x.size])


def _phase_set_edges(span_lo: np.ndarray, span_hi: np.ndarray) -> np.ndarray:
    """Candidate boundaries from phase-set spans [lo, hi) (bin indices of one stretch).

    Spans contained in the union of earlier-starting spans add nothing (a phase set
    nested in, or interleaved with, another does not start a new phaselet region), so
    the number of candidates is at most the number of phase sets, however the phase
    sets interleave bin by bin. A span reaching past the current coverage adds its
    start (handover between consecutive phaselets) if at least half of it is new
    territory, otherwise it only extends the coverage (interleaved phase sets); a gap
    in coverage adds its edges (phased/unphased changes).
    """
    out = []
    order = np.argsort(span_lo, kind="stable")
    cover_end = None
    for lo, hi in zip(span_lo[order].tolist(), span_hi[order].tolist()):
        if cover_end is None:
            out.append(lo)
            cover_end = hi
        elif hi > cover_end:
            if lo >= cover_end:
                out.append(cover_end)
                out.append(lo)
            elif 2 * (hi - cover_end) >= hi - lo:
                out.append(lo)
            cover_end = hi
    if cover_end is not None:
        out.append(cover_end)
    return np.unique(np.array(out, np.int64))


def _desert_runs(tagged: np.ndarray, reads: np.ndarray, max_frac: float, min_bins: int):
    """Het-desert runs [i, j) of bins (local indices).

    A bin is low when tagged < max_frac * reads (or it has no reads). Low runs separated
    by at most _DESERT_MAX_INTERRUPT other bins are joined; a joined run is a desert if
    it has >= min_bins bins and its pooled tagged fraction is below max_frac.
    """
    low = (tagged < max_frac * reads) | ~(reads > 0)
    vals, lens = _rle(low)
    # fill short non-low gaps flanked by low runs
    for k in range(1, vals.size - 1):
        if not vals[k] and lens[k] <= _DESERT_MAX_INTERRUPT and vals[k - 1] and vals[k + 1]:
            vals[k] = True
    low = np.repeat(vals, lens)
    vals, lens = _rle(low)
    ends = np.cumsum(lens)
    out = []
    for v, ln, e in zip(vals, lens, ends):
        if v and ln >= min_bins:
            i = e - ln
            rs = reads[i:e].sum()
            if not rs > 0 or tagged[i:e].sum() < max_frac * rs:
                out.append((int(i), int(e)))
    return out


def segment(
    bins: pd.DataFrame,
    hap: pd.DataFrame,
    cfg: Config | None = None,
    breakpoints: pd.DataFrame | None = None,
    noise: dict | None = None,
    sex: str = "XX",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Segment normalised bins. Returns (segments, pieces) (schema SEGMENT/PIECE_COLUMNS).

    ``bins`` must carry ``expected``, ``ratio`` and ``mask`` (``normalise.normalise``;
    ``n_reads_normal`` is used when present). ``noise`` needs kappa, phi_b and rho_bb
    (``normalise.estimate_noise``, called when None); haplotype counts are converted
    with ``lik.effective_counts(., ., phi_b)`` wherever they feed a likelihood, while
    the ``pieces`` table keeps raw counts.

    ``breakpoints`` (chrom, pos) are snapped to the nearest bin edge and offered as
    candidates; they become boundaries only if the likelihood supports a change.
    Forced boundaries, which pass 2 cannot remove: het-desert edges (runs of at least
    cfg.desert_min_bins bins with tagged fraction < cfg.desert_max_tag_frac on
    chromosomes with two germline copies; see ``_desert_runs``) and, for XY, the PAR
    edges. With ``sex == "XX"`` the Y chromosome is not segmented (no germline copy).
    """
    cfg = cfg or Config()
    if sex not in ("XX", "XY"):
        raise ValueError("sex must be 'XX' or 'XY' (infer it with normalise.infer_sex)")
    if not cfg.switch_rate >= 0:
        raise ValueError(f"cfg.switch_rate must be 0 or more, not {cfg.switch_rate!r}")
    for c in ("expected", "ratio", "mask"):
        if c not in bins.columns:
            raise ValueError(f"bins lack column {c!r}; run normalise first")
    if noise is None:
        from wafel.normalise import estimate_noise
        noise = estimate_noise(bins, hap, cfg)
    for k in ("kappa", "phi_b", "rho_bb"):
        if k not in noise:
            raise ValueError(f"noise lacks {k!r} (use normalise.estimate_noise)")
    kappa, phi, rho_bb = float(noise["kappa"]), float(noise["phi_b"]), float(noise["rho_bb"])
    eps = cfg.eps_tag

    b = bins.reset_index(drop=True)
    keep_chrom = np.array([not (sex == "XX" and is_sex_chrom(c) == "Y") for c in b.chrom])
    use = keep_chrom & ~b["mask"].to_numpy(bool)
    ub = b[use].reset_index(drop=True)          # unmasked bins, genome order
    if ub.empty:
        raise ValueError("no unmasked bins")
    nu = len(ub)
    bin_size = int(np.median((ub.end - ub.start).to_numpy()))
    nrn = (ub.n_reads_normal.to_numpy(float) if "n_reads_normal" in ub.columns
           else np.full(nu, np.nan))
    has_normal = bool(np.isfinite(nrn).any())

    # ---- stretches ---------------------------------------------------------
    chrom_arr = ub.chrom.to_numpy()
    starts_arr = ub.start.to_numpy(np.int64)
    ends_arr = ub.end.to_numpy(np.int64)
    chrom_change = np.r_[True, chrom_arr[1:] != chrom_arr[:-1]]
    gap_change = np.r_[False, (starts_arr[1:] - ends_arr[:-1]) > cfg.max_gap]
    st_id = np.cumsum(chrom_change | gap_change) - 1
    st_bounds = np.r_[np.flatnonzero(np.r_[True, np.diff(st_id) != 0]), nu]

    # ---- hap rows -> unmasked bin index and phase-set code ---------------
    key = pd.DataFrame({"chrom": ub.chrom, "start": ub.start, "ubin": np.arange(nu)})
    h = hap.merge(key, on=["chrom", "start"], how="inner")
    h = h[(h.n_h1 + h.n_h2) > 0].reset_index(drop=True)
    ps_code = pd.factorize(pd.MultiIndex.from_arrays([h.chrom, h.ps]))[0].astype(np.int64)
    h["psc"] = ps_code
    hn = (h.n_h1 + h.n_h2).to_numpy(float)
    h_bin = h.ubin.to_numpy()
    n_ps = int(ps_code.max()) + 1 if ps_code.size else 0
    nps1 = max(n_ps, 1)
    # dominant phase set per bin (most tagged molecules) for the pass-1 track
    o = np.lexsort((-hn, h_bin))
    first = np.r_[True, h_bin[o][1:] != h_bin[o][:-1]][: o.size]
    dom_ps = np.full(nu, -1, np.int64)
    dom_d = np.zeros(nu)
    dom_n = np.zeros(nu)
    rows = o[first]
    dom_ps[h_bin[rows]] = ps_code[rows]
    dom_d[h_bin[rows]] = (h.n_h1.to_numpy(float) - h.n_h2.to_numpy(float))[rows]
    dom_n[h_bin[rows]] = hn[rows]
    phased_bin = dom_ps >= 0
    ps_sign = np.where(np.bincount(dom_ps[phased_bin], weights=dom_d[phased_bin],
                                   minlength=nps1) >= 0, 1.0, -1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        xh = np.where(dom_n > 0, dom_d / (2.0 * dom_n), 0.0)
    xh = xh * np.where(phased_bin, ps_sign[np.maximum(dom_ps, 0)], 0.0)
    # weight = effective molecules (variance 0.25 * phi / n); too few raw tags -> 0
    wh = np.where(dom_n >= _MIN_TAGGED_BIN, lik.effective_counts(dom_n, dom_n, phi)[1], 0.0)
    # phase-set spans [lo, hi) in unmasked-bin index
    span_lo = np.full(nps1, np.iinfo(np.int64).max)
    span_hi = np.zeros(nps1, np.int64)
    if n_ps:
        np.minimum.at(span_lo, ps_code, h_bin)
        np.maximum.at(span_hi, ps_code, h_bin + 1)

    x = np.sqrt(np.maximum(ub.ratio.to_numpy(float), 0.0))
    k_sb = max(1, int(round(_SUPERBIN_BP / bin_size)))
    sig2_d = _long_run_var([x[s0:e0] for s0, e0 in zip(st_bounds[:-1], st_bounds[1:])], k_sb)
    if not sig2_d > 0:
        raise ValueError("depth-track noise estimate is zero")

    def snap(c: str, pos_bp: np.ndarray) -> np.ndarray:
        """Unmasked-bin index of the first bin at/after each snapped position."""
        sel = np.flatnonzero(chrom_arr == c)
        if sel.size == 0:
            return np.zeros(0, np.int64)
        snapped = np.round(np.asarray(pos_bp, float) / bin_size).astype(np.int64) * bin_size
        j = np.searchsorted(starts_arr[sel], snapped, side="left")
        return sel[np.clip(j, 0, sel.size - 1)][j < sel.size]

    bp_idx = np.zeros(0, np.int64)
    if breakpoints is not None and len(breakpoints):
        idx = [snap(c, grp.pos.to_numpy()) for c, grp in breakpoints.groupby("chrom")]
        bp_idx = np.unique(np.concatenate(idx)) if idx else bp_idx

    # forced boundaries: PAR edges (XY) and het deserts
    forced = []
    if sex == "XY":
        for c in np.unique(chrom_arr):
            if is_sex_chrom(c) is not None:
                edges = [p for se in _pars_for(cfg.genome, c) for p in se]
                if edges:
                    forced.append(snap(c, np.array(edges)))
    tagged_bin = (ub.n_h1 + ub.n_h2).to_numpy(float)
    reads_bin = ub.n_reads.to_numpy(float)
    in_desert = np.zeros(nu, bool)
    for s0, e0 in zip(st_bounds[:-1], st_bounds[1:]):
        c = chrom_arr[s0]
        if sex == "XY" and is_sex_chrom(c) is not None:
            continue  # one germline copy (PARs are too short to hold a desert)
        for i, j in _desert_runs(tagged_bin[s0:e0], reads_bin[s0:e0],
                                 cfg.desert_max_tag_frac, cfg.desert_min_bins):
            in_desert[s0 + i:s0 + j] = True
            forced.append(np.array([s0 + i, s0 + j], np.int64))
    forced_idx = np.unique(np.concatenate(forced)) if forced else np.zeros(0, np.int64)

    # ---- pass 1 and atoms ---------------------------------------------------
    atom_bounds, forced_by_stretch = [], []
    n_pass1 = 0
    for s0, e0 in zip(st_bounds[:-1], st_bounds[1:]):
        bp1 = _pelt_two_track(x[s0:e0], xh[s0:e0], wh[s0:e0], sig2_d, cfg.pcf_penalty,
                              int(cfg.min_bins)) + s0
        n_pass1 += bp1.size
        inside = (span_lo >= s0) & (span_lo < e0)
        psb = _phase_set_edges(span_lo[inside], np.minimum(span_hi[inside], e0))
        sup = bp_idx[(bp_idx > s0) & (bp_idx < e0)]
        frc = forced_idx[(forced_idx > s0) & (forced_idx < e0)]
        other = np.unique(np.r_[bp1, psb]).astype(np.int64)
        if sup.size:
            near = np.abs(other[:, None] - sup[None, :]).min(axis=1) <= _SUPPLIED_EXCLUSION_BINS
            other = other[~near]
        atom_bounds.append(np.unique(np.r_[s0, other, sup, frc, e0]).astype(np.int64))
        forced_by_stretch.append(frc)
    n_atoms = sum(c.size - 1 for c in atom_bounds)
    beta = cfg.seg_penalty * 2.0 * 2.0 * np.log(max(n_atoms, 2))

    # ---- atom statistics ------------------------------------------------------
    all_starts = np.concatenate([c[:-1] for c in atom_bounds])
    atom_of_bin = np.repeat(np.arange(n_atoms), np.diff(np.r_[all_starts, nu]))
    a_dep = np.bincount(atom_of_bin, weights=ub.depth.to_numpy(float), minlength=n_atoms)
    a_exp = np.bincount(atom_of_bin, weights=ub.expected.to_numpy(float), minlength=n_atoms)
    a_nr = np.bincount(atom_of_bin, weights=reads_bin, minlength=n_atoms)
    a_nn = (np.bincount(atom_of_bin, weights=np.nan_to_num(nrn), minlength=n_atoms)
            if has_normal else None)
    a_r = a_dep / a_exp
    a_w = 1.0 / lik.depth_se(a_r, a_nr, kappa, a_nn) ** 2

    # atom pieces: (atom, phase set), raw counts
    ap_key = atom_of_bin[h_bin] * nps1 + ps_code
    uk, inv = np.unique(ap_key, return_inverse=True)
    ap_atom = uk // nps1
    ap_ps = uk % nps1
    ap_a = np.bincount(inv, weights=h.n_h1.to_numpy(float), minlength=uk.size)
    ap_n = np.bincount(inv, weights=hn, minlength=uk.size)
    G = lik.B_GRID.size
    atom_ll = np.zeros((n_atoms, G))
    if uk.size and cfg.switch_rate > 0:
        # windows (atom, phase set, 50 kb): the orientation may change between them
        h_win = starts_arr[h_bin] // lik.SWITCH_WINDOW_BP
        wk, w_inv = np.unique(np.c_[inv, h_win], axis=0, return_inverse=True)
        w_inv = w_inv.ravel()
        w_ap = wk[:, 0]                              # atom piece of each window
        w_a = np.bincount(w_inv, weights=h.n_h1.to_numpy(float), minlength=len(wk))
        w_n = np.bincount(w_inv, weights=hn, minlength=len(wk))
        w_lo = np.full(len(wk), np.iinfo(np.int64).max)
        w_hi = np.zeros(len(wk), np.int64)
        np.minimum.at(w_lo, w_inv, starts_arr[h_bin])
        np.maximum.at(w_hi, w_inv, ends_arr[h_bin])
        keys, ll = lik.chains_grid(*lik.effective_counts(w_a, w_n, phi), w_ap, (w_lo + w_hi) / 2,
                                   rho_bb, eps, cfg.switch_rate)
        np.add.at(atom_ll, ap_atom[keys], ll)
    elif uk.size:
        np.add.at(atom_ll, ap_atom, lik.pieces_grid(*lik.effective_counts(ap_a, ap_n, phi),
                                                     rho_bb, eps))

    # ---- pass 2 per block between forced boundaries -------------------------
    seg_atoms = []  # (first atom, end atom) global
    a0 = 0
    for c, frc in zip(atom_bounds, forced_by_stretch):
        A = c.size - 1
        cut = np.r_[0, np.searchsorted(c, frc), A]   # forced bin index -> atom index
        for u, v in zip(cut[:-1], cut[1:]):
            sl = slice(a0 + u, a0 + v)
            cum = np.vstack([np.zeros((1, G)), np.cumsum(atom_ll[sl], axis=0)])
            st = _pass2_dp(a_r[sl], a_w[sl], cum, beta)
            ends = np.r_[st[1:], v - u]
            seg_atoms += [(a0 + u + i, a0 + u + j) for i, j in zip(st, ends)]
        a0 += A

    # ---- segments and pieces ---------------------------------------------------
    seg_rows, piece_rows = [], []
    ap_order = np.argsort(ap_atom, kind="stable")
    ap_atom_sorted = ap_atom[ap_order]
    hb_start = starts_arr[h_bin]
    hb_end = ends_arr[h_bin]
    ap_lo = np.full(uk.size, np.iinfo(np.int64).max)
    ap_hi = np.zeros(uk.size, np.int64)
    np.minimum.at(ap_lo, inv, hb_start)
    np.maximum.at(ap_hi, inv, hb_end)
    ps_val = np.zeros(nps1, np.int64)
    if n_ps:
        ps_val[ps_code] = h.ps.to_numpy(np.int64)

    for sid, (i, j) in enumerate(seg_atoms):
        b0 = all_starts[i]
        b1 = all_starts[j] if j < n_atoms else nu
        chrom = chrom_arr[b0]
        start, end = int(starts_arr[b0]), int(ends_arr[b1 - 1])
        idx = ap_order[np.searchsorted(ap_atom_sorted, i, side="left"):
                       np.searchsorted(ap_atom_sorted, j, side="left")]
        pa, pn = ap_a[idx], ap_n[idx]
        n_tagged = float(pn.sum())
        n_reads = float(a_nr[i:j].sum())
        n_norm = float(a_nn[i:j].sum()) if a_nn is not None else np.nan
        r = float(a_dep[i:j].sum() / a_exp[i:j].sum())
        phased = n_tagged >= cfg.min_tagged
        # pieces: merge same-phase-set atom pieces unless orientations disagree
        if idx.size and cfg.switch_rate > 0:
            # pieces are the windows themselves; the likelihood links them along a phase set
            w = np.concatenate([np.arange(u, v) for u, v in
                                zip(np.searchsorted(w_ap, idx, "left"), np.searchsorted(w_ap, idx, "right"))])
            w = w[np.lexsort((w_lo[w], ap_ps[w_ap[w]]))]
            wps = ap_ps[w_ap[w]]
            for k, q in zip(w, wps):
                piece_rows.append((sid, chrom, int(w_lo[k]), int(w_hi[k]), int(ps_val[q]),
                                   float(w_a[k]), float(w_n[k] - w_a[k])))
            fa, fn = np.zeros(np.unique(wps).size), None     # number of phase sets
        elif idx.size:
            b_first = (lik.baf_mle(*lik.effective_counts(pa, pn, phi), rho_bb, eps)["b"]
                       if phased else 0.5)
            idx2 = idx[np.lexsort((ap_atom[idx], ap_ps[idx]))]
            psv = ap_ps[idx2]
            grp_all = np.zeros(idx2.size, np.int64)
            brk = np.flatnonzero(np.r_[True, psv[1:] != psv[:-1], True])
            gbase = 0
            for u, v in zip(brk[:-1], brk[1:]):
                g = _split_switches(*lik.effective_counts(ap_a[idx2[u:v]], ap_n[idx2[u:v]], phi),
                                    b_first, rho_bb, eps)
                grp_all[u:v] = g + gbase
                gbase += int(g.max()) + 1
            fa = np.bincount(grp_all, weights=ap_a[idx2])
            fn = np.bincount(grp_all, weights=ap_n[idx2])
            flo = np.full(gbase, np.iinfo(np.int64).max)
            fhi = np.zeros(gbase, np.int64)
            np.minimum.at(flo, grp_all, ap_lo[idx2])
            np.maximum.at(fhi, grp_all, ap_hi[idx2])
            fps = np.zeros(gbase, np.int64)
            fps[grp_all] = ps_val[psv]
            for g in range(gbase):
                piece_rows.append((sid, chrom, int(flo[g]), int(fhi[g]), int(fps[g]),
                                   float(fa[g]), float(fn[g] - fa[g])))
        else:
            fa = fn = np.zeros(0)
        if phased:
            if fn is None:
                m = lik.chain_baf_mle(*lik.effective_counts(w_a[w], w_n[w], phi), wps,
                                      (w_lo[w] + w_hi[w]) / 2, rho_bb, eps, cfg.switch_rate)
            else:
                m = lik.baf_mle(*lik.effective_counts(fa, fn, phi), rho_bb, eps)
            bb, se_b, lrt, p_bal = m["b"], m["se"], m["lrt_balanced"], m["p_balanced"]
        else:
            bb, se_b, lrt, p_bal = np.nan, np.nan, 0.0, 1.0
        se_r = float(lik.depth_se(r, n_reads, kappa, n_norm if has_normal else None))
        seg_rows.append((sid, chrom, start, end, int(b1 - b0), n_reads, n_norm, r, se_r,
                         n_tagged, int(fa.size), n_tagged / n_reads if n_reads > 0 else 0.0,
                         bool(phased), bb, se_b, lrt, p_bal, bool(in_desert[b0]),
                         normal_cn(chrom, start, end, sex, cfg.genome)))

    segments = pd.DataFrame(seg_rows, columns=SEGMENT_COLUMNS)
    pieces = pd.DataFrame(piece_rows, columns=PIECE_COLUMNS)
    segments.attrs.update(dict(n_atoms=n_atoms, n_pass1=n_pass1, beta=beta, sig2_depth=sig2_d,
                               kappa=kappa, phi_b=phi, rho_bb=rho_bb,
                               n_stretches=len(atom_bounds), n_forced=int(forced_idx.size),
                               n_desert_bins=int(in_desert.sum())))
    return segments, pieces
