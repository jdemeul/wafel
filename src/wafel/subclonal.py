"""Subclonal allele-specific copy-number calling (docs/DESIGN.md, section 4.6).

Given purity ``rho`` and scale ``psi``, every segment is tested against the best
integer (clonal) copy-number state, where the state's expected depth ratio and
haplotype fraction may move within equivalence margins. Segments that reject the
clonal model at the FDR level are fitted as a mixture of two neighbouring states
with a cell fraction, a standard error and a 95% likelihood interval. Adjacent
segments with identical calls are merged once and re-called.

Likelihoods: depth through :func:`wafel.lik.depth_loglik`; haplotype counts through
:func:`wafel.lik.pieces_grid` (the phaselet-orientation mixture), tabulated once per
segment on a fine b grid and interpolated with a cubic spline, so that the many
evaluations made while testing states and fitting fractions cost no new beta-binomial
terms. ``tests/test_subclonal.py`` checks the spline against the exact likelihood.

Public functions: :func:`classify_segments`, :func:`prepare`, :func:`clonal_test`,
:func:`call_prepared` and :func:`call_subclones`.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2

from . import lik
from .schema import CALL_COLUMNS, PIECE_COLUMNS, SEGMENT_COLUMNS, Config

# --------------------------------------------------------------------------- #
# named constants (every threshold not in Config lives here, with its reason)
# --------------------------------------------------------------------------- #
MIN_READS_TESTED = 100.0
"""Segments with fewer molecules are not tested (flag ``low_conf``): the depth SE is
then above 10%, larger than a one-copy subclonal change at most purities, and the
Gaussian depth approximation is poor."""
SEX_AND_MITO = frozenset({"X", "Y", "chrX", "chrY", "M", "MT", "chrM", "chrMT"})
"""Contig names that are not autosomes (excluded from the homozygous-deletion fraction)."""
REJOIN_POSTERIOR = 0.99
"""When merging, pieces of the same phase set on both sides of the old boundary are
re-joined into one piece if both orientation posteriors agree beyond 0.99."""
B_SPLINE_GRID = np.unique(np.concatenate([
    np.linspace(0.5, 0.95, 451),   # step 0.001: cubic error < 0.01 log-lik for a 250 Mb segment
    np.linspace(0.95, 1.0, 201),   # step 0.00025: LOH at high purity is sharply peaked near 1
]))
"""Nodes of the per-segment haplotype log-likelihood spline."""
B_MLE_FINE = np.linspace(0.5, 1.0, 4001)
"""Fine grid used to locate the spline maximum before a bounded polish."""
BAF_INTERVAL_POINTS = 11
"""Points used to maximise the haplotype log-likelihood inside a margin interval
(added to the clamped MLE, which is exact when the curve is unimodal)."""
TAU_GRID = np.linspace(0.0, 1.0, 101)
"""Coarse grid over the cell fraction of a state pair, polished by bounded search."""
TAU_POLISH = 0.01
"""Half-width of the bounded polish around the best coarse grid point."""
CURVATURE_STEP = 1e-3
"""Finite-difference step (in tau) for the standard error from curvature."""
CHI2_95_1 = float(chi2.ppf(0.95, 1))
"""95% likelihood-interval drop in 2 x log-lik; also the bar a two-allele pair must
clear to be preferred over the best one-allele pair."""
COMPLEX_THRESHOLD = float(chi2.ppf(0.999, 1))
"""A two-state fit (with margins) worse than this in 2 x log-lik against the free fit
suggests more than two populations: flag ``complex``. The free fit has two parameters
(r, b), the pair fit one (tau): one degree of freedom."""
AMBIGUOUS_PAIR_DELTA = 2.0
"""A different state pair within this many 2 x log-lik units of the reported one
(likelihood ratio below e) is equally supported: flag ``ambiguous_pair``."""
RHO_NUMERIC_MAX = 1.0 - 1e-6
"""At purity exactly 1 the BAF of a homozygous deletion is 0/0; evaluate just below."""
KIND_PHASED, KIND_BALANCED, KIND_TOTAL, KIND_DESERT, KIND_ROH, KIND_HEMI = 0, 1, 2, 3, 4, 5
"""Segment kinds: imbalanced phased; balanced phased; total-only (unphased, alleles
unknown); het desert with hets called in the tumour (LOH unless the minor-allele bound
allows a copy); het desert with hets called in the normal (germline ROH, alleles
unknown); hemizygous (normal_cn == 1, male X/Y: n_min = 0 by construction)."""
BAF_KINDS = (KIND_PHASED, KIND_BALANCED)
HET_SOURCES = ("tumour", "normal")


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _check_columns(df: pd.DataFrame, cols: list[str], name: str) -> None:
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"{name} lacks required columns: {missing}")


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values; NaN p-values stay NaN and are not counted."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    ps = p[ok]
    order = np.argsort(ps)
    ranked = ps[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def _fold(b: np.ndarray) -> np.ndarray:
    return np.maximum(b, 1.0 - b)


def expected_rb(n_a, n_b, rho: float, psi: float, normal_cn) -> tuple[np.ndarray, np.ndarray]:
    """Expected (depth ratio, folded major fraction) of copy numbers (n_a, n_b).

    ``n_a``/``n_b`` are copies of the two haplotypes (possibly non-integer averages over
    subclones). For total-only segments pass the total as ``n_a`` and 0 as ``n_b``; the
    returned b is then meaningless and ignored by the caller.
    """
    rho = min(float(rho), RHO_NUMERIC_MAX)
    n_a = np.asarray(n_a, float)
    n_b = np.asarray(n_b, float)
    r = lik.total_ratio(n_a + n_b, rho, psi, normal_cn)
    b = _fold(lik.major_fraction(n_a, n_b, rho))
    return r, b


# --------------------------------------------------------------------------- #
# segment classification and per-segment data
# --------------------------------------------------------------------------- #
def classify_segments(segments: pd.DataFrame, cfg: Config) -> tuple[np.ndarray, list[list[str]]]:
    """Kind code of every segment (KIND_*) and its fixed flags.

    - hemizygous: normal_cn == 1 (flag hemizygous, + unphased if not phased);
    - desert (segments["desert"], diploid chromosomes): with cfg.het_source "normal" a
      germline run of homozygosity (flags roh, total_only); with "tumour" a het desert
      (flag het_desert; whether the minor allele is 0 depends on purity, see
      :func:`desert_minor_bound`);
    - total-only: not phased (flags unphased, total_only);
    - balanced: phased and p_balanced >= cfg.alpha_balanced (flag balanced; information
      only, the caller treats balanced and imbalanced segments alike);
    - phased: everything else.
    """
    _check_columns(segments, SEGMENT_COLUMNS, "segments")
    if cfg.het_source not in HET_SOURCES:
        raise ValueError(f"cfg.het_source must be one of {HET_SOURCES}, got {cfg.het_source!r}")
    ncn = segments["normal_cn"].to_numpy(float)
    phased = segments["phased"].to_numpy(bool)
    p_bal = segments["p_balanced"].to_numpy(float)
    hemi = ncn == 1
    other_ncn = ~hemi & (ncn != 2)
    desert = segments["desert"].to_numpy(bool) & (ncn == 2)
    total = ~hemi & ~desert & (~phased | other_ncn)
    balanced = ~hemi & ~desert & ~total & ~(p_bal < cfg.alpha_balanced)  # NaN p counts as balanced
    kind = np.full(len(segments), KIND_PHASED, int)
    kind[balanced] = KIND_BALANCED
    kind[total] = KIND_TOTAL
    kind[desert] = KIND_DESERT if cfg.het_source == "tumour" else KIND_ROH
    kind[hemi] = KIND_HEMI
    flags: list[list[str]] = []
    for k, ph in zip(kind, phased):
        f: list[str] = []
        if k == KIND_BALANCED:
            f.append("balanced")
        if k not in BAF_KINDS and not ph:
            f.append("unphased")
        if k == KIND_DESERT:
            f.append("het_desert")
        if k == KIND_ROH:
            f.append("roh")
        if k == KIND_HEMI:
            f.append("hemizygous")
        if k in (KIND_TOTAL, KIND_ROH):
            f.append("total_only")
        flags.append(f)
    return kind, flags


def desert_minor_bound(n_tot, rho: float, cfg: Config):
    """Upper bound on the minor copy number of a tumour-only het desert.

    Hets are not called where the minor haplotype carries less than
    f = cfg.min_callable_minor_frac of the molecules:
    (1 - rho + rho n_min) / (2 (1 - rho) + rho n_tot) < f, i.e.
    n_min < [f (2 (1 - rho) + rho n_tot) - (1 - rho)] / rho.
    """
    rho = min(max(float(rho), 1e-9), 1.0)
    f = cfg.min_callable_minor_frac
    return (f * (2.0 * (1.0 - rho) + rho * np.asarray(n_tot, float)) - (1.0 - rho)) / rho


@dataclass
class BafCurve:
    """Haplotype log-likelihood of one segment as a function of b in [0.5, 1]."""

    spline: CubicSpline
    b_hat: float
    ll_hat: float

    def __call__(self, b) -> np.ndarray:
        return self.spline(np.clip(np.asarray(b, float), 0.5, 1.0))

    def max_in(self, lo, hi) -> np.ndarray:
        """Maximum of the curve over each interval [lo, hi] (elementwise, lo <= hi).

        No shape is assumed: the maximum of a smooth curve on a closed interval lies at an
        end point or at an interior local maximum, and every local maximum of the curve is
        located once (on the grid B_MLE_FINE, polished), so only bumps narrower than its
        step of 0.000125 can be missed.
        """
        lo = np.clip(np.asarray(lo, float), 0.5, 1.0)
        hi = np.clip(np.asarray(hi, float), 0.5, 1.0)
        ends = self.spline(np.stack(np.broadcast_arrays(lo, hi)))   # one spline call for both ends
        best = np.maximum(ends[0], ends[1])
        for x, m in self._local_maxima():
            best = np.where((lo <= x) & (x <= hi), np.maximum(best, m), best)
        return best

    def _local_maxima(self) -> list[tuple[float, float]]:
        """(position, value) of the curve's interior local maxima (found once)."""
        lm = getattr(self, "_lm", None)
        if lm is None:
            v = self.spline(B_MLE_FINE)
            idx = np.flatnonzero((v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:])) + 1
            lm = []
            for g in idx:
                lo_, hi_ = B_MLE_FINE[g - 1], B_MLE_FINE[g + 1]
                res = minimize_scalar(lambda x: -float(self.spline(x)), bounds=(lo_, hi_), method="bounded",
                                      options=dict(xatol=1e-7))
                x, m = (float(res.x), -float(res.fun)) if -res.fun >= v[g] else (float(B_MLE_FINE[g]), float(v[g]))
                lm.append((x, m))
            lm.append((self.b_hat, self.ll_hat))   # the global maximum, also at an end of [0.5, 1]
            self._lm = lm
        return lm

    @classmethod
    def from_pieces(cls, a: np.ndarray, n: np.ndarray, rho_bb: float, eps: float) -> "BafCurve":
        return cls.from_values(lik.pieces_grid(a, n, rho_bb, eps, B_SPLINE_GRID).sum(axis=0))

    @classmethod
    def from_values(cls, vals: np.ndarray) -> "BafCurve":
        """From the log-likelihood at the nodes B_SPLINE_GRID."""
        spline = CubicSpline(B_SPLINE_GRID, vals)
        fine = spline(B_MLE_FINE)
        g = int(np.argmax(fine))
        lo, hi = B_MLE_FINE[max(g - 1, 0)], B_MLE_FINE[min(g + 1, len(B_MLE_FINE) - 1)]
        res = minimize_scalar(lambda x: -float(spline(x)), bounds=(lo, hi), method="bounded",
                              options=dict(xatol=1e-7))
        b_hat, ll_hat = float(res.x), -float(res.fun)
        if fine[g] > ll_hat:
            b_hat, ll_hat = float(B_MLE_FINE[g]), float(fine[g])
        return cls(spline=spline, b_hat=b_hat, ll_hat=ll_hat)


@dataclass
class Prepared:
    """Segments with everything that does not depend on (rho, psi) precomputed."""

    seg: pd.DataFrame              # SEGMENT_COLUMNS, sorted, index 0..n-1
    pieces: pd.DataFrame           # PIECE_COLUMNS
    kind: np.ndarray
    base_flags: list[list[str]]
    curves: list[BafCurve | None]
    tested: np.ndarray
    rho_bb: float
    eps: float
    kappa: float
    phi_b: float
    cache: dict = field(default_factory=dict)
    ps_rows: list = field(default_factory=list)   # per segment: (phase-set keys, [k, grid] log-lik) or None
    sigma_wave: float = 0.0                       # relative SD of depth waves (noise record)
    flip_frac: float = 0.0                        # haplotype allowance in force (systematic view)
    margin_r_eff: float | None = None             # minimum depth deviation in force (None: cfg.margin_r)

    r: np.ndarray = field(init=False)
    se_r: np.ndarray = field(init=False)
    normal_cn: np.ndarray = field(init=False)
    n_bins: np.ndarray = field(init=False)
    b_hat: np.ndarray = field(init=False)

    def __post_init__(self) -> None:
        self.r = self.seg["r"].to_numpy(float)
        self.se_r = self.seg["se_r"].to_numpy(float)
        self.normal_cn = self.seg["normal_cn"].to_numpy(float)
        self.n_bins = self.seg["n_bins"].to_numpy(float)
        self.b_hat = np.array([c.b_hat if c is not None else np.nan for c in self.curves])


def _sort_segments(segments: pd.DataFrame) -> pd.DataFrame:
    order = {c: i for i, c in enumerate(pd.unique(segments["chrom"]))}
    out = segments.assign(_c=segments["chrom"].map(order)).sort_values(["_c", "start"], kind="stable")
    return out.drop(columns="_c").reset_index(drop=True)


def prepare(segments: pd.DataFrame, pieces: pd.DataFrame, noise: dict, cfg: Config,
            cache: dict | None = None) -> Prepared:
    """Validate inputs, classify segments and tabulate haplotype likelihoods.

    Piece counts are converted with :func:`lik.effective_counts` (noise["phi_b"]) before
    any likelihood is evaluated. ``cache`` (optional) maps (segment_id, start, end,
    n_pieces, effective count, phi_b, rho_bb) to a BafCurve so that repeated calls on
    the same or partly merged tables reuse curves.
    """
    _check_columns(segments, SEGMENT_COLUMNS, "segments")
    _check_columns(pieces, PIECE_COLUMNS, "pieces")
    for key in ("kappa", "phi_b", "rho_bb"):
        if key not in noise:
            raise ValueError(f"noise lacks {key!r}")
    if segments["segment_id"].duplicated().any():
        raise ValueError("segment_id is not unique")
    seg = _sort_segments(segments[SEGMENT_COLUMNS].copy())
    pcs = pieces[PIECE_COLUMNS].copy()
    unknown = ~pcs["segment_id"].isin(seg["segment_id"])
    if unknown.any():
        raise ValueError(f"{int(unknown.sum())} pieces refer to unknown segment ids")
    kind, base_flags = classify_segments(seg, cfg)
    rho_bb = float(noise["rho_bb"])
    phi_b = max(float(noise["phi_b"]), cfg.phi_min)
    eps = float(cfg.eps_tag)
    cache = {} if cache is None else cache
    groups = {k: g for k, g in pcs.groupby("segment_id", sort=False)}
    curves: list[BafCurve | None] = []
    ps_rows: list = []
    for i, row in seg.iterrows():
        if kind[i] not in BAF_KINDS:
            curves.append(None)
            ps_rows.append(None)
            continue
        g = groups.get(row["segment_id"])
        if g is None or g["n_h1"].add(g["n_h2"]).sum() <= 0:
            raise ValueError(f"segment {row['segment_id']} is phased but has no haplotagged pieces")
        a, n = lik.effective_counts(g["n_h1"].to_numpy(float),
                                    g["n_h1"].to_numpy(float) + g["n_h2"].to_numpy(float), phi_b)
        key = (row["segment_id"], row["start"], row["end"], len(a), float(n.sum()), phi_b, rho_bb,
               float(cfg.switch_rate))
        if key not in cache:
            if cfg.switch_rate > 0:
                keys, rows = lik.chains_grid(a, n, g["ps"], (g["start"] + g["end"]) / 2, rho_bb, eps,
                                             cfg.switch_rate, B_SPLINE_GRID)
                total = rows.sum(axis=0)
            else:
                rows = lik.pieces_grid(a, n, rho_bb, eps, B_SPLINE_GRID)
                total = rows.sum(axis=0)   # summed as in 0.2.0, before grouping
                keys, inv = np.unique(g["ps"].to_numpy(np.int64), return_inverse=True)
                if keys.size < len(rows):  # sum the pieces of one phase set
                    summed = np.zeros((keys.size, rows.shape[1]))
                    np.add.at(summed, inv, rows)
                    rows = summed
            cache[key] = (BafCurve.from_values(total), (np.asarray(keys), rows))
        curves.append(cache[key][0])
        ps_rows.append(cache[key][1])
    tested = seg["n_reads"].to_numpy(float) >= MIN_READS_TESTED
    return Prepared(seg=seg, pieces=pcs, kind=kind, base_flags=base_flags, curves=curves,
                    tested=tested, rho_bb=rho_bb, eps=eps, kappa=float(noise["kappa"]), phi_b=phi_b,
                    cache=cache, ps_rows=ps_rows, sigma_wave=float(noise.get("sigma_wave", 0.0) or 0.0))


# --------------------------------------------------------------------------- #
# systematic allowances (Config.systematic_allowance)
# --------------------------------------------------------------------------- #
FLIP_FRAC_SWITCHES = 0.03
"""flip_frac when phase switches are modelled (switch_rate > 0): minority share of the
molecules in clonal LOH in pieces cut at 50 kb, real COLO829 and HG008 counts (1.5 and
2.2%), rounded up."""
FLIP_FRAC_PIECES = 0.06
"""flip_frac without the switch model: the same share in uncut pieces (3.9 and 5.6%)."""


def flip_frac_of(cfg: Config) -> float:
    """The haplotype allowance in force: 0 without systematic_allowance, else
    cfg.flip_frac, or by default FLIP_FRAC_SWITCHES / FLIP_FRAC_PIECES by switch_rate."""
    if not getattr(cfg, "systematic_allowance", False):
        return 0.0
    f = getattr(cfg, "flip_frac", None)
    if f is None:
        return FLIP_FRAC_SWITCHES if cfg.switch_rate > 0 else FLIP_FRAC_PIECES
    f = float(f)
    if not 0.0 <= f < 0.5:
        raise ValueError(f"flip_frac must be in [0, 0.5), not {f}")
    return f


def systematic_view(prep: Prepared, cfg: Config) -> Prepared:
    """``prep`` as the subclonal stage sees it with cfg.systematic_allowance: depth SD
    sqrt(se_r^2 + (sigma_wave r)^2), minimum depth deviation max(margin_r, floor_z
    sigma_wave), and the haplotype allowance flip_frac. A shallow copy (curves and cache
    shared); without the allowance ``prep`` itself. The purity/ploidy fit uses ``prep``."""
    if not getattr(cfg, "systematic_allowance", False):
        return prep
    v = copy.copy(prep)
    sw = float(prep.sigma_wave)
    v.se_r = np.sqrt(prep.se_r**2 + (sw * prep.r) ** 2)
    v.margin_r_eff = max(float(cfg.margin_r), float(cfg.floor_z) * sw)
    v.flip_frac = flip_frac_of(cfg)
    return v


def b_allowed_low(b, flip: float):
    """Lower end of the expected folded fraction b when a share ``flip`` of the molecules
    may carry switched labels: 0.5 + (b - 0.5)(1 - 2 flip)."""
    return 0.5 + (np.asarray(b, float) - 0.5) * (1.0 - 2.0 * flip)


def _ll_hap(prep: Prepared, curve: BafCurve, b_exp) -> np.ndarray:
    """Haplotype log-likelihood of expected folded fraction(s) b_exp, maximised over the
    allowance interval [b_allowed_low(b), b] when prep.flip_frac > 0."""
    if prep.flip_frac > 0:
        b = np.clip(np.asarray(b_exp, float), 0.5, 1.0)
        return curve.max_in(b_allowed_low(b, prep.flip_frac), b)
    return curve(b_exp)


# --------------------------------------------------------------------------- #
# per-segment likelihood pieces
# --------------------------------------------------------------------------- #
def _baf_max_in(curve: BafCurve, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Maximum of the haplotype log-likelihood over each interval [lo, hi]."""
    lo = np.atleast_1d(lo)
    hi = np.atleast_1d(hi)
    t = np.linspace(0.0, 1.0, BAF_INTERVAL_POINTS)
    pts = lo[:, None] + (hi - lo)[:, None] * t[None, :]
    pts = np.concatenate([pts, np.clip(curve.b_hat, lo, hi)[:, None]], axis=1)
    return curve(pts).max(axis=1)


def _ll_margin(prep: Prepared, i: int, r_exp: np.ndarray, b_exp: np.ndarray, cfg: Config) -> np.ndarray:
    """Log-likelihood when expected (r, b) may move within the equivalence margins."""
    r, se = prep.r[i], prep.se_r[i]
    rc = np.clip(r, r_exp * (1.0 - cfg.margin_r), r_exp * (1.0 + cfg.margin_r))
    ll = lik.depth_loglik(r, se, rc)
    curve = prep.curves[i]
    if curve is not None:
        lo = np.clip(b_exp - cfg.margin_baf, 0.5, 1.0)
        hi = np.clip(b_exp + cfg.margin_baf, 0.5, 1.0)
        ll = ll + _baf_max_in(curve, lo, hi)
    return ll


def _ll_exact(prep: Prepared, i: int, r_exp: np.ndarray, b_exp: np.ndarray,
              curve: BafCurve | None = None) -> np.ndarray:
    """Log-likelihood of expected (r, b); ``curve`` replaces the segment's haplotype curve
    (leave-one-out of robust_pieces). The haplotype allowance applies when in force."""
    ll = lik.depth_loglik(prep.r[i], prep.se_r[i], r_exp)
    curve = prep.curves[i] if curve is None else curve
    if curve is not None:
        ll = ll + _ll_hap(prep, curve, b_exp)
    return ll


def _raw(prep: Prepared, rho: float, psi: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Continuous (n_tot, n_maj, n_min); n_maj/n_min NaN for segments without BAF."""
    rho = min(float(rho), RHO_NUMERIC_MAX)
    n_tot = lik.raw_total_copy_number(prep.r, rho, psi, prep.normal_cn)
    n_maj, n_min = lik.raw_copy_numbers(prep.r, prep.b_hat, rho, psi)
    return n_tot, n_maj, n_min


def _int_range(x: float) -> np.ndarray:
    lo = max(int(np.floor(x)) - 1, 0)
    hi = max(int(np.ceil(x)) + 1, 1)
    return np.arange(lo, hi + 1)


def _clonal_states(kind: int, n_tot: float, n_maj: float, n_min: float) -> np.ndarray:
    """Integer states [k, 2] around the raw copy numbers (total kinds: (t, 0))."""
    if kind in BAF_KINDS:
        ii = _int_range(n_maj)
        jj = _int_range(n_min)
        st = np.array([(i, j) for i in ii for j in jj if i >= j], float)
        if st.size == 0:  # raw minor above raw major cannot happen with b >= 0.5
            raise AssertionError("no clonal state with n_maj >= n_min")
        return st
    tt = _int_range(n_tot)
    return np.stack([tt, np.zeros_like(tt)], axis=1).astype(float)


def _free_ll(prep: Prepared, i: int, rho: float, psi: float, n_tot: float, n_maj: float,
             n_min: float, curve: BafCurve | None = None) -> float:
    """Maximum log-likelihood over continuous copy numbers with n_maj >= n_min >= 0."""
    r, se, ncn = prep.r[i], prep.se_r[i], prep.normal_cn[i]
    curve = prep.curves[i] if curve is None else curve
    if curve is None:
        if n_tot >= 0:
            return float(lik.depth_loglik(r, se, r))
        r0, _ = expected_rb(0.0, 0.0, rho, psi, ncn)
        return float(lik.depth_loglik(r, se, r0))
    if n_min >= 0:
        return float(lik.depth_loglik(r, se, r)) + curve.ll_hat

    def nll(x: float) -> float:  # boundary n_min = 0
        r_e, b_e = expected_rb(x, 0.0, rho, psi, ncn)
        return -float(np.squeeze(_ll_exact(prep, i, r_e, b_e, curve)))

    hi = max(n_tot, n_maj, 1.0) + 2.0
    res = minimize_scalar(nll, bounds=(0.0, hi), method="bounded", options=dict(xatol=1e-6))
    return max(-float(res.fun), -nll(0.0))


# --------------------------------------------------------------------------- #
# clonal test
# --------------------------------------------------------------------------- #
@dataclass
class ClonalTest:
    """Per-segment result of the clonal test at one (rho, psi)."""

    n_tot_raw: np.ndarray
    n_maj_raw: np.ndarray
    n_min_raw: np.ndarray
    state: np.ndarray        # [n, 2] best clonal state (total kinds: (t, 0))
    l_clonal: np.ndarray
    l_free: np.ndarray
    lrt: np.ndarray
    df: np.ndarray
    p: np.ndarray
    q: np.ndarray
    high_cn: np.ndarray
    in_test: np.ndarray      # tested and not high_cn
    dev_b: np.ndarray        # |b_hat - b of the best clonal state| (NaN without BAF)
    dev_r: np.ndarray        # |r - r of the best clonal state| / r of that state
    significant: np.ndarray  # tested and q <= fdr against the best clonal state
    subclonal: np.ndarray    # the decision: significant, and far enough from the clonal state
    infeasible: np.ndarray   # the data lie significantly outside what any non-negative copy
                             # numbers can produce at this (rho, psi), by at least a margin
    p_adj: np.ndarray = None  # p after the look-elsewhere factor (p itself with "bh")
    p_cut: float = np.nan     # largest p_adj called significant (the multiplicity cut-off)
    margin_r: float = np.nan  # minimum depth deviation in force


#: Floor of the expected depth ratio when the depth deviation is expressed relative to it.
#: A homozygous deletion in a pure tumour expects a ratio near 0, where a relative
#: deviation is meaningless; 0.05 is a twentieth of the diploid level.
DEV_R_FLOOR = 0.05


def _adjust(p: np.ndarray, in_test: np.ndarray, length: np.ndarray, cfg: Config) -> np.ndarray:
    """Multiplicity-adjusted p-values of the tested segments (cfg.clonal_multiplicity)."""
    p_adj = p
    if cfg.clonal_multiplicity != "bh":
        # look-elsewhere: a segment of length L is the most deviant of about G / L positions
        total = float(np.sum(length[in_test])) if cfg.scan_genome_length is None else float(cfg.scan_genome_length)
        p_adj = np.minimum(1.0, p * total / np.maximum(length, 1.0))
    if cfg.clonal_multiplicity == "scan":
        return np.where(in_test, p_adj, np.nan)
    return benjamini_hochberg(np.where(in_test, p_adj, np.nan))


def clonal_test(prep: Prepared, rho: float, psi: float, cfg: Config) -> ClonalTest:
    """Best clonal state of every segment, the likelihood-ratio test against it, and the
    decision whether the segment is subclonal.

    cfg.clonal_rule == "min_deviation" (Battenberg's rule): the test is against the clonal
    state itself, and the segment is subclonal only if, in addition, its estimate lies at
    least a margin away from that state: b by cfg.margin_baf, or the depth ratio by
    cfg.margin_r (relative). The margins are minimum effect sizes on the estimate.
    cfg.clonal_rule == "interval": the clonal state's expected (r, b) may move within the
    margins and the segment must be significantly beyond them.
    """
    if cfg.clonal_rule not in ("min_deviation", "interval"):
        raise ValueError(f"unknown clonal_rule {cfg.clonal_rule!r}; use 'min_deviation' or 'interval'")
    interval = cfg.clonal_rule == "interval"
    n = len(prep.seg)
    n_tot, n_maj, n_min = _raw(prep, rho, psi)
    high = n_tot > cfg.max_cn
    state = np.zeros((n, 2))
    l_cl = np.full(n, np.nan)
    l_fr = np.full(n, np.nan)
    l_un = np.full(n, np.nan)
    dev_b = np.full(n, np.nan)
    dev_r = np.full(n, np.nan)
    df = np.where(np.isin(prep.kind, BAF_KINDS), 2.0, 1.0)
    for i in range(n):
        if high[i]:
            state[i] = (max(round(float(n_tot[i])), 0), 0)
            continue
        st = _clonal_states(int(prep.kind[i]), n_tot[i], n_maj[i], n_min[i])
        r_e, b_e = expected_rb(st[:, 0], st[:, 1], rho, psi, prep.normal_cn[i])
        ll = _ll_margin(prep, i, r_e, b_e, cfg) if interval else _ll_exact(prep, i, r_e, b_e)
        k = int(np.argmax(ll))
        state[i] = st[k]
        l_cl[i] = ll[k]
        l_fr[i] = _free_ll(prep, i, rho, psi, n_tot[i], n_maj[i], n_min[i])
        # the same maximum without the constraint n_maj >= n_min >= 0
        l_un[i] = float(lik.depth_loglik(prep.r[i], prep.se_r[i], prep.r[i])) \
            + (prep.curves[i].ll_hat if prep.curves[i] is not None else 0.0)
        dev_r[i] = abs(prep.r[i] - r_e[k]) / max(float(r_e[k]), DEV_R_FLOOR)
        if prep.curves[i] is not None:
            dev_b[i] = _dev_b(prep, prep.curves[i].b_hat, float(_fold(np.atleast_1d(b_e[k]))[0]))
    lrt = np.maximum(2.0 * (l_fr - l_cl), 0.0)
    p = chi2.sf(lrt, df)
    in_test = prep.tested & ~high
    if cfg.clonal_multiplicity not in ("bh", "scan_bh", "scan"):
        raise ValueError(f"unknown clonal_multiplicity {cfg.clonal_multiplicity!r}; use 'bh', 'scan_bh' or 'scan'")
    length = prep.seg["end"].to_numpy(float) - prep.seg["start"].to_numpy(float)
    q = _adjust(p, in_test, length, cfg)
    significant = in_test & (q <= cfg.fdr)
    margin_r = cfg.margin_r if prep.margin_r_eff is None else float(prep.margin_r_eff)
    far = (np.nan_to_num(dev_b, nan=0.0) >= cfg.margin_baf) | (np.nan_to_num(dev_r, nan=0.0) >= margin_r)
    subclonal = significant if interval else significant & far
    # Infeasible: the unconstrained fit beats the best non-negative copy numbers. No mixture
    # of states explains such a segment; it says that purity (or psi) is wrong.
    lrt_inf = np.maximum(2.0 * (l_un - l_fr), 0.0)
    q_inf = _adjust(chi2.sf(lrt_inf, df), in_test, length, cfg)
    infeasible = in_test & (q_inf <= cfg.fdr) & far
    return ClonalTest(n_tot_raw=n_tot, n_maj_raw=n_maj, n_min_raw=n_min, state=state,
                      l_clonal=l_cl, l_free=l_fr, lrt=np.where(high, np.nan, lrt), df=df,
                      p=np.where(high, np.nan, p), q=q, high_cn=high, in_test=in_test,
                      dev_b=dev_b, dev_r=dev_r, significant=significant, subclonal=subclonal,
                      infeasible=infeasible, p_adj=_p_adjusted(p, length, in_test, cfg),
                      p_cut=_p_cut(p, length, in_test, significant, cfg), margin_r=margin_r)


def _dev_b(prep: Prepared, b_hat: float, b_state: float) -> float:
    """Distance of the estimate from the state's allowed fractions: |b_hat - b| without
    the allowance, else from the interval [b_allowed_low(b), b]."""
    if prep.flip_frac > 0:
        lo = float(b_allowed_low(b_state, prep.flip_frac))
        return float(max(lo - b_hat, b_hat - b_state, 0.0))
    return abs(b_hat - b_state)


def _p_adjusted(p: np.ndarray, length: np.ndarray, in_test: np.ndarray, cfg: Config) -> np.ndarray:
    """p after the look-elsewhere factor of cfg.clonal_multiplicity (p itself with "bh")."""
    if cfg.clonal_multiplicity == "bh":
        return np.asarray(p, float)
    total = float(np.sum(length[in_test])) if cfg.scan_genome_length is None else float(cfg.scan_genome_length)
    return np.minimum(1.0, p * total / np.maximum(length, 1.0))


def _p_cut(p, length, in_test, significant, cfg: Config) -> float:
    """The Benjamini-Hochberg cut-off on look-elsewhere-adjusted p of this test: with k of
    m tested segments significant, any p_adj <= k fdr / m passes (with "scan": fdr)."""
    if cfg.clonal_multiplicity == "scan":
        return float(cfg.fdr)
    m = int(np.sum(in_test & np.isfinite(p)))
    k = int(np.sum(significant))
    return float(k * cfg.fdr / m) if (m > 0 and k > 0) else float("nan")


# --------------------------------------------------------------------------- #
# two-state fit
# --------------------------------------------------------------------------- #
def _candidate_pairs(kind: int, n_tot: float, n_maj: float, n_min: float) -> list[tuple[tuple, tuple]]:
    """Unordered pairs of distinct states differing by at most one copy per allele."""
    # Raw copy numbers can be negative at a (rho, psi) that is wrong for the segment (for
    # example a purity too low for its allelic imbalance); the neighbourhood is then
    # centred on the nearest state that exists, so there is always a pair to fit.
    if kind not in BAF_KINDS:
        t0 = max(int(np.round(n_tot)), 0)
        return [((t, 0), (t + 1, 0)) for t in (t0 - 1, t0) if t >= 0]
    cj = max(int(np.round(n_min)), 0)
    ci = max(int(np.round(n_maj)), cj)
    pts = [(i, j) for i in range(ci - 1, ci + 2) for j in range(cj - 1, cj + 2) if i >= j >= 0]
    pairs = []
    for x in range(len(pts)):
        for y in range(x + 1, len(pts)):
            p, q = pts[x], pts[y]
            if max(abs(p[0] - q[0]), abs(p[1] - q[1])) == 1:
                pairs.append((p, q))
    return pairs


def _pair_ll_fn(prep: Prepared, i: int, rho: float, psi: float, s1, s2, margin_cfg: Config | None = None):
    """l(t) for mixture t * s1 + (1 - t) * s2; with margins when ``margin_cfg`` is given."""
    ncn = prep.normal_cn[i]
    a1, b1 = float(s1[0]), float(s1[1])
    a2, b2 = float(s2[0]), float(s2[1])

    def f(t):
        t = np.asarray(t, float)
        r_e, b_e = expected_rb(t * a1 + (1 - t) * a2, t * b1 + (1 - t) * b2, rho, psi, ncn)
        if margin_cfg is None:
            return _ll_exact(prep, i, r_e, b_e)
        return _ll_margin(prep, i, np.atleast_1d(r_e), np.atleast_1d(b_e), margin_cfg)

    return f


def _maximise_tau(f) -> tuple[float, float]:
    g = f(TAU_GRID)
    k = int(np.argmax(g))
    lo = max(TAU_GRID[k] - TAU_POLISH, 0.0)
    hi = min(TAU_GRID[k] + TAU_POLISH, 1.0)
    res = minimize_scalar(lambda t: -float(f(t)), bounds=(lo, hi), method="bounded",
                          options=dict(xatol=1e-6))
    if -res.fun >= g[k]:
        return float(res.x), -float(res.fun)
    return float(TAU_GRID[k]), float(g[k])


def _interval(f, t_hat: float, l_hat: float) -> tuple[float, float, float]:
    """SE from curvature and 95% likelihood interval of t."""
    h = CURVATURE_STEP
    t0 = min(max(t_hat, h), 1.0 - h)
    curv = -(float(f(t0 + h)) - 2.0 * float(f(t0)) + float(f(t0 - h))) / h**2
    se = float(1.0 / np.sqrt(curv)) if curv > 0 else np.nan

    def g(t: float) -> float:
        return 2.0 * (l_hat - float(f(t))) - CHI2_95_1

    lo = 0.0 if (t_hat <= 0.0 or g(0.0) <= 0) else brentq(g, 0.0, t_hat, xtol=1e-6)
    hi = 1.0 if (t_hat >= 1.0 or g(1.0) <= 0) else brentq(g, t_hat, 1.0, xtol=1e-6)
    return se, float(lo), float(hi)


def _two_state(prep: Prepared, i: int, rho: float, psi: float, ct: ClonalTest, cfg: Config) -> dict:
    """Fit all candidate pairs of segment i; return the chosen call and the alternatives."""
    kind = int(prep.kind[i])
    pairs = _candidate_pairs(kind, ct.n_tot_raw[i], ct.n_maj_raw[i], ct.n_min_raw[i])
    fits = []
    for s1, s2 in pairs:
        f = _pair_ll_fn(prep, i, rho, psi, s1, s2)
        t, l_pair = _maximise_tau(f)
        both = abs(s1[0] - s2[0]) == 1 and abs(s1[1] - s2[1]) == 1
        fits.append(dict(s1=s1, s2=s2, t=t, ll=l_pair, both=both, f=f))
    fits.sort(key=lambda d: -d["ll"])
    single = [d for d in fits if not d["both"]]
    best = fits[0]
    if best["both"] and single and 2.0 * (best["ll"] - single[0]["ll"]) <= CHI2_95_1:
        best = single[0]
    flags: list[str] = []
    se, lo, hi = _interval(best["f"], best["t"], best["ll"])
    t = best["t"]
    s1, s2 = best["s1"], best["s2"]
    if t < 0.5:  # report the state with the larger fraction first
        s1, s2, t, lo, hi = s2, s1, 1.0 - t, 1.0 - hi, 1.0 - lo
    # adequacy of the two-state model, with the same margins as the clonal test
    fm = _pair_ll_fn(prep, i, rho, psi, best["s1"], best["s2"], margin_cfg=cfg)
    l_margin = max(float(np.max(fm(TAU_GRID))), best["ll"])
    if 2.0 * (ct.l_free[i] - l_margin) > COMPLEX_THRESHOLD:
        flags.append("complex")
    others = [d for d in fits if d is not best]
    if any(abs(2.0 * (best["ll"] - d["ll"])) < AMBIGUOUS_PAIR_DELTA for d in others):
        flags.append("ambiguous_pair")
    alts = []
    for rank, d in enumerate(others, start=2):
        a1, a2, ta = d["s1"], d["s2"], d["t"]
        if ta < 0.5:
            a1, a2, ta = a2, a1, 1.0 - ta
        alts.append(dict(rank=rank, s1=a1, s2=a2, frac1=ta, ll=d["ll"],
                         delta_2loglik=2.0 * (best["ll"] - d["ll"])))
    return dict(s1=s1, s2=s2, frac1=t, se=se, lo=lo, hi=hi, ll=best["ll"], flags=flags, alts=alts)


# --------------------------------------------------------------------------- #
# calling
# --------------------------------------------------------------------------- #
ALT_COLUMNS = ["segment_id", "rank", "n_maj1", "n_min1", "n_tot1", "frac1", "n_maj2", "n_min2",
               "n_tot2", "frac2", "loglik", "delta_2loglik"]


def _report_state(kind: int, s, rho: float, cfg: Config, high_cn: bool = False) -> tuple[float, float, float]:
    """(n_maj, n_min, n_tot) as reported for a state (total kinds carry (t, 0)).

    Alleles are NaN where they cannot be told apart (total-only, germline ROH, high_cn
    phased segments, tumour-only deserts whose minor-allele bound allows a copy);
    hemizygous segments report (t, 0); tumour-only deserts report (t, 0) when the
    callable-minor bound is below one copy.
    """
    t = float(s[0] + s[1])
    if kind == KIND_HEMI:
        return t, 0.0, t
    if kind == KIND_DESERT:
        if float(desert_minor_bound(t, rho, cfg)) < 1.0:
            return t, 0.0, t
        return np.nan, np.nan, t
    if kind in (KIND_TOTAL, KIND_ROH) or high_cn:
        return np.nan, np.nan, t
    return float(s[0]), float(s[1]), t


def _robust_fail(prep: Prepared, rho: float, psi: float, ct: ClonalTest, cfg: Config) -> np.ndarray:
    """Segments whose subclonal call does not survive leaving out one phase set
    (cfg.robust_pieces).

    Only calls whose depth deviation is under its minimum are checked: they rest on the
    haplotype fraction, and one phase set with switched or biased labels can make one.
    For each phase set the segment's haplotype curve minus that phase set's stored row
    is tested as the whole was: best clonal state, free fit, likelihood ratio, the same
    look-elsewhere factor and the cut-off of this test (ClonalTest.p_cut), and the
    deviation of the estimate against margin_baf. A segment with one phase set fails.
    """
    out = np.zeros(len(prep.seg), bool)
    if not getattr(cfg, "robust_pieces", False):
        return out
    length = prep.seg["end"].to_numpy(float) - prep.seg["start"].to_numpy(float)
    total = float(np.sum(length[ct.in_test])) if cfg.scan_genome_length is None else float(cfg.scan_genome_length)
    for i in np.flatnonzero(ct.subclonal):
        curve = prep.curves[i]
        if curve is None or prep.ps_rows[i] is None or not (ct.dev_r[i] < ct.margin_r):
            continue
        _, rows = prep.ps_rows[i]
        if rows.shape[0] < 2:
            out[i] = True
            continue
        whole = rows.sum(axis=0)
        factor = 1.0 if cfg.clonal_multiplicity == "bh" else total / max(length[i], 1.0)
        for j in range(rows.shape[0]):
            c = BafCurve.from_values(whole - rows[j])
            n_maj, n_min = lik.raw_copy_numbers(prep.r[i], c.b_hat, min(float(rho), RHO_NUMERIC_MAX), psi)
            n_maj, n_min = float(n_maj), float(n_min)
            st = _clonal_states(int(prep.kind[i]), ct.n_tot_raw[i], n_maj, n_min)
            r_e, b_e = expected_rb(st[:, 0], st[:, 1], rho, psi, prep.normal_cn[i])
            ll = _ll_exact(prep, i, r_e, b_e, c)
            k = int(np.argmax(ll))
            l_fr = _free_ll(prep, i, rho, psi, ct.n_tot_raw[i], n_maj, n_min, c)
            p = float(chi2.sf(max(2.0 * (l_fr - float(ll[k])), 0.0), ct.df[i]))
            significant = min(1.0, p * factor) <= ct.p_cut
            far = _dev_b(prep, c.b_hat, float(_fold(np.atleast_1d(b_e[k]))[0])) >= cfg.margin_baf
            if not (significant and far):
                out[i] = True
                break
    return out


def _call_once(prep: Prepared, rho: float, psi: float, cfg: Config) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Call every segment of ``prep`` (no merging)."""
    ct = clonal_test(prep, rho, psi, cfg)
    fragile = _robust_fail(prep, rho, psi, ct, cfg)
    n = len(prep.seg)
    out = {c: np.full(n, np.nan) for c in CALL_COLUMNS if c not in ("call", "flags")}
    call = np.array(["clonal"] * n, dtype=object)
    flags_out: list[str] = []
    alt_rows: list[dict] = []
    ids = prep.seg["segment_id"].to_numpy()

    def put(i: int, k: int, st, frac: float) -> None:
        m, mn, t = _report_state(int(prep.kind[i]), st, rho, cfg, bool(ct.high_cn[i]))
        out[f"n_maj{k}"][i], out[f"n_min{k}"][i], out[f"n_tot{k}"][i], out[f"frac{k}"][i] = m, mn, t, frac

    for i in range(n):
        kind = int(prep.kind[i])
        flags = list(prep.base_flags[i])
        if not prep.tested[i]:
            flags.append("low_conf")
        if ct.high_cn[i]:
            flags.append("high_cn")
        put(i, 1, ct.state[i], 1.0)
        out["frac2"][i] = 0.0
        if ct.in_test[i] and ct.q[i] <= cfg.fdr and not ct.subclonal[i]:
            flags.append("below_min_deviation")  # significant, but closer to the clonal state than the margins
        if fragile[i]:
            flags.append("one_phase_set")  # rests on haplotypes and on one phase set
        if ct.subclonal[i] and not fragile[i]:
            res = _two_state(prep, i, rho, psi, ct, cfg)
            flags.extend(res["flags"])
            if min(res["frac1"], 1.0 - res["frac1"]) < cfg.tau_min:
                flags.append("margin")
                put(i, 1, res["s1"], 1.0)
            else:
                call[i] = "subclonal"
                put(i, 1, res["s1"], res["frac1"])
                put(i, 2, res["s2"], 1.0 - res["frac1"])
                out["frac1_se"][i], out["frac1_lo"][i], out["frac1_hi"][i] = res["se"], res["lo"], res["hi"]
            for a in res["alts"]:
                am1, an1, at1 = _report_state(kind, a["s1"], rho, cfg)
                am2, an2, at2 = _report_state(kind, a["s2"], rho, cfg)
                alt_rows.append(dict(segment_id=ids[i], rank=a["rank"], n_maj1=am1, n_min1=an1, n_tot1=at1,
                                     frac1=a["frac1"], n_maj2=am2, n_min2=an2, n_tot2=at2,
                                     frac2=1.0 - a["frac1"], loglik=a["ll"],
                                     delta_2loglik=a["delta_2loglik"]))
        if np.isnan(out["n_maj1"][i]) or (call[i] == "subclonal" and np.isnan(out["n_maj2"][i])):
            flags.append("total_only")
        flags_out.append(";".join(dict.fromkeys(flags)))
    out["n_tot_raw"] = ct.n_tot_raw
    out["n_maj_raw"] = ct.n_maj_raw
    out["n_min_raw"] = ct.n_min_raw
    out["lrt_clonal"], out["p_clonal"], out["q_clonal"] = ct.lrt, ct.p, ct.q
    sub = call == "subclonal"
    f1, f2 = out["frac1"], np.where(sub, out["frac2"], 0.0)
    out["n_maj"] = np.where(sub, f1 * out["n_maj1"] + f2 * out["n_maj2"], out["n_maj1"])
    out["n_min"] = np.where(sub, f1 * out["n_min1"] + f2 * out["n_min2"], out["n_min1"])
    calls = prep.seg.copy()
    for c in CALL_COLUMNS:
        if c == "call":
            calls[c] = call
        elif c == "flags":
            calls[c] = flags_out
        else:
            calls[c] = out[c]
    alts = pd.DataFrame(alt_rows, columns=ALT_COLUMNS)
    return calls, alts


def total_copies(calls: pd.DataFrame) -> np.ndarray:
    """Fraction-weighted total copy number of each call (always defined)."""
    f1 = calls["frac1"].to_numpy(float)
    f2 = calls["frac2"].to_numpy(float)
    t2 = np.nan_to_num(calls["n_tot2"].to_numpy(float))
    return f1 * calls["n_tot1"].to_numpy(float) + np.where(f2 > 0, f2 * t2, 0.0)


# --------------------------------------------------------------------------- #
# merging
# --------------------------------------------------------------------------- #
def _merge_class(kind: int) -> int:
    return 0 if kind in BAF_KINDS else kind


def _same(x: float, y: float) -> bool:
    return (np.isnan(x) and np.isnan(y)) or x == y


def _state_key(row: pd.Series, k: int) -> tuple[float, float, float]:
    return tuple(float(np.nan_to_num(row[f"{c}{k}"], nan=-1.0)) for c in ("n_maj", "n_min", "n_tot"))


def _mergeable(c: pd.Series, d: pd.Series, kc: int, kd: int, cfg: Config) -> bool:
    if c["chrom"] != d["chrom"] or c["normal_cn"] != d["normal_cn"]:
        return False
    if d["start"] - c["end"] > cfg.max_gap:  # keep arm-level segments apart (centromeres)
        return False
    if _merge_class(kc) != _merge_class(kd) or c["call"] != d["call"]:
        return False
    if c["call"] == "clonal":
        return _state_key(c, 1) == _state_key(d, 1)
    sc = {_state_key(c, 1), _state_key(c, 2)}
    if sc != {_state_key(d, 1), _state_key(d, 2)}:
        return False
    ref = min(sc)  # fraction interval of a fixed reference state in both segments

    def interval(row: pd.Series) -> tuple[float, float]:
        if _state_key(row, 1) == ref:
            return row["frac1_lo"], row["frac1_hi"]
        return 1.0 - row["frac1_hi"], 1.0 - row["frac1_lo"]

    lo1, hi1 = interval(c)
    lo2, hi2 = interval(d)
    return bool(max(lo1, lo2) <= min(hi1, hi2))


def _rejoin_pieces(g: pd.DataFrame, prep: Prepared, b: float) -> pd.DataFrame:
    """Re-join pieces of one phase set split by an old boundary when their orientation
    posteriors (at the merged segment's b) agree beyond REJOIN_POSTERIOR."""
    if not np.isfinite(b) or not g.duplicated(["chrom", "ps"]).any():
        return g
    a, n = lik.effective_counts(g["n_h1"].to_numpy(float),
                                g["n_h1"].to_numpy(float) + g["n_h2"].to_numpy(float), prep.phi_b)
    post = lik.orientation_posterior(a, n, b, prep.rho_bb, prep.eps)
    g = g.assign(_side=np.where(post > REJOIN_POSTERIOR, 1, np.where(post < 1 - REJOIN_POSTERIOR, -1, 0)))
    out = []
    for _, h in g.groupby(["chrom", "ps"], sort=False):
        if len(h) > 1 and (h["_side"].iloc[0] != 0) and (h["_side"] == h["_side"].iloc[0]).all():
            row = h.iloc[0].copy()
            row["start"], row["end"] = h["start"].min(), h["end"].max()
            row["n_h1"], row["n_h2"] = h["n_h1"].sum(), h["n_h2"].sum()
            out.append(row.to_frame().T)
        else:
            out.append(h)
    res = pd.concat(out).drop(columns="_side")
    return res.astype({c: g[c].dtype for c in PIECE_COLUMNS})


def merge_calls(prep: Prepared, calls: pd.DataFrame, cfg: Config) -> tuple[pd.DataFrame, pd.DataFrame, bool]:
    """Merge adjacent segments with identical calls (DESIGN 4.6 step 5).

    Not across gaps longer than cfg.max_gap, nor between different kinds (phased,
    total-only, desert, ROH, hemizygous). Merged segments keep the id of their first
    member; depth is the n_bins-weighted mean with SE from :func:`lik.depth_se`
    (tumour and, if present, normal molecules), and b / se_b / lrt_balanced /
    p_balanced are re-estimated from the concatenated pieces (effective counts) with
    :func:`lik.baf_mle`. Pieces of one phase set on both sides of a merged boundary are
    re-joined when their orientations agree confidently.
    Returns (segments, pieces, merged_any).
    """
    n = len(calls)
    group = np.zeros(n, int)
    for i in range(1, n):
        same = _mergeable(calls.iloc[i - 1], calls.iloc[i], int(prep.kind[i - 1]), int(prep.kind[i]), cfg)
        group[i] = group[i - 1] if same else group[i - 1] + 1
    seg = prep.seg
    if n == 0 or group[-1] == n - 1:
        return seg.copy(), prep.pieces.copy(), False
    first_id = seg["segment_id"].to_numpy()[np.r_[0, np.flatnonzero(np.diff(group)) + 1]]
    id_map = dict(zip(seg["segment_id"], first_id[group]))
    pieces = prep.pieces.copy()
    pieces["segment_id"] = pieces["segment_id"].map(id_map).astype(prep.pieces["segment_id"].dtype)
    pgroups = {k: g for k, g in pieces.groupby("segment_id", sort=False)}
    rows, new_pieces = [], []
    for gi in range(group[-1] + 1):
        idx = np.flatnonzero(group == gi)
        sid = first_id[gi]
        g = pgroups.get(sid)
        if len(idx) == 1:
            rows.append(seg.iloc[idx[0]].to_dict())
            if g is not None:
                new_pieces.append(g)
            continue
        part = seg.iloc[idx]
        row = part.iloc[0].to_dict()
        row["end"] = part["end"].iloc[-1]
        w = part["n_bins"].to_numpy(float)
        for c in ("n_bins", "n_reads", "n_tagged"):
            row[c] = part[c].sum()
        nn = part["n_reads_normal"].to_numpy(float)
        row["n_reads_normal"] = float(np.nansum(nn)) if np.isfinite(nn).any() else np.nan
        r_val = part["r"].to_numpy(float)
        row["r"] = float(np.average(r_val, weights=w)) if w.sum() > 0 else float(r_val.mean())
        row["se_r"] = float(lik.depth_se(row["r"], row["n_reads"], prep.kappa, row["n_reads_normal"]))
        row["tag_frac"] = row["n_tagged"] / row["n_reads"] if row["n_reads"] > 0 else np.nan
        row["phased"] = bool(row["n_tagged"] >= cfg.min_tagged)
        row["b"], row["se_b"], row["lrt_balanced"], row["p_balanced"] = np.nan, np.nan, np.nan, 1.0
        if row["phased"] and g is not None:
            a, nt = lik.effective_counts(g["n_h1"].to_numpy(float),
                                         g["n_h1"].to_numpy(float) + g["n_h2"].to_numpy(float), prep.phi_b)
            if cfg.switch_rate > 0:
                mle = lik.chain_baf_mle(a, nt, g["ps"], (g["start"] + g["end"]) / 2, prep.rho_bb,
                                        prep.eps, cfg.switch_rate)
            else:
                mle = lik.baf_mle(a, nt, prep.rho_bb, prep.eps)
            row["b"], row["se_b"] = mle["b"], mle["se"]
            row["lrt_balanced"], row["p_balanced"] = mle["lrt_balanced"], mle["p_balanced"]
            if not cfg.switch_rate > 0:
                g = _rejoin_pieces(g, prep, row["b"])
        row["n_pieces"] = 0 if g is None else (g["ps"].nunique() if cfg.switch_rate > 0 else len(g))
        if g is not None:
            new_pieces.append(g)
        rows.append(row)
    new = pd.DataFrame(rows, columns=SEGMENT_COLUMNS)
    for c in SEGMENT_COLUMNS:
        new[c] = new[c].astype(seg[c].dtype)
    pcs = pd.concat(new_pieces, ignore_index=True) if new_pieces else pieces.iloc[:0]
    return new, pcs[PIECE_COLUMNS], True


def call_prepared(prep: Prepared, rho: float, psi: float, cfg: Config,
                  noise: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Call, merge once, re-call. Returns (calls, pieces re-keyed, alternatives).

    With cfg.systematic_allowance the calls are made on :func:`systematic_view` of
    ``prep``."""
    sprep = systematic_view(prep, cfg)
    calls, alts = _call_once(sprep, rho, psi, cfg)
    seg2, pcs2, merged = merge_calls(prep, calls, cfg)
    if not merged:
        return calls, prep.pieces.copy(), alts
    prep2 = prepare(seg2, pcs2, noise, cfg, cache=prep.cache)
    calls2, alts2 = _call_once(systematic_view(prep2, cfg), rho, psi, cfg)
    return calls2, prep2.pieces.copy(), alts2


def call_subclones(segments: pd.DataFrame, pieces: pd.DataFrame, rho: float, psi: float,
                   noise: dict, cfg: Config | None = None) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Clonal / subclonal calls of every segment at purity ``rho`` and scale ``psi``.

    Returns ``(calls, pieces, alternatives)``: calls have SEGMENT_COLUMNS + CALL_COLUMNS
    (after one round of merging), pieces are re-keyed to the merged segment ids, and
    alternatives list the other evaluated state pairs of subclonal-tested segments.
    """
    cfg = Config() if cfg is None else cfg
    if not (0.0 < rho <= 1.0) or not np.isfinite(psi) or psi <= 0:
        raise ValueError(f"invalid purity/psi: {rho}, {psi}")
    prep = prepare(segments, pieces, noise, cfg)
    return call_prepared(prep, rho, psi, cfg, noise)
