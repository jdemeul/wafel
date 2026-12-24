"""Purity / ploidy fitting (docs/DESIGN.md, section 4.5).

ASCAT's search on a (purity, psi) grid: continuous allele-specific copy numbers per
segment, length-weighted squared distance to the nearest non-negative integers, local
minima in a 7 x 7 neighbourhood as candidates, ASCAT's acceptance rules (plus wafel's
own cap on homozygous deletions) with staged relaxation. The best candidates are then refined on clonal segments only (weighted least
squares in observation space) and called with :mod:`wafel.subclonal`; solutions are
ranked by distance, with flags for close runners-up and for the classic ambiguity
between a subclonal and a higher-ploidy (whole-genome-doubled) clonal interpretation.

Public: :class:`FitResult`, :func:`grid_search`, :func:`refine`, :func:`fit_and_call`;
:func:`call_subclones` is re-exported from :mod:`wafel.subclonal`.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
import pandas as pd
from scipy.ndimage import minimum_filter
from scipy.optimize import least_squares
from scipy.stats import norm

from . import lik
from .schema import CALL_COLUMNS, SEGMENT_COLUMNS, SOLUTION_COLUMNS, Config
from .subclonal import (BAF_KINDS, KIND_BALANCED, KIND_DESERT, KIND_HEMI, KIND_PHASED,  # noqa: F401
                        SEX_AND_MITO, Prepared, call_prepared, call_subclones, classify_segments,
                        clonal_test, desert_minor_bound, prepare, total_copies)

__all__ = ["FitResult", "grid_search", "refine", "call_subclones", "fit_and_call"]

# --------------------------------------------------------------------------- #
# named constants
# --------------------------------------------------------------------------- #
PSI_PAD = 0.5
"""psi axis = ploidy range widened by 0.5 on both sides (as ASCAT): psi is the ploidy
implied by the depth normalisation, which differs somewhat from the called ploidy."""
NEIGHBOURHOOD = 7
"""Local minima must be strict minima of a 7 x 7 window (ASCAT)."""
UNINFORMATIVE_DIST = 1.0 / 12.0
"""Distance of a segment none of whose terms is informative (all copy numbers above
max_cn): the mean squared distance to the nearest integer of a value uniform on the
lattice, so such segments neither favour nor penalise a grid point."""
N_REFINE = 5
"""Number of best accepted grid candidates that are refined and called."""
REFINE_MAX_DRHO = 0.05
"""Refinement may move purity by at most this much from the grid candidate."""
REFINE_MAX_DPSI = 0.3
"""Refinement may move psi by at most this much from the grid candidate."""
REFINE_ROUNDS = 5
"""At most five rounds of (identify clonal segments, re-optimise); stops early once a
least-squares round on clonal segments no longer moves."""
REFINE_MIN_CLONAL_FRAC = 0.2
"""If segments consistent with a clonal state cover less than 20% of the genome (the
start is off the lattice, so nearly everything fails the clonal test), the round
fits all segments to their nearest states with a robust loss instead of giving up."""
ROBUST_SCALE = 3.0
"""Cauchy loss scale in standardised-residual units: residuals beyond ~3 SE (segments
that are really subclonal or assigned the wrong state) are progressively ignored."""
REFINE_TOL_RHO = 1e-3
REFINE_TOL_PSI = 5e-3
"""Convergence: a round that moves purity and psi by less than this ends refinement."""
MOSTLY_SUBCLONAL_FRAC = 0.5
"""A chosen solution that calls more than half of the genome subclonal is flagged
``mostly_subclonal``: usually a sign of a wrong lattice rather than of biology."""
DEDUP_RHO = 0.01
DEDUP_PSI = 0.05
"""Refined candidates closer than this in both purity and psi are the same solution."""
AMBIGUOUS_REL = 0.10
"""Runner-up distance within 10% of the best: flag ``ambiguous``."""
ALT_MIN_SUBCLONAL = 0.02
"""Only check the subclonal-vs-higher-ploidy ambiguity when at least 2% of the genome
is called subclonal."""
ALT_REDUCTION = 0.5
"""A higher-ploidy alternative 'explains' the subclonal calls if it leaves at most half
of the subclonal genome fraction."""
ALT_MAX_HALVED_SUBCLONAL = 0.5
"""The half-ploidy counterpart is a credible alternative only if it leaves at least half
of the genome clonal; one that calls most of the genome subclonal is not."""
HALF_MATCH_RHO = 0.03
HALF_MATCH_PSI = 0.15
"""A listed solution within this of (k rho / (1 + (k - 1) rho), psi / k) is S's ploidy / k
counterpart (refinement moves both a little away from the exact transform)."""
MAX_HALVINGS = 3
"""At most three successive promotions by the lattice rule."""
LATTICE_DIVISORS = (2, 3)
"""Lattice jumps checked by the lattice rule: x2 (WGD versus 50% subclones) and x3
(subclones at 1/3 or 2/3 read as clonal states of a tripled genome)."""
PARSIMONY_MIN_DIFF = 0.01
"""The near-tie tie-break moves a solution forward only if it calls at least 1% less of
the genome subclonal."""
PARSIMONY_MAX_PLOIDY_RATIO = 1.25
"""With Config.parsimony_tiebreak "down", the tie-break may only move forward a solution
whose ploidy is at most 1.25 times the leader's: lower ploidies and small differences
pass, the x2 and x3 lattice jumps (and the x1.5 jump from a tripled to a doubled
reading) do not."""
PARSIMONY_MODES = ("down", "any", "off")
DISTANCE_TIE_DIGITS = 6
"""Distances equal to 6 significant digits are a tie, broken by the lower ploidy. Below
purity 0.5 the solution at purity rho / (1 - rho) with one more copy of every allele has
exactly the same distance when nothing breaks the equivalence; 0.2.0 ordered such ties by
rounding noise in the last digits (two V1 genomes flipped with the covariate refit's
changes of 0.02% in depth)."""
MIN_ABERRANT_FRAC = 0.03
MIN_ABERRANT_REGION = 0.005
"""Nonaberrant (ASCAT): at most 3% of the genome aberrant and no aberrant segment longer
than 0.5% of the genome."""
WGD_INTERCEPT, WGD_SLOPE = 2.9, 2.0
"""PCAWG whole-genome-doubling rule: ploidy > 2.9 - 2 x fraction of genome with LOH."""
RESTART_TIE = 0.01
"""Restarts whose non-clonal genome fraction is within 1% of the smallest are treated as
equally parsimonious; the one with the smallest ASCAT distance is taken."""
RESTART_ROUNDS = 3
"""Restarts are repeated from the end point they kept at most three times: one refinement
moves purity by at most REFINE_MAX_DRHO, and the unbiased purity can be further away."""
RESTART_MAX_INFEASIBLE = 0.01
"""A restart may not put more than 1% more of the genome beyond what non-negative copy
numbers can produce than the first refinement did."""
REFINE_SE_FLOOR_REL = 0.5
"""In the refinement, each residual's SE is combined in quadrature with half the
equivalence margin: systematic error of the margin's size should not let a few very
long segments dominate the purity/psi estimate."""
PSI_MIN = 0.05
"""psi must stay positive."""


# --------------------------------------------------------------------------- #
# result container
# --------------------------------------------------------------------------- #
@dataclass
class FitResult:
    rho: float            # purity (NaN if nonaberrant and not supplied)
    psi: float            # scale parameter
    ploidy: float         # length-weighted mean total copy number of the final calls
    solutions: pd.DataFrame      # schema.SOLUTION_COLUMNS, ranked, rank 1 = chosen
    calls: pd.DataFrame          # SEGMENT_COLUMNS + CALL_COLUMNS (after merging)
    pieces: pd.DataFrame         # pieces re-keyed to the merged segment ids
    alternatives: pd.DataFrame   # other two-state solutions, long format
    distance: np.ndarray         # [len(psi_axis), len(rho_axis)]
    rho_axis: np.ndarray
    psi_axis: np.ndarray
    flags: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------- #
# grid
# --------------------------------------------------------------------------- #
def axes(cfg: Config) -> tuple[np.ndarray, np.ndarray]:
    """(rho_axis, psi_axis) of the search grid."""
    lo, hi = cfg.purity_range
    rho = np.round(np.arange(lo, hi + cfg.purity_step / 2, cfg.purity_step), 10)
    plo, phi = cfg.ploidy_range
    psi = np.round(np.arange(plo - PSI_PAD, phi + PSI_PAD + cfg.psi_step / 2, cfg.psi_step), 10)
    return rho, psi


@dataclass
class _GridInput:
    r: np.ndarray
    b: np.ndarray          # b used (0.5 for balanced), NaN when not used
    use_b: np.ndarray      # bool: allele-specific distance
    weight: np.ndarray     # n_bins x balanced factor
    n_bins: np.ndarray
    normal_cn: np.ndarray
    kind: np.ndarray
    autosome: np.ndarray   # bool: not a sex / mitochondrial contig


def _grid_input(segments: pd.DataFrame, cfg: Config, b: np.ndarray | None = None) -> _GridInput:
    kind, _ = classify_segments(segments, cfg)
    use_b = np.isin(kind, BAF_KINDS)
    b = segments["b"].to_numpy(float) if b is None else b
    b = np.where(kind == KIND_BALANCED, 0.5, b)
    if np.any(use_b & ~np.isfinite(b)):
        raise ValueError("phased segment without a finite b")
    n_bins = segments["n_bins"].to_numpy(float)
    weight = n_bins * np.where(kind == KIND_BALANCED, cfg.balanced_weight, 1.0)
    return _GridInput(r=segments["r"].to_numpy(float), b=np.where(use_b, b, np.nan), use_b=use_b,
                      weight=weight, n_bins=n_bins, normal_cn=segments["normal_cn"].to_numpy(float),
                      kind=kind, autosome=~segments["chrom"].astype(str).isin(SEX_AND_MITO).to_numpy())


def _raw_grid(inp: _GridInput, rho: np.ndarray, psi: np.ndarray):
    """Continuous copy numbers broadcast over (psi, rho, segment)."""
    rho = np.minimum(rho, 1.0)
    n_maj, n_min = lik.raw_copy_numbers(inp.r, np.where(inp.use_b, inp.b, 0.5), rho, psi)
    n_tot = lik.raw_total_copy_number(inp.r, rho, psi, inp.normal_cn)
    return n_maj, n_min, n_tot


def _sqdist(x: np.ndarray) -> np.ndarray:
    return (x - np.maximum(np.round(x), 0.0)) ** 2


def _seg_distance(inp: _GridInput, n_maj, n_min, n_tot, max_cn: float) -> np.ndarray:
    """Per-segment distance: mean over informative alleles (phased) or total (others)."""
    inc_maj = n_maj <= max_cn
    inc_min = n_min <= max_cn
    d_ph_num = np.where(inc_maj, _sqdist(n_maj), 0.0) + np.where(inc_min, _sqdist(n_min), 0.0)
    d_ph_den = inc_maj.astype(float) + inc_min
    d_ph = np.where(d_ph_den > 0, d_ph_num / np.maximum(d_ph_den, 1.0), UNINFORMATIVE_DIST)
    d_tot = np.where(n_tot <= max_cn, _sqdist(n_tot), UNINFORMATIVE_DIST)
    return np.where(inp.use_b, d_ph, d_tot)


def _distance(inp: _GridInput, rho, psi, cfg: Config) -> np.ndarray:
    """Normalised distance (weighted mean squared distance per unit weight)."""
    n_maj, n_min, n_tot = _raw_grid(inp, rho, psi)
    d = _seg_distance(inp, n_maj, n_min, n_tot, cfg.max_cn)
    return (d * inp.weight).sum(axis=-1) / inp.weight.sum()


def distance_matrix(inp: _GridInput, rho_axis, psi_axis, cfg: Config, chunk: int = 24) -> np.ndarray:
    """Distance over the grid, [len(psi_axis), len(rho_axis)], chunked over psi."""
    out = np.empty((len(psi_axis), len(rho_axis)))
    rho = rho_axis[None, :, None]
    for s in range(0, len(psi_axis), chunk):
        psi = psi_axis[s:s + chunk, None, None]
        out[s:s + chunk] = _distance(inp, rho, psi, cfg)
    return out


def _rounded_metrics(inp: _GridInput, rho: float, psi: float, cfg: Config) -> dict:
    """Ploidy, homozygous-deletion, LOH and zero-allele fractions of the rounded states.

    Homozygous deletions are counted on autosomes only. Tumour-only het deserts whose
    callable-minor bound is below one copy count as LOH (one zero allele): at purity 1
    in tumour-only mode every LOH region is a desert.
    """
    n_maj, n_min, n_tot = _raw_grid(inp, np.asarray(rho), np.asarray(psi))
    maj = np.maximum(np.round(n_maj), 0.0)
    mnr = np.maximum(np.round(n_min), 0.0)
    tot = np.where(inp.use_b, maj + mnr, np.maximum(np.round(n_tot), 0.0))
    w = inp.n_bins
    ploidy = float(np.sum(tot * w) / w.sum())
    wa = w * inp.autosome
    homdel = float(np.sum(wa * (tot == 0)) / wa.sum()) if wa.sum() > 0 else 0.0
    ph = inp.use_b
    desert_loh = (inp.kind == KIND_DESERT) & (tot > 0) & (desert_minor_bound(tot, rho, cfg) < 1.0)
    loh_seg = (ph & (mnr == 0) & (tot > 0)) | desert_loh
    loh = float(np.sum(w * loh_seg) / w.sum())
    zeros = np.where(ph, (maj == 0).astype(float) + (mnr == 0), 2.0 * (tot == 0)) + desert_loh
    return dict(ploidy=ploidy, frac_homdel=homdel, frac_loh=loh,
                frac_zero=float(np.sum(w * zeros) / w.sum()))


def _local_minima(d: np.ndarray) -> np.ndarray:
    """Indices (i_psi, j_rho) of strict minima of a 7 x 7 window.

    Points within 3 of the psi edges or the lower purity edge cannot be minima; the upper
    purity edge (rho = 1) is padded with +inf so pure tumours can be found (ASCAT's
    third stage allows this border too).
    """
    h = NEIGHBOURHOOD // 2
    fp = np.ones((NEIGHBOURHOOD, NEIGHBOURHOOD), bool)
    fp[h, h] = False
    dd = np.where(np.isfinite(d), d, np.inf)
    nb = minimum_filter(dd, footprint=fp, mode="constant", cval=np.inf)
    ok = dd < nb
    ok[:h] = False
    ok[-h:] = False
    ok[:, :h] = False
    return np.argwhere(ok)


def _accept_stages(cfg: Config):
    """Acceptance with staged relaxation: (stage flag, predicate).

    Ploidy range, goodness of fit >= 80 and the zero-allele fraction (MINPERCZERO) are
    ASCAT's; the cap on homozygous deletions (cfg.max_homdel_frac) is wafel's own.
    """
    plo, phi = cfg.ploidy_range
    rlo = cfg.purity_range[0]

    def base(m):
        return plo <= m["ploidy"] <= phi and m["purity"] >= rlo

    def gof_homdel(m):
        return m["goodness_of_fit"] >= cfg.min_goodness_of_fit and m["frac_homdel"] <= cfg.max_homdel_frac

    return [
        ("", lambda m: base(m) and gof_homdel(m) and m["frac_zero"] > cfg.min_zero_frac),
        ("relaxed_zero", lambda m: base(m) and gof_homdel(m)),
        ("relaxed_gof", lambda m: base(m) and m["frac_homdel"] <= cfg.max_homdel_frac),
        ("relaxed_homdel", base),
        ("relaxed_ploidy", lambda m: True),
    ]


def _candidates(inp: _GridInput, d: np.ndarray, rho_axis, psi_axis, cfg: Config) -> pd.DataFrame:
    rows = []
    for i, j in _local_minima(d):
        m = dict(purity=float(rho_axis[j]), psi=float(psi_axis[i]), distance=float(d[i, j]),
                 goodness_of_fit=100.0 * (1.0 - d[i, j] / 0.25))
        m.update(_rounded_metrics(inp, m["purity"], m["psi"], cfg))
        rows.append(m)
    flag = ""
    if not rows:  # no local minimum at all: global minimum of the grid
        i, j = np.unravel_index(int(np.nanargmin(d)), d.shape)
        m = dict(purity=float(rho_axis[j]), psi=float(psi_axis[i]), distance=float(d[i, j]),
                 goodness_of_fit=100.0 * (1.0 - d[i, j] / 0.25))
        m.update(_rounded_metrics(inp, m["purity"], m["psi"], cfg))
        rows, flag = [m], "global_minimum"
        accepted = rows
    else:
        accepted = []
        for name, pred in _accept_stages(cfg):
            accepted = [m for m in rows if pred(m)]
            if accepted:
                flag = name
                break
    out = pd.DataFrame(accepted).sort_values("distance", kind="stable").reset_index(drop=True)
    out["rank"] = np.arange(1, len(out) + 1)
    out["n_segments"] = len(inp.r)
    out["flags"] = flag
    return out[["rank", "purity", "ploidy", "psi", "distance", "goodness_of_fit", "frac_homdel",
                "frac_loh", "n_segments", "flags"]]


def grid_search(segments: pd.DataFrame, cfg: Config | None = None
                ) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray]:
    """ASCAT grid search. Returns (candidates, distance matrix, rho_axis, psi_axis).

    ``candidates`` holds the accepted local minima (SOLUTION_COLUMNS subset) ranked by
    distance; ``flags`` names the relaxation stage that produced them ('' = none).
    ``distance`` is normalised by the total weight, so goodness_of_fit =
    100 (1 - distance / 0.25) is ASCAT's percentage of the theoretical maximum.
    """
    cfg = Config() if cfg is None else cfg
    inp = _grid_input(segments, cfg)
    rho_axis, psi_axis = axes(cfg)
    d = distance_matrix(inp, rho_axis, psi_axis, cfg)
    return _candidates(inp, d, rho_axis, psi_axis, cfg), d, rho_axis, psi_axis


# --------------------------------------------------------------------------- #
# refinement
# --------------------------------------------------------------------------- #
def _refine_prepared(prep: Prepared, rho0: float, psi0: float, cfg: Config) -> tuple[float, float]:
    """Weighted least squares in (r, b) space on clonal segments; see :func:`refine`."""
    lo = np.array([max(cfg.purity_range[0], rho0 - REFINE_MAX_DRHO), max(PSI_MIN, psi0 - REFINE_MAX_DPSI)])
    hi = np.array([min(cfg.purity_range[1], rho0 + REFINE_MAX_DRHO), psi0 + REFINE_MAX_DPSI])
    r_obs = prep.r
    se_r = np.sqrt(prep.se_r**2 + (REFINE_SE_FLOOR_REL * cfg.margin_r * r_obs) ** 2)
    b_obs = prep.b_hat
    se_b_in = prep.seg["se_b"].to_numpy(float)
    se_b = np.sqrt(se_b_in**2 + (REFINE_SE_FLOOR_REL * cfg.margin_baf) ** 2)
    ncn = prep.normal_cn
    w_all = prep.n_bins
    rho, psi = float(rho0), float(psi0)
    for _ in range(REFINE_ROUNDS):
        ct = clonal_test(prep, rho, psi, cfg)
        usable = ~ct.high_cn
        clonal = usable & ~ct.subclonal
        if clonal.sum() >= 2 and w_all[clonal].sum() >= REFINE_MIN_CLONAL_FRAC * w_all.sum():
            keep, loss = clonal, "linear"
        else:  # too few clonal segments at this point: robust fit over all of them
            keep, loss = usable, "cauchy"
        if keep.sum() < 2:
            raise ValueError("refinement needs at least two segments below max_cn")
        st = ct.state[keep]
        tot = st.sum(axis=1)
        use_b = np.isin(prep.kind[keep], BAF_KINDS) & (tot > 0) & np.isfinite(se_b[keep]) & np.isfinite(b_obs[keep])
        rk, srk, nk = r_obs[keep], se_r[keep], ncn[keep]
        bk, sbk = b_obs[keep][use_b], se_b[keep][use_b]
        sa, sb = st[use_b, 0], st[use_b, 1]

        def resid(x: np.ndarray) -> np.ndarray:
            rr, pp = min(x[0], 1.0 - 1e-9), x[1]
            res_r = (rk - lik.total_ratio(tot, rr, pp, nk)) / srk
            bp = lik.major_fraction(sa, sb, rr)
            res_b = (bk - np.maximum(bp, 1.0 - bp)) / sbk
            return np.concatenate([res_r, res_b])

        x0 = np.clip([rho, psi], lo, hi)
        sol = least_squares(resid, x0, bounds=(lo, hi), x_scale=[0.01, 0.05], method="trf",
                            loss=loss, f_scale=ROBUST_SCALE)
        moved = abs(sol.x[0] - rho) < REFINE_TOL_RHO and abs(sol.x[1] - psi) < REFINE_TOL_PSI
        rho, psi = float(sol.x[0]), float(sol.x[1])
        if moved and loss == "linear":
            break
    return rho, psi


def _off_lattice(prep: Prepared, rho: float, psi: float, cfg: Config) -> tuple[float, float]:
    """n_bins-weighted genome fractions (off the lattice, infeasible) at (rho, psi).

    Off the lattice: segments significantly different from their best clonal state, or
    infeasible. The minimum deviations of the subclonal call are deliberately not applied
    here: a purity at which weak subclonal segments merely slip inside those margins is
    not a better lattice. Infeasible: segments whose data lie significantly, and by at
    least a margin, beyond what non-negative copy numbers can produce (for example more
    allelic imbalance than complete LOH gives at this purity).
    """
    ct = clonal_test(prep, rho, psi, cfg)
    w = prep.n_bins
    return (float(np.sum(w[ct.significant | ct.infeasible]) / w.sum()),
            float(np.sum(w[ct.infeasible]) / w.sum()))


def _raw_ploidy(inp: _GridInput, rho: float, psi: float) -> float:
    """n_bins-weighted mean continuous total copy number at (rho, psi); the inverse of
    :func:`_psi_for_ploidy`."""
    w = inp.n_bins
    return float(((psi * rho + 2.0 * (1.0 - rho)) * np.sum(w * inp.r)
                  - (1.0 - rho) * np.sum(w * inp.normal_cn)) / (rho * w.sum()))


def _refine_with_restarts(prep: Prepared, inp: _GridInput, rho0: float, psi0: float, cfg: Config,
                          refined: bool = False) -> tuple[float, float, float, float, bool]:
    """Refine a grid candidate, then again from shifted purities at the same ploidy.

    ``refined``: (rho0, psi0) is already the result of a first refinement.

    Returns (rho, psi, rho_first, psi_first, restarted), the last two being the result of
    the first refinement. ASCAT's squared distance is lowered by any purity at which
    subclonal segments look more nearly integer, so with a large subclonal burden the
    grid minimum sits at a biased purity. There the true clonal segments (the ones that
    carry the purity) fail the clonality test, are left out of the least-squares refit,
    and the refit stays where it started. Restarting the same refit from purities around
    the result (cfg.purity_restarts, psi set to keep the mean copy number) finds the
    other fixed points. Which one is kept:

    1. Feasibility first. A subclone is a possible reading of a segment; negative copy
       numbers are not. End points that leave more than RESTART_MAX_INFEASIBLE of the
       genome more infeasible than the best end point are discarded, the first
       refinement included (a purity too low for the clonal LOH segments is never kept).
    2. Among the rest, the one with the least genome off the lattice, provided the first
       refinement was discarded or the gain over it is at least cfg.restart_min_gain.
    3. Among end points within RESTART_TIE of that fraction, the smallest ASCAT distance.

    One refinement moves purity by at most REFINE_MAX_DRHO, so the procedure is repeated
    from the end point it kept, up to RESTART_ROUNDS times, until nothing better is found.
    """
    rho_1, psi_1 = (float(rho0), float(psi0)) if refined else _refine_prepared(prep, rho0, psi0, cfg)
    rho_c, psi_c, restarted = rho_1, psi_1, False
    if not cfg.purity_restarts:
        return rho_c, psi_c, rho_1, psi_1, False
    for _ in range(RESTART_ROUNDS):
        f_c, inf_c = _off_lattice(prep, rho_c, psi_c, cfg)
        if f_c < cfg.restart_min_gain:
            break
        ploidy = _raw_ploidy(inp, rho_c, psi_c)
        ends = []
        for delta in cfg.purity_restarts:
            rho_s = rho_c + float(delta)
            if not (cfg.purity_range[0] <= rho_s <= cfg.purity_range[1]):
                continue
            psi_s = _psi_for_ploidy(inp, rho_s, ploidy)
            if not psi_s > PSI_MIN:
                continue
            rho_e, psi_e = _refine_prepared(prep, rho_s, psi_s, cfg)
            if abs(rho_e - rho_c) < REFINE_TOL_RHO and abs(psi_e - psi_c) < REFINE_TOL_PSI:
                continue  # back where it came from
            f_e, inf_e = _off_lattice(prep, rho_e, psi_e, cfg)
            ends.append((f_e, inf_e, rho_e, psi_e))
        if not ends:
            break
        inf_ok = min(min(e[1] for e in ends), inf_c) + RESTART_MAX_INFEASIBLE
        ends = [e for e in ends if e[1] <= inf_ok]
        if not ends:
            break
        f_min = min(e[0] for e in ends)
        if inf_c <= inf_ok and f_c - f_min < cfg.restart_min_gain:
            break
        near = [e for e in ends if e[0] <= f_min + RESTART_TIE]
        _, _, rho_c, psi_c = min(near, key=lambda e: float(_distance(inp, np.asarray(e[2]), np.asarray(e[3]), cfg)))
        restarted = True
    return rho_c, psi_c, rho_1, psi_1, restarted


def refine(segments: pd.DataFrame, pieces: pd.DataFrame, rho: float, psi: float, noise: dict,
           cfg: Config | None = None) -> tuple[float, float]:
    """Refine (rho, psi) on segments that are consistent with a clonal integer state.

    Segments significantly non-integer under the clonal test of
    :func:`wafel.subclonal.clonal_test` (q <= fdr) get weight 0; the rest are fitted to
    their best clonal state by least squares on standardised residuals (r - r_pred) / se_r
    and (b - b_pred) / se_b, with each SE combined in quadrature with half the
    equivalence margin. Moves are bounded to +/- REFINE_MAX_DRHO and +/- REFINE_MAX_DPSI
    around the start; the identification and fit are done REFINE_ROUNDS times.
    """
    cfg = Config() if cfg is None else cfg
    prep = prepare(segments, pieces, noise, cfg)
    return _refine_prepared(prep, rho, psi, cfg)


# --------------------------------------------------------------------------- #
# solution summaries
# --------------------------------------------------------------------------- #
def _call_metrics(calls: pd.DataFrame) -> dict:
    """Ploidy, subclonal / homozygous-deletion / LOH fractions and WGD of final calls.

    Homozygous deletions: autosomal genome whose fraction-weighted total is below half
    a copy. LOH: diploid-chromosome genome with a minor copy number below one half.
    """
    w = calls["n_bins"].to_numpy(float)
    tot = total_copies(calls)
    n_min = calls["n_min"].to_numpy(float)
    sub = (calls["call"] == "subclonal").to_numpy()
    auto = ~calls["chrom"].astype(str).isin(SEX_AND_MITO).to_numpy()
    dip = calls["normal_cn"].to_numpy(float) == 2
    ploidy = float(np.sum(w * tot) / w.sum())
    loh = float(np.sum(w * (dip & (n_min < 0.5) & (tot >= 0.5))) / w.sum())
    wa = w * auto
    homdel = float(np.sum(wa * (tot < 0.5)) / wa.sum()) if wa.sum() > 0 else 0.0
    return dict(ploidy=ploidy, frac_subclonal=float(np.sum(w * sub) / w.sum()),
                frac_homdel=homdel, frac_loh=loh, n_segments=len(calls),
                wgd=bool(ploidy > WGD_INTERCEPT - WGD_SLOPE * loh))


def _psi_for_ploidy(inp: _GridInput, rho: float, ploidy: float) -> float:
    """psi at which the n_bins-weighted mean continuous total copy number equals ploidy.

    The mean raw total is linear in psi: ((2(1-rho) + rho psi) sum(w r) - (1-rho)
    sum(w N)) / (rho sum(w)), so this is solved in closed form.
    """
    w = inp.n_bins
    scale = (ploidy * rho * w.sum() + (1.0 - rho) * np.sum(w * inp.normal_cn)) / np.sum(w * inp.r)
    return float((scale - 2.0 * (1.0 - rho)) / rho)


def _is_nonaberrant(segments: pd.DataFrame, kind: np.ndarray, cfg: Config) -> bool:
    """No copy-number signal: (almost) no imbalanced segment and a single depth level."""
    w = segments["n_bins"].to_numpy(float)
    r = segments["r"].to_numpy(float)
    se = segments["se_r"].to_numpy(float)
    ncn = segments["normal_cn"].to_numpy(float)
    dip = ncn == 2
    r_ref = float(np.median(np.repeat(r[dip], np.maximum(w[dip], 1).astype(int)))) if dip.any() else 1.0
    r_exp = r_ref * ncn / 2.0
    z = np.abs(r - r_exp) / se
    depth_ab = (z > norm.isf(cfg.alpha_balanced / 2.0)) & (np.abs(r / r_exp - 1.0) > cfg.margin_r)
    ab = (kind == KIND_PHASED) | depth_ab
    frac = float(np.sum(w * ab) / w.sum())
    biggest = float(np.max(np.where(ab, w, 0.0)) / w.sum())
    return frac <= MIN_ABERRANT_FRAC and biggest <= MIN_ABERRANT_REGION


def _nonaberrant_calls(prep: Prepared) -> pd.DataFrame:
    """All-normal calls: 1+1 on diploid chromosomes, 1+0 hemizygous; alleles NaN where
    they cannot be told apart (total-only, ROH, deserts at unknown purity)."""
    calls = prep.seg.copy()
    n = len(calls)
    kind = prep.kind
    ncn = prep.normal_cn
    for c in CALL_COLUMNS:
        calls[c] = np.nan
    allele = np.isin(kind, BAF_KINDS)
    hemi = kind == KIND_HEMI
    calls["n_tot1"] = ncn
    calls["n_maj1"] = np.where(allele, 1.0, np.where(hemi, ncn, np.nan))
    calls["n_min1"] = np.where(allele, 1.0, np.where(hemi, 0.0, np.nan))
    calls["frac1"], calls["frac2"] = 1.0, 0.0
    calls["call"] = ["clonal"] * n
    calls["n_maj"], calls["n_min"] = calls["n_maj1"], calls["n_min1"]
    flags = []
    for k, f in zip(kind, prep.base_flags):
        extra = ["total_only"] if (k == KIND_DESERT and "total_only" not in f) else []
        flags.append(";".join(f + extra + ["nonaberrant"]))
    calls["flags"] = flags
    return calls[SEGMENT_COLUMNS + CALL_COLUMNS]


# --------------------------------------------------------------------------- #
# driver
# --------------------------------------------------------------------------- #
def _evaluate(prep: Prepared, inp: _GridInput, rho: float, psi: float, cfg: Config, noise: dict,
              do_refine: bool, restarts: bool = True, refined: bool = False) -> dict:
    """Refine (rho, psi), call, and summarise one solution. ``restarts`` False: the first
    refinement only. ``refined``: (rho, psi) already is a first refinement."""
    restarted, rank_dist = False, None
    if do_refine and restarts:
        rho, psi, rho_first, psi_first, restarted = _refine_with_restarts(prep, inp, rho, psi, cfg, refined)
        if restarted:
            rank_dist = float(_distance(inp, np.asarray(rho_first), np.asarray(psi_first), cfg))
    elif do_refine:
        rho, psi = _refine_prepared(prep, rho, psi, cfg)
    calls, pcs, alts = call_prepared(prep, rho, psi, cfg, noise)
    rank = {}
    if not getattr(cfg, "rank_with_allowance", True) and (cfg.systematic_allowance or cfg.robust_pieces):
        # solutions are compared on calls made as in 0.2.0 (no allowances); the calls
        # reported for a solution keep them (Config.rank_with_allowance)
        plain = replace(cfg, systematic_allowance=False, robust_pieces=False)
        rcalls, _, _ = call_prepared(prep, rho, psi, plain, noise)
        rank = dict(rank_calls=rcalls, rank_frac_subclonal=_call_metrics(rcalls)["frac_subclonal"])
    dist = float(_distance(inp, np.asarray(rho), np.asarray(psi), cfg))
    # ASCAT's distance chooses between lattices; within a lattice it is biased by subclonal
    # segments, which is what a restart corrects. A restarted solution is therefore ranked
    # and accepted on the distance of its first refinement, and reported with its own.
    m = dict(purity=rho, psi=psi, distance=dist, goodness_of_fit=100.0 * (1.0 - dist / 0.25),
             restarted=restarted, rank_distance=dist if rank_dist is None else rank_dist)
    m.update(_call_metrics(calls))
    m.update(calls=calls, pieces=pcs, alternatives=alts, **rank)
    return m


def _rank_frac(s: dict) -> float:
    """Subclonal fraction on which solutions are compared (Config.rank_with_allowance)."""
    return float(s.get("rank_frac_subclonal", s["frac_subclonal"]))


def _rank_calls(s: dict) -> pd.DataFrame:
    """Calls on which the lattice rule judges a solution (Config.rank_with_allowance)."""
    return s.get("rank_calls", s["calls"])


def _rank_key(s: dict) -> tuple:
    """Accepted first, then distance to DISTANCE_TIE_DIGITS significant digits, then the
    lower ploidy."""
    d = _rank_distance(s)
    dq = float(f"{d:.{DISTANCE_TIE_DIGITS}g}") if np.isfinite(d) else d
    return (not s["accepted"], dq, s["ploidy"])


def _rank_distance(s: dict) -> float:
    """Distance on which a solution is ranked and accepted: that of its first refinement
    when a restart replaced it, else its own (see _evaluate)."""
    return float(s.get("rank_distance", s["distance"]))


def _origin_flags(s: dict, tag: str) -> str:
    """Flags that say where a solution came from: the search stage or counterpart tag,
    and ``purity_restart`` when a restarted refinement replaced the first one."""
    return ";".join(f for f in (tag, "purity_restart" if s.get("restarted") else "") if f)


def _solutions_table(sols: list[dict]) -> pd.DataFrame:
    rows = [{k: s[k] for k in SOLUTION_COLUMNS if k in s} for s in sols]
    out = pd.DataFrame(rows)
    out["rank"] = np.arange(1, len(out) + 1)
    return out[SOLUTION_COLUMNS]


def _result(sols: list[dict], d, rho_axis, psi_axis, extra_flags: list[str]) -> FitResult:
    best = sols[0]
    flags = list(dict.fromkeys([f for f in best["flags"].split(";") if f] + extra_flags))
    best["flags"] = ";".join(flags)
    return FitResult(rho=best["purity"], psi=best["psi"], ploidy=best["ploidy"],
                     solutions=_solutions_table(sols), calls=best["calls"], pieces=best["pieces"],
                     alternatives=best["alternatives"], distance=d, rho_axis=rho_axis,
                     psi_axis=psi_axis, flags=flags)


def fit_and_call(segments: pd.DataFrame, pieces: pd.DataFrame, noise: dict, cfg: Config | None = None,
                 purity: float | None = None, ploidy: float | None = None) -> FitResult:
    """Grid search, refinement and subclonal calling; returns the ranked solutions.

    ``purity`` and/or ``ploidy`` override the search (flag ``manual``): with both, psi
    is set so that the mean continuous total copy number equals ``ploidy``; with purity
    only, psi is the best local minimum of the distance at that purity; with ploidy
    only, purity minimises the distance along the curve psi(rho) of that ploidy.
    Manual solutions are not refined.
    """
    cfg = Config() if cfg is None else cfg
    if purity is not None and not (0.0 < purity <= 1.0):
        raise ValueError(f"purity must be in (0, 1], got {purity}")
    if ploidy is not None and not ploidy > 0:
        raise ValueError(f"ploidy must be positive, got {ploidy}")
    prep = prepare(segments, pieces, noise, cfg)
    inp = _grid_input(prep.seg, cfg)
    rho_axis, psi_axis = axes(cfg)
    d = distance_matrix(inp, rho_axis, psi_axis, cfg)

    nonab = _is_nonaberrant(prep.seg, prep.kind, cfg)
    if nonab and purity is None:
        calls = _nonaberrant_calls(prep)
        sol = dict(purity=np.nan, psi=2.0, ploidy=float(ploidy) if ploidy is not None else 2.0,
                   distance=np.nan, goodness_of_fit=np.nan, frac_subclonal=0.0, frac_homdel=0.0,
                   frac_loh=0.0, n_segments=len(calls), wgd=False, flags="nonaberrant",
                   calls=calls, pieces=prep.pieces.copy(),
                   alternatives=pd.DataFrame(columns=["segment_id", "rank", "n_maj1", "n_min1", "frac1",
                                                      "n_maj2", "n_min2", "frac2", "loglik", "delta_2loglik"]))
        extra = ["nonaberrant"] + (["manual"] if ploidy is not None else [])
        return _result([sol], d, rho_axis, psi_axis, extra)

    extra = ["nonaberrant"] if nonab else []
    if purity is not None or ploidy is not None:
        return _manual(prep, inp, d, rho_axis, psi_axis, cfg, noise, purity, ploidy, extra)

    cand = _candidates(inp, d, rho_axis, psi_axis, cfg)
    stage = cand["flags"].iloc[0]
    pred = dict(_accept_stages(cfg)).get(stage, lambda m: True)
    starts = [(float(r), float(p), stage) for r, p in zip(cand["purity"], cand["psi"])][:N_REFINE]
    # the doubled counterpart of the best grid candidate (WGD versus 50% subclones);
    # the divided counterparts of the leading solution are added in _lattice_rule
    r0, p0 = starts[0][0], starts[0][1]
    rr, pp = _multiple_of(r0, p0, 2)
    if rho_axis[0] <= rr <= rho_axis[-1] and psi_axis[0] <= pp <= psi_axis[-1]:
        starts.append((rr, pp, "doubled"))

    sols: list[dict] = []
    for rr, pp, tag in starts:
        s = _evaluate(prep, inp, rr, pp, cfg, noise, do_refine=True, restarts=False)
        s["flags"] = _origin_flags(s, tag)
        _add_solution(sols, s, inp, cfg, pred)
    # ASCAT ranking: accepted (same stage rules, on the refined metrics) by distance
    sols.sort(key=_rank_key)
    _restart_leaders(sols, prep, inp, cfg, noise, pred)
    sols.sort(key=_rank_key)
    _parsimony_tiebreak(sols, cfg.parsimony_tiebreak)
    demoted = _lattice_rule(sols, prep, inp, cfg, noise, pred, rho_axis, psi_axis)
    best = sols[0]
    flags = []
    acc = [s for s in sols if s["accepted"] and id(s) not in demoted]
    if len(acc) > 1 and _rank_distance(acc[1]) <= _rank_distance(acc[0]) * (1.0 + AMBIGUOUS_REL):
        flags.append("ambiguous")
    if _rank_frac(best) >= ALT_MIN_SUBCLONAL:
        for s in sols[1:]:
            if id(s) in demoted:  # judged not credible by the lattice rule
                continue
            if s["ploidy"] > best["ploidy"] and s["goodness_of_fit"] >= cfg.min_goodness_of_fit \
                    and _rank_frac(s) <= ALT_REDUCTION * _rank_frac(best):
                flags.append("alt_higher_ploidy_explains_subclonal")
                break
    for k, name in ((2, "alt_lower_ploidy_subclonal"), (3, "alt_lower_ploidy_subclonal_x3")):
        h = _divided_partner(best, sols, k)  # the same ambiguity seen from the other side
        if h is not None and id(h) not in demoted \
                and cfg.ploidy_range[0] <= h["ploidy"] <= cfg.ploidy_range[1] \
                and _rank_frac(best) + ALT_MIN_SUBCLONAL <= _rank_frac(h) <= ALT_MAX_HALVED_SUBCLONAL:
            flags.append(name)
    if best["frac_subclonal"] > MOSTLY_SUBCLONAL_FRAC:
        flags.append("mostly_subclonal")
    return _result(sols, d, rho_axis, psi_axis, flags)


def _add_solution(sols: list[dict], s: dict, inp: _GridInput, cfg: Config, pred) -> dict | None:
    """Append ``s`` unless an equivalent solution is already listed; set ``accepted``."""
    for o in sols:
        if abs(s["purity"] - o["purity"]) < DEDUP_RHO and abs(s["psi"] - o["psi"]) < DEDUP_PSI:
            return o
    rm = _rounded_metrics(inp, s["purity"], s["psi"], cfg)
    s["accepted"] = bool(pred({**s, "frac_zero": rm["frac_zero"],
                               "goodness_of_fit": 100.0 * (1.0 - _rank_distance(s) / 0.25)}))
    if not s["accepted"]:
        s["flags"] = ";".join([f for f in (s["flags"], "not_accepted") if f])
    sols.append(s)
    return s


def _restart_leaders(sols: list[dict], prep: Prepared, inp: _GridInput, cfg: Config, noise: dict,
                     pred) -> None:
    """Restart the purity refinement (:func:`_refine_with_restarts`) of the solutions that
    can end up leading: the best one and the accepted ones within AMBIGUOUS_REL of its
    distance, which the parsimony tie-break may move forward. In place.

    A restarted solution replaces the one it started from, and any listed solution it
    lands on; it keeps the rank distance of its first refinement.
    """
    if not cfg.purity_restarts or not sols:
        return
    acc = [s for s in sols if s["accepted"]] or sols[:1]
    near = [s for s in acc if _rank_distance(s) <= _rank_distance(acc[0]) * (1.0 + AMBIGUOUS_REL)]
    for s in near:
        if not any(o is s for o in sols):  # replaced by an earlier restart that landed on it
            continue
        rho, psi, _, _, restarted = _refine_with_restarts(prep, inp, s["purity"], s["psi"], cfg, refined=True)
        if not restarted:
            continue
        t = _evaluate(prep, inp, rho, psi, cfg, noise, do_refine=False)
        t["restarted"], t["rank_distance"] = True, _rank_distance(s)
        origin = [f for f in s["flags"].split(";") if f and f not in ("not_accepted", "purity_restart")]
        t["flags"] = _origin_flags(t, ";".join(origin))
        sols[:] = [o for o in sols if o is not s and not (abs(t["purity"] - o["purity"]) < DEDUP_RHO
                                                          and abs(t["psi"] - o["psi"]) < DEDUP_PSI)]
        _add_solution(sols, t, inp, cfg, pred)


def _parsimony_tiebreak(sols: list[dict], mode: str = "down") -> None:
    """Among accepted solutions whose distances are within AMBIGUOUS_REL of the best,
    move the one that calls the least genome subclonal to the front (in place).

    When segments are not clean (under-segmentation, residual noise) the distance has a
    floor that different lattices reach almost equally; the distance then does not
    discriminate, while the number of segments that need a subclonal explanation does.

    ``mode`` (Config.parsimony_tiebreak): "any" considers every such solution (wafel
    0.2.0); "down" only those whose ploidy is at most PARSIMONY_MAX_PLOIDY_RATIO times
    that of the leader (the first accepted solution), since a doubled lattice never
    leaves more genome off the lattice than the single one; "off" does nothing.
    """
    if mode not in PARSIMONY_MODES:
        raise ValueError(f"parsimony_tiebreak must be one of {PARSIMONY_MODES}, not {mode!r}")
    if mode == "off":
        return
    acc = [s for s in sols if s["accepted"]]
    if len(acc) < 2:
        return
    near = [s for s in acc if _rank_distance(s) <= _rank_distance(acc[0]) * (1.0 + AMBIGUOUS_REL)]
    if mode == "down":
        near = [s for s in near if s is acc[0] or s["ploidy"] <= PARSIMONY_MAX_PLOIDY_RATIO * acc[0]["ploidy"]]
    pick = min(near, key=lambda s: (_rank_frac(s), _rank_distance(s)))
    if pick is not acc[0] and _rank_frac(acc[0]) - _rank_frac(pick) > PARSIMONY_MIN_DIFF:
        sols.remove(pick)
        sols.insert(0, pick)
        pick["flags"] = ";".join([f for f in (pick["flags"], "fewer_subclonal") if f])


def _multiple_of(rho: float, psi: float, k: int) -> tuple[float, float]:
    """(purity, psi) at which every copy number is k times that of (rho, psi)."""
    return rho / (k - (k - 1) * rho), k * psi


def _divided_of(rho: float, psi: float, k: int) -> tuple[float, float]:
    """(purity, psi) at which every copy number is 1/k of that of (rho, psi)."""
    return k * rho / (1.0 + (k - 1) * rho), psi / k


def _nonmultiple_fraction(calls: pd.DataFrame, k: int) -> float:
    """n_bins-weighted fraction of the genome whose CLONAL call has an allele copy number
    not divisible by k (the total for segments without allele-specific calls).
    Subclonal calls do not count. For k = 2 this is ASCAT's odd fraction."""
    w = calls["n_bins"].to_numpy(float)
    clonal = (calls["call"] == "clonal").to_numpy()
    maj = calls["n_maj1"].to_numpy(float)
    mnr = calls["n_min1"].to_numpy(float)
    tot = calls["n_tot1"].to_numpy(float)
    allele = np.isfinite(maj) & np.isfinite(mnr)
    nonmult = np.where(allele, (np.mod(maj, k) != 0) | (np.mod(mnr, k) != 0), np.mod(tot, k) != 0)
    return float(np.sum(w * (clonal & nonmult)) / w.sum())


def _clonal_homdel(calls: pd.DataFrame) -> float:
    """Fraction of the autosomal genome called clonally at zero total copies."""
    w = calls["n_bins"].to_numpy(float) * ~calls["chrom"].astype(str).isin(SEX_AND_MITO).to_numpy()
    clonal = (calls["call"] == "clonal").to_numpy()
    zero = calls["n_tot1"].to_numpy(float) == 0
    return float(np.sum(w * (clonal & zero)) / w.sum()) if w.sum() > 0 else 0.0


def _divided_partner(s: dict, sols: list[dict], k: int) -> dict | None:
    """The listed solution closest to S's ploidy / k counterpart, if any."""
    rho_h, psi_h = _divided_of(s["purity"], s["psi"], k)
    near = [o for o in sols if o is not s and abs(o["purity"] - rho_h) <= HALF_MATCH_RHO
            and abs(o["psi"] - psi_h) <= HALF_MATCH_PSI]
    return min(near, key=lambda o: abs(o["purity"] - rho_h) + abs(o["psi"] - psi_h)) if near else None


def _lattice_rule(sols: list[dict], prep: Prepared, inp: _GridInput, cfg: Config, noise: dict, pred,
                  rho_axis: np.ndarray, psi_axis: np.ndarray) -> set[int]:
    """ASCAT's MINPERCODDEVEN generalised to divisors k = 2, 3 (in place on ``sols``).

    The leading solution S always has its ploidy / k counterparts H_k (purity
    k rho / (1 + (k - 1) rho), psi / k) evaluated and listed when they fall inside the
    purity and psi ranges, so the lower-ploidy reading is at least visible. S is
    credible over H_k only if at least cfg.min_odd_frac of the genome sits at clonal
    states with an allele copy number not divisible by k; otherwise every clonal state of
    S is a multiple of k and H_k, which reads the rest as subclones at 1/k steps, is
    preferred, provided H_k passes the acceptance rules of the search stage with
    goodness of fit waived (its fractional segments are what lower it). Repeated on the
    new leader (at most MAX_HALVINGS times). Flags: the preferred solution gets
    ``preferred_over_x{k}``, the demoted one ``demoted;odd_frac=...`` (its fraction of
    clonal genome not divisible by k). Returns the ids of demoted solutions.
    """
    demoted: set[int] = set()
    for _ in range(MAX_HALVINGS):
        best = sols[0]
        partners = {}
        for k in LATTICE_DIVISORS:
            h = _divided_partner(best, sols, k)
            if h is None:
                rr, pp = _divided_of(best["purity"], best["psi"], k)
                if rho_axis[0] <= rr <= rho_axis[-1] and psi_axis[0] <= pp <= psi_axis[-1]:
                    h = _evaluate(prep, inp, rr, pp, cfg, noise, do_refine=True)
                    h["flags"] = _origin_flags(h, f"div{k}")
                    h = _add_solution(sols, h, inp, cfg, pred)
            if h is not None and h is not best:
                partners[k] = h
        promoted = False
        for k, h in partners.items():
            frac = _nonmultiple_fraction(_rank_calls(best), k)
            if frac >= cfg.min_odd_frac:
                continue
            rm = _rounded_metrics(inp, h["purity"], h["psi"], cfg)
            m = {**h, "frac_zero": rm["frac_zero"], "goodness_of_fit": 100.0,
                 "frac_homdel": _clonal_homdel(_rank_calls(h))}
            if not pred(m):
                continue
            best["flags"] = ";".join([f for f in (best["flags"], "demoted", f"odd_frac={frac:.3f}") if f])
            h["flags"] = ";".join([f for f in h["flags"].split(";") if f and f != "not_accepted"]
                                  + [f"preferred_over_x{k}"])
            h["accepted"] = True
            demoted.add(id(best))
            sols.remove(h)
            sols.insert(0, h)
            promoted = True
            break
        if not promoted:
            break
    return demoted


def _manual(prep: Prepared, inp: _GridInput, d: np.ndarray, rho_axis, psi_axis, cfg: Config, noise: dict,
            purity: float | None, ploidy: float | None, extra: list[str]) -> FitResult:
    h = NEIGHBOURHOOD // 2
    if purity is not None and ploidy is not None:
        rho = float(purity)
        psi = _psi_for_ploidy(inp, rho, float(ploidy))
    elif purity is not None:
        rho = float(purity)
        col = _distance(inp, np.asarray(rho), psi_axis[:, None], cfg)
        nb = minimum_filter(col, size=NEIGHBOURHOOD, mode="constant", cval=np.inf)
        idx = np.flatnonzero((col <= nb))
        idx = idx[(idx >= h) & (idx < len(col) - h)]
        plo, phi = cfg.ploidy_range
        good = [i for i in idx if plo <= _rounded_metrics(inp, rho, psi_axis[i], cfg)["ploidy"] <= phi]
        pool = good or list(idx) or [int(np.argmin(col))]
        psi = float(psi_axis[min(pool, key=lambda i: col[i])])
    else:
        psis = np.array([_psi_for_ploidy(inp, r, float(ploidy)) for r in rho_axis])
        ok = psis > PSI_MIN
        dist = np.array([_distance(inp, np.asarray(r), np.asarray(p), cfg) if o else np.inf
                         for r, p, o in zip(rho_axis, psis, ok)])
        j = int(np.argmin(dist))
        rho, psi = float(rho_axis[j]), float(psis[j])
    if psi <= PSI_MIN:
        raise ValueError(f"no positive psi gives ploidy {ploidy} at purity {purity}")
    s = _evaluate(prep, inp, rho, psi, cfg, noise, do_refine=False)
    s["flags"] = "manual"
    return _result([s], d, rho_axis, psi_axis, ["manual"] + extra)
