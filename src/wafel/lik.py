"""Likelihood kernel shared by segmentation, purity/ploidy fitting and subclonal calling.

Everything statistical in wafel goes through the functions in this module, so that
segmentation, fitting and calling all score data under one and the same model.

Notation (see docs/DESIGN.md, section 3)
----------------------------------------
rho      tumour purity (fraction of cells that are tumour)
psi      scale parameter: average tumour ploidy implied by the depth normalisation
r        depth ratio of a region (genome-wide median ~ 1)
b        major-haplotype fraction of a region, in [0.5, 1]
piece    the part of one phaselet (phase set) that lies inside one segment. Within a
         piece the H1/H2 labels are consistent; between pieces they are arbitrary.
a, n     haplotagged molecule counts of a piece: a = H1 molecules, n = H1 + H2
eps      haplotagging error rate (probability a molecule gets the wrong label)
rho_bb   beta-binomial intra-piece correlation: a fixed prior floor on how well one
         piece can pin its fraction (Config.rho_bb), not estimated from the data
phi      dispersion factor of the haplotype fraction between ~100 kb windows,
         estimated; applied by dividing counts (effective_counts)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from numba import njit
from scipy.special import betaln, expit
from scipy.stats import chi2

#: grid over the major-haplotype fraction used for fast segment costs (step 0.0025)
B_GRID = np.linspace(0.5, 1.0, 201)
_LOG_HALF = np.log(0.5)
_TINY = 1e-12


# --------------------------------------------------------------------------- #
# copy-number equations (ASCAT equations with gamma = 1, in linear depth space)
# --------------------------------------------------------------------------- #
def total_ratio(n_tot, rho, psi, normal_cn=2.0):
    """Expected depth ratio of a region with total tumour copy number ``n_tot``."""
    n_tot = np.asarray(n_tot, float)
    return (normal_cn * (1.0 - rho) + rho * n_tot) / (2.0 * (1.0 - rho) + rho * psi)


def major_fraction(n_maj, n_min, rho):
    """Expected major-haplotype fraction b for tumour copy numbers (n_maj, n_min).

    The normal contributes one copy of each haplotype. ``n_maj``/``n_min`` may be
    non-integer (averages over subclones). Returns the fraction of the haplotype
    passed first, so swapping the arguments gives 1 - b.
    """
    n_maj = np.asarray(n_maj, float)
    n_min = np.asarray(n_min, float)
    return (1.0 - rho + rho * n_maj) / (2.0 * (1.0 - rho) + rho * (n_maj + n_min))


def raw_copy_numbers(r, b, rho, psi):
    """Invert the equations: continuous (n_maj, n_min) from observed (r, b)."""
    r = np.asarray(r, float)
    b = np.asarray(b, float)
    scale = (2.0 * (1.0 - rho) + rho * psi) * r
    n_maj = (scale * b - (1.0 - rho)) / rho
    n_min = (scale * (1.0 - b) - (1.0 - rho)) / rho
    return n_maj, n_min


def raw_total_copy_number(r, rho, psi, normal_cn=2.0):
    """Continuous total tumour copy number from the depth ratio alone."""
    r = np.asarray(r, float)
    return ((2.0 * (1.0 - rho) + rho * psi) * r - normal_cn * (1.0 - rho)) / rho


# --------------------------------------------------------------------------- #
# haplotype (BAF) likelihood with phaselet orientation marginalised out
# --------------------------------------------------------------------------- #
def p_obs(b, eps):
    """Observed H-major molecule fraction given true fraction b and tag error eps."""
    return eps + (1.0 - 2.0 * eps) * np.asarray(b, float)


def bb_logkernel(a, n, p, rho_bb):
    """Log beta-binomial kernel for real-valued counts (binomial coefficient dropped).

    The coefficient does not depend on p and is identical for both orientations of
    a piece, so it cancels in every comparison wafel makes. ``rho_bb = 0`` gives
    the binomial kernel a*log(p) + (n-a)*log(1-p).
    """
    a = np.asarray(a, float)
    n = np.asarray(n, float)
    p = np.clip(np.asarray(p, float), _TINY, 1.0 - _TINY)
    if rho_bb <= 0:
        return a * np.log(p) + (n - a) * np.log1p(-p)
    s = 1.0 / rho_bb - 1.0
    alpha = p * s
    beta = (1.0 - p) * s
    return betaln(a + alpha, n - a + beta) - betaln(alpha, beta)


def piece_mix_loglik(a, n, b, rho_bb, eps):
    """log[ 1/2 K(a | n, p(b)) + 1/2 K(a | n, 1 - p(b)) ] for each piece.

    The two terms are the two possible orientations of the piece (H1 is the major
    haplotype, or H2 is). Broadcasts ``a``/``n`` against ``b``.
    """
    p = p_obs(b, eps)
    l1 = bb_logkernel(a, n, p, rho_bb)
    l2 = bb_logkernel(a, n, 1.0 - p, rho_bb)
    return np.logaddexp(l1, l2) + _LOG_HALF


def pieces_grid(a, n, rho_bb, eps, grid=B_GRID):
    """Matrix [n_pieces, len(grid)] of piece log-likelihoods on the b grid.

    Summing rows over the pieces of a candidate segment and taking the maximum over
    columns gives the profiled BAF log-likelihood of that segment in O(len(grid)).
    """
    a = np.atleast_1d(np.asarray(a, float))[:, None]
    n = np.atleast_1d(np.asarray(n, float))[:, None]
    return piece_mix_loglik(a, n, np.asarray(grid, float)[None, :], rho_bb, eps)


def segment_baf_loglik(a, n, b, rho_bb, eps):
    """Sum of piece log-likelihoods of one segment at b (scalar or array of b)."""
    a = np.atleast_1d(np.asarray(a, float))
    n = np.atleast_1d(np.asarray(n, float))
    b_arr = np.atleast_1d(np.asarray(b, float))
    out = piece_mix_loglik(a[:, None], n[:, None], b_arr[None, :], rho_bb, eps).sum(axis=0)
    return out if np.ndim(b) else float(out[0])


def effective_counts(a, n, phi):
    """Scale haplotagged molecule counts by the dispersion factor phi >= 1.

    ``phi`` is the variance of the haplotype fraction relative to binomial sampling,
    estimated between adjacent ~100 kb windows of one phase set
    (normalise.estimate_noise). Dividing both counts by phi is the quasi-binomial
    correction: the fraction is unchanged and its variance is multiplied by phi at
    every scale, which is the scale the estimator measures. Every module converts
    piece counts with this function before calling the kernel.
    """
    phi = max(float(phi), 1.0)
    return np.asarray(a, float) / phi, np.asarray(n, float) / phi


def balanced_pvalue(a, n, rho_bb=0.0):
    """Calibrated test of b = 0.5 for pieces whose orientations are unknown.

    The likelihood-ratio statistic of the orientation mixture is far more
    conservative than chi2(1) (its null has a large point mass at 0 and each
    oriented piece pays log 2). This is the score test instead. Whatever the
    orientations, under b = 0.5 each (a_k - n_k/2)^2 is v_k * chi2(1) with
    v_k = n_k/4 * (1 + (n_k - 1) * rho_bb). Their unweighted sum is the locally
    most powerful statistic against a common |b - 0.5|; its null distribution is
    approximated by a scaled chi-square with matched mean and variance
    (Satterthwaite), which is exact for one piece and for equal-sized pieces.
    Pass effective counts (see ``effective_counts``).
    """
    a = np.atleast_1d(np.asarray(a, float))
    n = np.atleast_1d(np.asarray(n, float))
    keep = n > 0
    a, n = a[keep], n[keep]
    if n.size == 0:
        return 1.0
    v = n / 4.0 * (1.0 + np.maximum(n - 1.0, 0.0) * max(rho_bb, 0.0))
    stat = float(np.sum((a - n / 2.0) ** 2))
    scale = float(np.sum(v**2) / np.sum(v))
    dof = float(np.sum(v) ** 2 / np.sum(v**2))
    return float(chi2.sf(stat / scale, dof))


def baf_mle(a, n, rho_bb, eps, grid=B_GRID):
    """Maximum-likelihood major-haplotype fraction of a segment.

    Returns a dict with
      b             MLE in [0.5, 1]
      ll            log-likelihood at the MLE
      ll_half       log-likelihood at b = 0.5 (balanced)
      lrt_balanced  2 * (ll - ll_half). Do NOT use it as a test: its null is far
                    from chi2(1). Kept as a descriptive measure of evidence.
      p_balanced    calibrated p-value of b = 0.5 (``balanced_pvalue``)
      se            standard error from the curvature of the log-likelihood (NaN if
                    the curvature is not negative, e.g. flat likelihood)
    """
    a = np.atleast_1d(np.asarray(a, float))
    n = np.atleast_1d(np.asarray(n, float))
    if a.size == 0 or n.sum() <= 0:
        return dict(b=np.nan, ll=0.0, ll_half=0.0, lrt_balanced=0.0, se=np.nan, p_balanced=1.0)

    return _mle(lambda b: segment_baf_loglik(a, n, b, rho_bb, eps), grid,
                balanced_pvalue(a, n, rho_bb))


def _mle(loglik, grid, p_balanced):
    """Maximise ``loglik`` (scalar or array of b) over [0.5, 1]; see :func:`baf_mle`."""
    def nll(b):
        return -loglik(b)

    ll_grid = loglik(np.asarray(grid, float))
    g = int(np.argmax(ll_grid))
    lo = grid[max(g - 1, 0)]
    hi = grid[min(g + 1, len(grid) - 1)]
    res = minimize_scalar(nll, bounds=(lo, hi), method="bounded", options=dict(xatol=1e-6))
    b_hat, ll = float(res.x), -float(res.fun)
    if ll_grid[g] > ll:  # bounded search can stop just short of an edge optimum
        b_hat, ll = float(grid[g]), float(ll_grid[g])
    ll_half = float(ll_grid[0])
    if ll_half >= ll:
        b_hat, ll = 0.5, ll_half

    h = 1e-3
    b0 = min(max(b_hat, 0.5 + h), 1.0 - h) if b_hat > 0.5 else 0.5
    if b_hat > 0.5:
        curv = (nll(b0 + h) - 2.0 * nll(b0) + nll(b0 - h)) / h**2
    else:  # symmetric about 0.5: l(0.5 - h) = l(0.5 + h)
        curv = 2.0 * (nll(0.5 + h) - nll(0.5)) / h**2
    se = float(1.0 / np.sqrt(curv)) if curv > 0 else np.nan
    return dict(b=b_hat, ll=ll, ll_half=ll_half, lrt_balanced=2.0 * (ll - ll_half), se=se,
                p_balanced=p_balanced)


def orientation_posterior(a, n, b, rho_bb, eps):
    """Posterior probability that H1 is the major haplotype of each piece."""
    p = p_obs(b, eps)
    return expit(bb_logkernel(a, n, p, rho_bb) - bb_logkernel(a, n, 1.0 - p, rho_bb))


# --------------------------------------------------------------------------- #
# haplotype likelihood with phase switches inside a phase set (Config.switch_rate > 0)
# --------------------------------------------------------------------------- #
#: width of the windows between which the orientation of a phase set may change
SWITCH_WINDOW_BP = 50_000


@njit(cache=True)
def _logaddexp(x, y):
    m = max(x, y)
    return m + np.log1p(np.exp(-abs(x - y)))


@njit(cache=True)
def _forward(a, n, first, lstay, lmove, lp, lq):
    """Log-likelihood [chain, grid] of windows in chain order; ``first`` marks chain starts."""
    G = lp.size
    out = np.zeros((int(first.sum()), G))
    f = np.zeros(G)
    r = np.zeros(G)
    c = -1
    for i in range(a.size):
        x, y = a[i], n[i] - a[i]
        if first[i]:
            c += 1
        for g in range(G):
            e1 = x * lp[g] + y * lq[g]
            e2 = x * lq[g] + y * lp[g]
            if first[i]:
                f[g], r[g] = _LOG_HALF + e1, _LOG_HALF + e2
            else:
                u, v = f[g], r[g]
                f[g] = _logaddexp(u + lstay[i], v + lmove[i]) + e1
                r[g] = _logaddexp(v + lstay[i], u + lmove[i]) + e2
            out[c, g] = _logaddexp(f[g], r[g])
    return out


@njit(cache=True)
def _smooth(first, lstay, lmove, e1, e2):
    """Posterior log-odds of 'H1 is major' per window (forward-backward)."""
    m = e1.size
    f = np.zeros(m)
    r = np.zeros(m)
    out = np.zeros(m)
    for i in range(m):
        if first[i]:
            f[i], r[i] = e1[i], e2[i]
        else:
            f[i] = _logaddexp(f[i - 1] + lstay[i], r[i - 1] + lmove[i]) + e1[i]
            r[i] = _logaddexp(r[i - 1] + lstay[i], f[i - 1] + lmove[i]) + e2[i]
    bf = br = 0.0
    for i in range(m - 1, -1, -1):
        out[i] = f[i] + bf - r[i] - br
        if first[i]:
            bf = br = 0.0
        else:
            x, y = bf + e1[i], br + e2[i]
            bf = _logaddexp(x + lstay[i], y + lmove[i])
            br = _logaddexp(y + lstay[i], x + lmove[i])
    return out


def _chains(a, n, chain, pos, rho_bb, rate):
    """Windows in chain order: (order, a, n, first, log stay, log switch, chain keys).

    A piece's fraction is not trusted beyond ``rho_bb`` however many molecules it has.
    That prior holds for the whole chain, so its counts are divided by the design effect
    1 + (N - 1) * rho_bb of the chain's total N, and the windows are binomial.
    """
    chain, pos = np.asarray(chain, np.int64), np.asarray(pos, float)
    o = np.lexsort((pos, chain))
    a, n, chain, pos = np.asarray(a, float)[o], np.asarray(n, float)[o], chain[o], pos[o]
    first = np.r_[True, chain[1:] != chain[:-1]][: o.size]
    at = np.flatnonzero(first)
    if o.size:
        deff = 1.0 + np.maximum(np.add.reduceat(n, at) - 1.0, 0.0) * max(rho_bb, 0.0)
        deff = np.repeat(deff, np.diff(np.r_[at, o.size]))
        a, n = a / deff, n / deff
    d = np.where(first, 0.0, np.diff(pos, prepend=pos[:1])) / 1e6
    move = 0.5 * -np.expm1(-2.0 * rate * d)    # odd number of switches over the distance
    with np.errstate(divide="ignore"):
        return o, a, n, first, np.log1p(-move), np.log(np.maximum(move, 1e-300)), chain[at]


def chains_grid(a, n, chain, pos, rho_bb, eps, rate, grid=B_GRID):
    """(chain keys, [n_chains, len(grid)] log-likelihoods) with switches at ``rate`` per Mb.

    Rows are windows (``windows``) at ``pos`` (bp); rows with one ``chain`` key belong to
    one phase set in one segment. Both starting orientations are equally likely and all
    paths of switches are summed.
    """
    _, a, n, first, stay, move, keys = _chains(a, n, chain, pos, rho_bb, rate)
    p = np.clip(p_obs(np.asarray(grid, float), eps), _TINY, 1.0 - _TINY)
    return keys, _forward(a, n, first, stay, move, np.log(p), np.log1p(-p))


def chain_baf_mle(a, n, chain, pos, rho_bb, eps, rate, grid=B_GRID):
    """:func:`baf_mle` with phase switches. ``p_balanced`` is the same score test on the
    phase-set totals: under b = 0.5 a switch changes nothing, so it stays calibrated."""
    n = np.atleast_1d(np.asarray(n, float))
    if n.size == 0 or n.sum() <= 0:
        return baf_mle(a, n, rho_bb, eps, grid)
    tot = pd.DataFrame({"c": chain, "a": a, "n": n}).groupby("c")[["a", "n"]].sum()

    def loglik(b):
        out = chains_grid(a, n, chain, pos, rho_bb, eps, rate, np.atleast_1d(b))[1].sum(axis=0)
        return out if np.ndim(b) else float(out[0])

    return _mle(loglik, grid, balanced_pvalue(tot["a"], tot["n"], rho_bb))


def chain_orientation_posterior(a, n, b, chain, pos, rho_bb, eps, rate):
    """Posterior probability that H1 is the major haplotype in each window (input order)."""
    o, a, n, first, stay, move, _ = _chains(a, n, chain, pos, rho_bb, rate)
    p = np.clip(p_obs(np.broadcast_to(np.asarray(b, float), o.shape)[o], eps), _TINY, 1.0 - _TINY)
    lp, lq = np.log(p), np.log1p(-p)
    out = np.empty(o.size)
    out[o] = expit(_smooth(first, stay, move, a * lp + (n - a) * lq, a * lq + (n - a) * lp))
    return out


# --------------------------------------------------------------------------- #
# depth likelihood
# --------------------------------------------------------------------------- #
def depth_loglik(r_obs, se_r, r_exp):
    """Gaussian log-likelihood of an observed depth ratio."""
    r_obs = np.asarray(r_obs, float)
    se_r = np.asarray(se_r, float)
    z = (r_obs - np.asarray(r_exp, float)) / se_r
    return -0.5 * z**2 - np.log(se_r) - 0.5 * np.log(2.0 * np.pi)


def depth_se(r, n_reads, kappa, n_normal=None):
    """Sampling standard error of a depth ratio estimated from ``n_reads`` molecules.

    Depth is a sum over molecules, so Var(r_hat) = kappa * r^2 / n_reads, where
    kappa >= 1 absorbs read-length heterogeneity (E[L^2] / E[L]^2) and residual
    fixed-pattern bias; it is estimated from the data (normalise.estimate_noise).
    In tumour/normal ratio mode the normal's sampling noise adds
    kappa * r^2 / n_normal, with ``n_normal`` the normal's molecules in the same
    bins. That term does not shrink when the tumour is amplified, which is why it
    is carried separately and not folded into kappa.
    """
    r = np.maximum(np.asarray(r, float), 0.02)  # keep a floor for homozygous deletions
    inv_n = 1.0 / np.maximum(np.asarray(n_reads, float), 1.0)
    if n_normal is not None:
        n_normal = np.asarray(n_normal, float)
        inv_n = inv_n + np.where(np.isfinite(n_normal) & (n_normal > 0),
                                 1.0 / np.maximum(n_normal, 1.0), 0.0)
    return np.sqrt(kappa * inv_n) * r
