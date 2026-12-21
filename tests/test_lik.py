import numpy as np
import pytest
from scipy.stats import chi2

from wafel import lik


def _pieces(rng, b, n_pieces, n_per_piece, eps=0.0):
    """Draw phaselet pieces of a segment with major fraction b and random orientation."""
    n = rng.poisson(n_per_piece, n_pieces).astype(float)
    flip = rng.random(n_pieces) < 0.5
    p = lik.p_obs(np.where(flip, 1 - b, b), eps)
    a = rng.binomial(n.astype(int), p).astype(float)
    return a, n


def test_equations_roundtrip():
    rho, psi = 0.63, 3.1
    for n_maj, n_min in [(1, 1), (2, 0), (3, 1), (2.4, 1.0), (0, 0)]:
        r = lik.total_ratio(n_maj + n_min, rho, psi)
        b = lik.major_fraction(n_maj, n_min, rho)
        a_hat, b_hat = lik.raw_copy_numbers(r, b, rho, psi)
        assert a_hat == pytest.approx(n_maj, abs=1e-9)
        assert b_hat == pytest.approx(n_min, abs=1e-9)
        assert lik.raw_total_copy_number(r, rho, psi) == pytest.approx(n_maj + n_min, abs=1e-9)


def test_male_x_ratio():
    # one germline copy: pure normal has ratio 1/2 relative to a diploid region
    assert lik.total_ratio(1, 0.0, 2.0, normal_cn=1) == pytest.approx(0.5)


def test_grid_matches_direct():
    rng = np.random.default_rng(0)
    a, n = _pieces(rng, 0.6, 12, 400)
    g = lik.pieces_grid(a, n, 1e-4, 0.005).sum(axis=0)
    direct = lik.segment_baf_loglik(a, n, lik.B_GRID, 1e-4, 0.005)
    assert np.allclose(g, direct)


def test_mle_recovers_imbalance():
    rng = np.random.default_rng(1)
    est = [lik.baf_mle(*_pieces(rng, 0.56, 20, 800), 1e-4, 0.0)["b"] for _ in range(50)]
    assert np.mean(est) == pytest.approx(0.56, abs=0.003)


def test_mle_less_biased_than_folding_near_half():
    """Marginalising orientation beats folding each piece onto its own major side."""
    rng = np.random.default_rng(2)
    b_true = 0.51
    mle, folded = [], []
    for _ in range(200):
        a, n = _pieces(rng, b_true, 40, 300)
        mle.append(lik.baf_mle(a, n, 0.0, 0.0)["b"])
        frac = a / n
        folded.append(np.average(np.maximum(frac, 1 - frac), weights=n))
    assert abs(np.mean(mle) - b_true) < abs(np.mean(folded) - b_true)
    assert abs(np.mean(mle) - b_true) < 0.004


def test_balanced_pvalue_is_calibrated_under_null():
    rng = np.random.default_rng(3)
    for n_pieces, n_per in [(1, 800), (30, 500), (300, 150)]:
        p = np.array([lik.balanced_pvalue(*_pieces(rng, 0.5, n_pieces, n_per)) for _ in range(2000)])
        for alpha in (0.05, 0.01):
            rate = np.mean(p < alpha)
            # within 4 binomial SE of the nominal level, in both directions
            assert abs(rate - alpha) < 4 * np.sqrt(alpha * (1 - alpha) / p.size), (n_pieces, alpha, rate)


def test_balanced_pvalue_has_power_where_lrt_cutoff_does_not():
    rng = np.random.default_rng(4)
    hits_score, hits_lrt = 0, 0
    for _ in range(200):
        a, n = _pieces(rng, 0.52, 40, 400)
        res = lik.baf_mle(a, n, 0.0, 0.0)
        hits_score += res["p_balanced"] < 0.01
        hits_lrt += res["lrt_balanced"] > chi2.ppf(0.99, 1)
    assert hits_score > hits_lrt and hits_score >= 100


def test_effective_counts_inflate_variance_at_every_scale():
    a, n = lik.effective_counts(np.array([600.0]), np.array([1000.0]), 2.0)
    assert a[0] / n[0] == pytest.approx(0.6) and n[0] == pytest.approx(500.0)
    se1 = lik.baf_mle(np.array([600.0]), np.array([1000.0]), 0.0, 0.0)["se"]
    se2 = lik.baf_mle(a, n, 0.0, 0.0)["se"]
    assert se2 / se1 == pytest.approx(np.sqrt(2.0), rel=0.02)


def test_orientation_posterior():
    post = lik.orientation_posterior(np.array([700.0, 300.0, 500.0]), 1000.0, 0.7, 1e-4, 0.005)
    assert post[0] > 0.999 and post[1] < 0.001 and post[2] == pytest.approx(0.5, abs=1e-6)


def test_loh_with_tag_error_is_finite():
    # pure tumour LOH: almost all molecules on one haplotype
    res = lik.baf_mle(np.array([995.0, 4.0]), np.array([1000.0, 800.0]), 1e-4, 0.005)
    assert np.isfinite(res["ll"]) and res["b"] > 0.98


def test_depth_se_scales_with_reads():
    assert lik.depth_se(1.0, 400, 1.0) == pytest.approx(0.05)
    assert lik.depth_se(1.0, 400, 1.44) == pytest.approx(0.06)
    # a matched normal adds its own sampling term, which does not shrink with tumour depth
    assert lik.depth_se(1.0, 400, 1.0, n_normal=400) == pytest.approx(0.05 * np.sqrt(2))
    assert lik.depth_se(4.0, 1600, 1.0, n_normal=400) == pytest.approx(4 * np.sqrt(1 / 1600 + 1 / 400))
    assert lik.depth_se(1.0, 400, 1.0, n_normal=np.nan) == pytest.approx(0.05)
