import itertools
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


# --------------------------------------------------------------------------- #
# phase switches (Config.switch_rate)
# --------------------------------------------------------------------------- #
def test_chain_equals_sum_over_all_orientation_paths():
    rng = np.random.default_rng(3)
    n = rng.integers(5, 40, 7).astype(float)
    a = rng.binomial(n.astype(int), 0.6).astype(float)
    chain = np.array([4, 4, 4, 4, 9, 9, 9])
    pos = np.array([25e3, 75e3, 125e3, 425e3, 25e3, 75e3, 275e3])
    rate, eps, b = 0.8, 0.005, np.array([0.5, 0.61, 0.9])
    o = rng.permutation(7)
    keys, got = lik.chains_grid(a[o], n[o], chain[o], pos[o], 0.0, eps, rate, b)
    assert keys.tolist() == [4, 9]
    p = lik.p_obs(b, eps)
    for k, row in zip(keys, got):
        i = np.flatnonzero(chain == k)
        t = 0.5 * (1 - np.exp(-2 * rate * np.diff(pos[i]) / 1e6))
        total = 0.0
        for path in itertools.product([0, 1], repeat=i.size):
            w = 0.5 * np.prod([t[j] if path[j] != path[j + 1] else 1 - t[j] for j in range(t.size)])
            for s, j in zip(path, i):
                q = 1 - p if s else p
                w = w * q ** a[j] * (1 - q) ** (n[j] - a[j])
            total = total + w
        np.testing.assert_allclose(row, np.log(total), rtol=1e-10)


def test_chain_without_switches_is_the_piece_mixture():
    a, n = np.array([12.0, 20.0, 9.0]), np.array([30.0, 41.0, 25.0])
    _, got = lik.chains_grid(a, n, [1, 1, 1], [0, 1e5, 2e5], 0.0, 0.005, 1e-12)
    want = lik.pieces_grid(a.sum(), n.sum(), 0.0, 0.005)
    np.testing.assert_allclose(got, want, atol=1e-6)


def test_chain_recovers_b_across_switches_and_keeps_balance():
    rng = np.random.default_rng(11)
    pos = np.arange(1200) * 50e3
    chain = np.arange(1200) // 12                      # 600 kb phase sets
    side = (np.cumsum(rng.random(1200) < 0.15 * 0.05 * 4) + chain * 7) % 2   # 0.6 switches per Mb
    n = np.full(1200, 60.0)
    for b, tol in ((0.5, 0.012), (0.56, 0.006), (0.7, 0.006)):
        q = lik.p_obs(b, 0.005)
        a = rng.binomial(60, np.where(side == 1, q, 1 - q)).astype(float)
        m = lik.chain_baf_mle(a, n, chain, pos, 1e-4, 0.005, 0.15)
        assert abs(m["b"] - b) < tol
        assert (m["p_balanced"] < 1e-6) == (b > 0.5)
        if b == 0.7:
            tot = np.bincount(chain, a), np.bincount(chain, n)
            assert lik.baf_mle(*tot, 1e-4, 0.005)["b"] < 0.69          # the bias this removes
            post = lik.chain_orientation_posterior(a, n, b, chain, pos, 1e-4, 0.005, 0.15)
            assert ((post > 0.5) == (side == 1)).mean() > 0.99
