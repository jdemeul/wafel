"""Tests of the simulator's optional systematic errors: tag bursts, the timing field, the
timing covariate and the named noise profiles. Defaults must leave the output unchanged."""
import numpy as np
import pandas as pd
import pytest

from wafel import simulate as S

CLEAN = dict(fixed_pattern_sd=0.0, wave_amp=0.0, gc_bias=0.0, lowmap_frac=0.0)


@pytest.fixture(scope="module")
def mini():
    return S.genome("mini")


def _loh_profile(g):
    """Copy-neutral LOH (2+0) on the whole of chr1 and chr2, 1+1 elsewhere."""
    p = S.flat_profile(g)
    p = S.with_event(p, "chr1", 0, 60_000_000, cn_a1=2, cn_b1=0)
    return S.with_event(p, "chr2", 0, 60_000_000, cn_a1=2, cn_b1=0)


def _minor_share(res, chroms=("chr1", "chr2")):
    h = res.hap[res.hap.chrom.isin(chroms)]
    ps = h.groupby(["chrom", "ps"])[["n_h1", "n_h2"]].sum()
    return float(np.minimum(ps.n_h1, ps.n_h2).sum() / (ps.n_h1 + ps.n_h2).sum())


def test_new_parameters_at_their_defaults_change_nothing(mini):
    p = _loh_profile(mini)
    a = S.simulate(p, mini, purity=0.8, seed=5, tumour_only=False, normal_depth=20.0)
    b = S.simulate(p, mini, purity=0.8, seed=5, tumour_only=False, normal_depth=20.0, tag_burst_rate_per_mb=0.0,
                   tag_burst_len=80_000, tag_burst_flip=0.3, timing_sd=0.0, timing_corr_bp=(1e6, 1e7))
    for k in ("bins", "hap", "normal_bins", "truth_segments", "truth_phaselets", "truth_bins"):
        pd.testing.assert_frame_equal(getattr(a, k), getattr(b, k), check_exact=True)
    assert "timing" not in a.truth_bins and len(a.truth_bursts) == 0
    assert a.params["n_bursts"] == 0 and a.params["timing_sd_realised"] == 0.0


def test_bursts_change_labels_only(mini):
    """Bursts leave depth, molecule counts and tagging untouched and move labels only."""
    p = _loh_profile(mini)
    kw = dict(purity=1.0, seed=7, tumour_only=False, switch_rate_per_mb=0.0, eps_tag=0.0, **CLEAN)
    a = S.simulate(p, mini, **kw)
    b = S.simulate(p, mini, tag_burst_rate_per_mb=1.0, tag_burst_len=100_000, tag_burst_flip=0.5, **kw)
    cols = ["chrom", "start", "end", "depth", "n_reads", "n_lowmapq", "n_het"]
    pd.testing.assert_frame_equal(a.bins[cols], b.bins[cols], check_exact=True)
    np.testing.assert_allclose(a.bins.n_h1 + a.bins.n_h2, b.bins.n_h1 + b.bins.n_h2)
    assert _minor_share(a) == 0.0  # no errors of any kind: LOH is pure
    assert _minor_share(b) > 0.0
    bu = b.truth_bursts
    assert len(bu) == b.params["n_bursts"] > 0
    # every burst lies inside the phaselet it is assigned to
    ph = b.truth_phaselets.set_index(["chrom", "ps"])
    for r in bu.itertuples():
        s, e = ph.loc[(r.chrom, r.ps), ["start", "end"]]
        assert s <= r.start < r.end <= e


def test_burst_mass_matches_rate_length_and_flip(mini):
    """In pure LOH the minor share equals the expected burst mass: share of tagged
    molecules inside bursts times the flip probability (within sampling error)."""
    p = _loh_profile(mini)
    kw = dict(purity=1.0, seed=11, tumour_only=False, switch_rate_per_mb=0.0, eps_tag=0.0, **CLEAN)
    flip = 0.3
    b = S.simulate(p, mini, tag_burst_rate_per_mb=2.0, tag_burst_len=60_000, tag_burst_flip=flip, **kw)
    bu = b.truth_bursts[b.truth_bursts.chrom.isin(["chr1", "chr2"])]
    covered = 0
    for chrom, g in bu.groupby("chrom"):
        mask = np.zeros(60_000_000 // 1_000, bool)  # union of bursts at 1 kb resolution
        for r in g.itertuples():
            mask[r.start // 1_000:r.end // 1_000] = True
        covered += mask.sum()
    expected = flip * covered / (2 * 60_000)
    got = _minor_share(b)
    assert got == pytest.approx(expected, rel=0.15)


def test_burst_flip_one_and_zero(mini):
    p = _loh_profile(mini)
    kw = dict(purity=1.0, seed=13, tumour_only=False, switch_rate_per_mb=0.0, eps_tag=0.0, tag_burst_rate_per_mb=1.0, **CLEAN)
    assert _minor_share(S.simulate(p, mini, tag_burst_flip=0.0, **kw)) == 0.0
    assert _minor_share(S.simulate(p, mini, tag_burst_flip=1.0, **kw)) > 0.0
    with pytest.raises(ValueError):
        S.simulate(p, mini, tag_burst_flip=1.5, **kw)


def test_timing_field_tumour_only_with_requested_sd(mini):
    p = S.flat_profile(mini)
    kw = dict(purity=0.7, seed=17, tumour_only=False, normal_depth=30.0, **CLEAN)
    a = S.simulate(p, mini, **kw)
    b = S.simulate(p, mini, timing_sd=0.03, **kw)
    tf = b.truth_bins["timing"].to_numpy()
    valid = b.bins.n_valid.to_numpy() > 0
    assert tf[valid].mean() == pytest.approx(1.0, abs=1e-12)
    # realised SD near the requested one (a 20 Mb component on 4 x 60 Mb varies a lot)
    assert 0.015 < b.params["timing_sd_realised"] < 0.045
    assert b.params["timing_sd_realised"] == pytest.approx(tf[valid].std())
    # the normal's rate factor is untouched, the tumour's carries the field
    np.testing.assert_array_equal(a.truth_bins.f_normal, b.truth_bins.f_normal)
    ratio = b.truth_bins.f_tumour / a.truth_bins.f_tumour
    np.testing.assert_allclose(ratio[valid] / ratio[valid].mean(), tf[valid], rtol=1e-9)
    # depth follows the field: correlation of 1 Mb depth ratios with the field
    win = b.bins.start // 1_000_000
    d = (b.bins.depth / a.bins.depth.where(a.bins.depth > 0)).groupby([b.bins.chrom, win]).mean()
    t = b.truth_bins.timing.groupby([b.bins.chrom, win]).mean()
    assert np.corrcoef(d.dropna(), t[d.notna()])[0, 1] > 0.5


def test_timing_field_correlation_lengths(mini):
    """Lag correlation of the log field falls with distance as the two AR(1) components
    say: one short component only gives a fast decay."""
    p = S.flat_profile(mini)
    r = S.simulate(p, mini, purity=0.7, seed=19, timing_sd=0.03, timing_corr_bp=(500_000, 500_000), **CLEAN)
    x = np.log(r.truth_bins.timing.to_numpy())
    chrom = r.truth_bins.chrom.to_numpy()
    lag = 50  # 500 kb in 10 kb bins
    same = chrom[lag:] == chrom[:-lag]
    rho = np.corrcoef(x[lag:][same], x[:-lag][same])[0, 1]
    assert rho == pytest.approx(np.exp(-1.0), abs=0.15)


def test_timing_covariate_has_the_requested_correlation(mini):
    p = S.flat_profile(mini)
    r = S.simulate(p, mini, purity=0.7, seed=23, timing_sd=0.027, **CLEAN)
    x = np.log(r.truth_bins.timing.to_numpy())
    valid = r.bins.n_valid.to_numpy() > 0
    for corr in (0.5, 0.9, 1.0, -0.3):
        cv = S.timing_covariate(r, corr)
        assert list(cv.columns) == ["chrom", "start", "end", "rt"]
        assert len(cv) == len(r.bins)
        assert cv.rt[valid].notna().all() and cv.rt[~valid].isna().all()
        assert np.corrcoef(cv.rt[valid], x[valid])[0, 1] == pytest.approx(corr, abs=1e-9)
    # deterministic
    pd.testing.assert_frame_equal(S.timing_covariate(r, 0.5), S.timing_covariate(r, 0.5))
    with pytest.raises(ValueError):
        S.timing_covariate(S.simulate(p, mini, purity=0.7, seed=23, **CLEAN), 0.5)


def test_streams_are_independent(mini):
    """Bursts draw from their own stream: with them on, the timing field, depth, hets and
    phaselets stay as they were."""
    p = _loh_profile(mini)
    kw = dict(purity=0.9, seed=29, tumour_only=False, normal_depth=30.0, timing_sd=0.02)
    t = S.simulate(p, mini, **kw)
    tb = S.simulate(p, mini, tag_burst_rate_per_mb=0.5, **kw)
    np.testing.assert_array_equal(t.truth_bins.timing, tb.truth_bins.timing)
    pd.testing.assert_frame_equal(t.truth_phaselets, tb.truth_phaselets)
    pd.testing.assert_frame_equal(t.bins[["depth", "n_reads", "n_het"]], tb.bins[["depth", "n_reads", "n_het"]])
    pd.testing.assert_frame_equal(t.normal_bins[["depth", "n_reads"]], tb.normal_bins[["depth", "n_reads"]])


def test_noise_profiles():
    assert set(S.NOISE_PROFILES) == {"real_tags", "real_vote"}
    for name, prof in S.NOISE_PROFILES.items():
        assert set(prof) == {"switch_rate_per_mb", "eps_tag", "tag_burst_rate_per_mb", "tag_burst_len",
                             "tag_burst_flip"}, name
        assert prof["switch_rate_per_mb"] == 0.15  # measured, must not be tuned
    assert S.NOISE_PROFILES["real_tags"]["eps_tag"] == 0.010
    assert S.NOISE_PROFILES["real_vote"]["eps_tag"] == 0.003
    g = S.genome("mini")
    r = S.simulate(S.flat_profile(g), g, purity=0.5, seed=3, **S.NOISE_PROFILES["real_tags"])
    assert r.params["n_bursts"] > 0


def test_timing_gc_corr(mini):
    """0 leaves the field as it was; otherwise the field keeps its SD and follows 1 Mb GC."""
    p = S.flat_profile(mini)
    kw = dict(purity=0.7, seed=31, timing_sd=0.03, timing_corr_bp=(1_500_000, 5_000_000))
    a = S.simulate(p, mini, **kw)
    a0 = S.simulate(p, mini, timing_gc_corr=0.0, **kw)
    pd.testing.assert_frame_equal(a.bins, a0.bins, check_exact=True)
    b = S.simulate(p, mini, timing_gc_corr=0.9, **kw)
    valid = b.bins.n_valid.to_numpy() > 0
    gc1 = np.concatenate([S._gc_smooth(g.to_numpy(), 100) for _, g in b.bins.groupby("chrom", sort=False).gc])
    xa = np.log(a.truth_bins.timing.to_numpy())[valid]
    xb = np.log(b.truth_bins.timing.to_numpy())[valid]
    r_a = np.corrcoef(xa, gc1[valid])[0, 1]
    r_b = np.corrcoef(xb, gc1[valid])[0, 1]
    assert abs(r_a) < 0.3 and r_b > r_a + 0.3
    assert 0.5 < xb.std() / xa.std() < 2.0
    with pytest.raises(ValueError):
        S.simulate(p, mini, timing_gc_corr=1.5, **kw)


def test_burst_length_table(mini):
    """A (lo, hi, weight) table draws lengths inside the classes in proportion to the weights."""
    rng = np.random.default_rng(1)
    tab = ((5_000, 15_000, 3.0), (100_000, 200_000, 1.0))
    ln = S._burst_lengths(rng, 20_000, tab)
    small = (ln >= 5_000) & (ln < 15_000)
    big = (ln >= 100_000) & (ln < 200_000)
    assert np.all(small | big)
    assert small.mean() == pytest.approx(0.75, abs=0.02)
    p = _loh_profile(mini)
    r = S.simulate(p, mini, purity=1.0, seed=37, tumour_only=False, switch_rate_per_mb=0.0, eps_tag=0.0,
                   tag_burst_rate_per_mb=1.0, tag_burst_len=tab, tag_burst_flip=1.0, **CLEAN)
    L = (r.truth_bursts.end - r.truth_bursts.start).to_numpy()
    assert L.max() < 200_000 and len(L) > 100
    assert r.params["tag_burst_len"] == tuple(tuple(float(v) for v in row) for row in tab)
    with pytest.raises(ValueError):
        S.simulate(p, mini, tag_burst_rate_per_mb=1.0, tag_burst_len=((10, 5, 1.0),))
