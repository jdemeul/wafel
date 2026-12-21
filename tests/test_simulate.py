"""Tests of the read-level simulator: it must be faithful to how the data arise."""
import numpy as np
import pandas as pd
import pytest

from wafel import lik
from wafel import simulate as S

CLEAN = dict(fixed_pattern_sd=0.0, wave_amp=0.0, gc_bias=0.0, lowmap_frac=0.0)


@pytest.fixture(scope="module")
def mini():
    return S.genome("mini")


def _event_profile(g):
    p = S.flat_profile(g)
    p = S.with_event(p, "chr1", 5_000_000, 20_000_000, cn_a1=2, cn_b1=1)        # gain
    p = S.with_event(p, "chr1", 30_000_000, 45_000_000, cn_a1=0, cn_b1=2)       # CN-LOH
    p = S.with_event(p, "chr2", 30_000_000, 50_000_000, cn_a1=1, cn_b1=1, frac1=0.7,
                     cn_a2=2, cn_b2=1, frac2=0.3)                               # subclonal gain
    p = S.with_event(p, "chr3", 30_000_000, 50_000_000, cn_a1=1, cn_b1=1, frac1=0.6,
                     cn_a2=1, cn_b2=0, frac2=0.4)                               # subclonal loss
    return p


def _seg_bins(res, row, trim=50_000):
    b = res.bins
    return b[(b.chrom == row.chrom) & (b.start >= row.start + trim) & (b.end <= row.end - trim)
             & (b.n_valid == b.end - b.start)]


def test_genome_tables(mini):
    hg = S.genome("hg38")
    assert len(hg) == 24 and hg.length.sum() == pytest.approx(3.088e9, rel=1e-3)
    assert len(mini) == 4 and set(mini.length) == {60_000_000}
    with pytest.raises(ValueError):
        S.genome("hg37")


def test_depth_and_haplotype_fraction_per_segment(mini):
    """Expected depth and parental-A fraction are reproduced within sampling error."""
    purity = 0.7
    res = S.simulate(_event_profile(mini), mini, purity=purity, seed=3, tumour_only=False,
                     switch_rate_per_mb=0.0, **CLEAN)
    kappa = res.params["kappa_reads"]
    ph = res.truth_phaselets.set_index(["chrom", "ps"]).flipped
    hap = res.hap.join(ph, on=["chrom", "ps"])
    hap_a = np.where(hap.flipped, hap.n_h2, hap.n_h1)
    hap = hap.assign(a=hap_a, n=hap.n_h1 + hap.n_h2)
    n_checked = 0
    for row in res.truth_segments.itertuples():
        bb = _seg_bins(res, row)
        if len(bb) < 100:
            continue
        n_checked += 1
        n = bb.n_reads.sum()
        dens = bb.depth.sum() / bb.n_valid.sum()
        se = row.depth * np.sqrt(kappa / n)
        assert abs(dens - row.depth) < 4 * se, (row, dens)
        h = hap[(hap.chrom == row.chrom) & (hap.start >= row.start + 50_000) & (hap.end <= row.end - 50_000)]
        fa_obs = h.a.sum() / h.n.sum()
        fa_exp = float(lik.p_obs(row.fa, 0.005))
        se_f = np.sqrt(fa_exp * (1 - fa_exp) / h.n.sum())
        assert abs(fa_obs - fa_exp) < 4 * se_f + 1e-3, (row, fa_obs, fa_exp)
    assert n_checked >= 9
    # the subclonal rows carry the right expectations
    sub = res.truth_segments[res.truth_segments.frac2 > 0]
    assert len(sub) == 2
    r_gain = sub[sub.chrom == "chr2"].iloc[0]
    assert r_gain.b == pytest.approx(float(lik.major_fraction(1.3, 1.0, purity)), abs=1e-9)


def test_molecule_weights_match_expected_count(mini):
    res = S.simulate(_event_profile(mini), mini, purity=0.6, seed=4, **CLEAN)
    t = res.truth_segments
    expected = float((t.depth * (t.end - t.start)).sum() / res.params["read_len_mean"])
    observed = res.bins.n_reads.sum()
    assert observed == pytest.approx(expected, rel=5 * np.sqrt(1.1 / expected))
    assert res.bins.n_lowmapq.sum() == 0
    # mean depth over present, non-gap bases is the requested depth
    v = res.bins.n_valid > 0
    assert res.bins.depth[v].sum() / res.bins.n_valid[v].sum() == pytest.approx(30.0, rel=0.01)


def test_tumour_only_het_deserts(mini):
    prof = S.with_event(S.flat_profile(mini), "chr1", 30_000_000, 50_000_000, cn_a1=2, cn_b1=0)

    def tag_frac(res):
        b = res.bins
        sel = (b.chrom == "chr1") & (b.start >= 31_000_000) & (b.end <= 49_000_000)
        ctrl = (b.chrom == "chr2") & (b.n_valid > 0)
        f = lambda m: (b.n_h1[m].sum() + b.n_h2[m].sum()) / b.n_reads[m].sum()
        return f(sel), f(ctrl), b.n_het[sel].sum()

    hi_t, ctrl, nhet = tag_frac(S.simulate(prof, mini, purity=0.95, seed=1, tumour_only=True))
    assert hi_t < 0.01 and nhet == 0 and ctrl > 0.85
    mod_t, ctrl, nhet = tag_frac(S.simulate(prof, mini, purity=0.6, seed=1, tumour_only=True))
    assert mod_t > 0.8 and nhet > 1000
    hi_n, _, _ = tag_frac(S.simulate(prof, mini, purity=0.95, seed=1, tumour_only=False))
    assert hi_n > 0.8


def test_male_x_single_copy_and_no_hets(mini):
    res = S.simulate(S.flat_profile(mini, sex="XY"), mini, sex="XY", seed=2, **CLEAN)
    b = res.bins[res.bins.n_valid > 0]
    x = b.chrom == "chrX"
    ratio = (b.depth[x].sum() / b.n_valid[x].sum()) / (b.depth[~x].sum() / b.n_valid[~x].sum())
    assert ratio == pytest.approx(0.5, abs=0.02)
    assert b.n_het[x].sum() == 0 and (b.n_h1[x] + b.n_h2[x]).sum() == 0
    tx = res.truth_segments[res.truth_segments.chrom == "chrX"]
    assert (tx.germ_a + tx.germ_b == 1).all()


def test_deterministic(mini):
    prof = _event_profile(mini)
    a = S.simulate(prof, mini, seed=7, normal_depth=20)
    b = S.simulate(prof, mini, seed=7, normal_depth=20)
    c = S.simulate(prof, mini, seed=8, normal_depth=20)
    pd.testing.assert_frame_equal(a.bins, b.bins)
    pd.testing.assert_frame_equal(a.hap, b.hap)
    pd.testing.assert_frame_equal(a.normal_bins, b.normal_bins)
    assert not a.bins.depth.equals(c.bins.depth)
    p1 = S.random_profile(np.random.default_rng(5), mini)
    p2 = S.random_profile(np.random.default_rng(5), mini)
    pd.testing.assert_frame_equal(p1, p2)


def test_schema_and_gaps(mini):
    from wafel.schema import BINS_COLUMNS, HAP_COLUMNS
    res = S.simulate(S.flat_profile(mini), mini, seed=1, normal_depth=30)
    assert list(res.bins.columns) == BINS_COLUMNS and list(res.hap.columns) == HAP_COLUMNS
    gap = res.bins[(res.bins.chrom == "chr1") & (res.bins.start >= 25_000_000) & (res.bins.end <= 28_000_000)]
    assert (gap.n_valid == 0).all() and (gap.depth == 0).all() and (gap.n_reads == 0).all()
    assert np.isnan(gap.gc).all()
    # hap rows sum to the bins' tagged counts
    assert res.hap.n_h1.sum() == pytest.approx(res.bins.n_h1.sum())
    # normal: germline, flat depth near the requested value
    nb = res.normal_bins[res.normal_bins.n_valid > 0]
    assert nb.depth.sum() / nb.n_valid.sum() == pytest.approx(30.0, rel=0.02)
    # PS = phaselet start + 1, phaselet N50 near the request
    assert (res.truth_phaselets.ps == res.truth_phaselets.start + 1).all()
    assert res.params["phaselet_n50"] == pytest.approx(400_000, rel=0.3)


def test_artefacts_present(mini):
    res = S.simulate(S.flat_profile(mini), mini, seed=1, lowmap_frac=0.05, normal_depth=30)
    tb = res.truth_bins
    assert tb.fixed.std() == pytest.approx(0.03, rel=0.1)
    # GC effect: depth correlates with GC
    b = res.bins[res.bins.n_valid == 10_000]
    assert np.corrcoef(b.gc, b.depth)[0, 1] > 0.2
    # low-mappability bins: raised n_lowmapq
    low = tb.fail_p > 0.5
    assert res.bins.n_lowmapq[low].mean() > 5 * res.bins.n_lowmapq[~low].mean() + 1
    # tumour and normal share the fixed pattern but not the GC strength
    assert np.isfinite(tb.f_normal).all()


def test_random_profile(mini):
    rng = np.random.default_rng(1)
    hg = S.genome("hg38")
    p = S.random_profile(rng, hg, n_clonal=20, n_subclonal=6, ccfs=(0.3, 0.7), wgd=True, sex="XY")
    for c, grp in p.groupby("chrom"):
        L = int(hg.set_index("chrom").length[c])
        assert grp.start.iloc[0] == 0 and grp.end.iloc[-1] == L
        assert (grp.start.to_numpy()[1:] == grp.end.to_numpy()[:-1]).all()
    assert (p.frac1 >= p.frac2).all() and np.allclose(p.frac1 + p.frac2, 1)
    sub = p[p.frac2 > 0]
    assert len(sub) >= 6 and set(np.round(sub.frac2, 6)) <= {0.3}
    d = (sub.cn_a1 - sub.cn_a2).abs() + (sub.cn_b1 - sub.cn_b2).abs()
    assert (d == 1).all()
    assert (p[["cn_a1", "cn_b1"]] >= 0).all().all()
    assert ((p.cn_a1 + p.cn_b1) % 2 == 1).any()           # odd states after WGD
    y = p[(p.chrom == "chrY") & (p.start >= 2_781_479) & (p.end <= 56_887_902)]
    assert (y.cn_a1 == 0).all() and (y.cn_b1 == 2).all()   # one germline Y, doubled by WGD
    prof_mini = S.random_profile(np.random.default_rng(2), mini, n_clonal=8, n_subclonal=2)
    sim = S.simulate(prof_mini, mini, seed=2)
    t = sim.truth_segments
    w = (t.end - t.start).to_numpy(float)
    tot = (t.frac1 * (t.cn_a1 + t.cn_b1) + t.frac2 * (t.cn_a2.fillna(0) + t.cn_b2.fillna(0))).to_numpy()
    assert sim.params["ploidy"] == pytest.approx(np.average(tot, weights=w))


@pytest.mark.slow
def test_full_genome_simulation_speed():
    import time
    hg = S.genome("hg38")
    prof = S.random_profile(np.random.default_rng(3), hg)
    t = time.time()
    res = S.simulate(prof, hg, depth=30, seed=3)
    elapsed = time.time() - t
    print(f"hg38 30x simulate: {elapsed:.1f} s, {res.params['n_molecules']} molecules")
    assert elapsed < 60


def _zero_frac(p, g):
    p = p[p.chrom != "chrY"]
    zero = (p.cn_a1 + p.cn_b1 == 0) | ((p.frac2 > 0) & (p.cn_a2 + p.cn_b2 == 0))
    return float((p.end - p.start)[zero].sum() / g[g.chrom != "chrY"].length.sum())


@pytest.mark.parametrize("name", ["mini", "hg38"])
def test_random_profile_no_stacked_homozygous_deletions(name):
    """Losses never stack to (0,0): only the one focal (<= 1 Mb) deletion exists."""
    g = S.genome(name)
    worst = 0.0
    for seed in range(50):
        p = S.random_profile(np.random.default_rng(seed), g, wgd=bool(seed % 2),
                             n_subclonal=2 if name == "mini" else 6)
        worst = max(worst, _zero_frac(p, g))
        z = p[(p.cn_a1 + p.cn_b1 == 0) & (p.chrom != "chrY")]
        assert (z.end - z.start).sum() <= 1_000_000
        if seed < 10:
            q = S.random_profile(np.random.default_rng(seed), g, homdel=False)
            assert _zero_frac(q, g) == 0.0
    assert worst < 0.005
