"""Tests of depth normalisation, masking, noise estimation and sex inference."""
import warnings

import numpy as np
import pandas as pd
import pytest

from wafel import normalise as N
from wafel import simulate as S
from wafel.schema import Config
from wafel.segment import is_sex_chrom


@pytest.fixture(scope="module")
def mini():
    return S.genome("mini")


@pytest.fixture(scope="module")
def flat_sim(mini):
    return S.simulate(S.flat_profile(mini), mini, seed=11, normal_depth=40)


def _auto_unmasked(nb):
    return ~nb["mask"].to_numpy() & np.array([is_sex_chrom(c) is None for c in nb.chrom])


def test_gc_effect_removed(flat_sim):
    b = flat_sim.bins
    full = (b.n_valid == b.end - b.start).to_numpy()
    raw = (b.depth / b.n_valid).to_numpy()
    before = np.corrcoef(b.gc[full], raw[full])[0, 1]
    nb = N.normalise(b)
    u = ~nb["mask"].to_numpy()
    after = np.corrcoef(nb.gc[u], nb.ratio[u])[0, 1]
    assert before > 0.3
    assert abs(after) < 0.05
    dec = nb[u].groupby(pd.qcut(nb.gc[u], 10), observed=True).apply(
        lambda d: d.depth.sum() / d.expected.sum())
    assert np.abs(dec - 1).max() < 0.03


def test_ratio_median_and_expected(flat_sim):
    nb = N.normalise(flat_sim.bins)
    sel = _auto_unmasked(nb)
    assert np.median(nb.ratio[sel]) == pytest.approx(1.0, abs=1e-12)
    ok = nb.expected > 0
    assert np.allclose(nb.ratio[ok], nb.depth[ok] / nb.expected[ok])
    assert set(["expected", "ratio", "mask"]) <= set(nb.columns)


def test_masking_rules(flat_sim):
    b = flat_sim.bins.copy()
    cfg = Config()
    i_nvalid, i_lowmap, i_black = 100, 200, 300
    b.loc[i_nvalid, "n_valid"] = 0.85 * 10_000
    b.loc[i_lowmap, "n_lowmapq"] = b.loc[i_lowmap, "n_reads"]          # 50% low MAPQ
    b.loc[i_lowmap + 1, "n_lowmapq"] = 0.2 * b.loc[i_lowmap + 1, "n_reads"]  # 17%: kept
    bl = pd.DataFrame({"chrom": [b.chrom[i_black]], "start": [b.start[i_black] + 10],
                       "end": [b.start[i_black] + 20]})
    nb = N.normalise(b, cfg=cfg, blacklist=bl)
    m = nb["mask"].to_numpy()
    assert m[i_nvalid] and m[i_lowmap] and m[i_black]
    assert not m[i_lowmap + 1] and not m[i_black + 1] and not m[i_black - 1]
    gap = (nb.chrom == "chr1") & (nb.start >= 25_000_000) & (nb.end <= 28_000_000)
    assert m[gap.to_numpy()].all()
    # zero expected depth: normal has no reads in a region
    nbins = flat_sim.normal_bins.copy()
    nbins.loc[500:509, "depth"] = 0.0
    nn = N.normalise(flat_sim.bins, normal_bins=nbins)
    assert nn["mask"].to_numpy()[500:510].all()
    assert (nn.loc[nn["mask"], "expected"].fillna(0) >= 0).all()


def test_matched_normal_removes_fixed_pattern(mini):
    res = S.simulate(S.flat_profile(mini), mini, seed=12, fixed_pattern_sd=0.2,
                     normal_depth=200, depth=60)
    fixed = res.truth_bins.fixed.to_numpy()
    # bins see the fixed pattern of their neighbours through molecules spanning them
    smooth = np.convolve(np.log(fixed), np.ones(3) / 3, mode="same")
    to = N.normalise(res.bins)
    rm = N.normalise(res.bins, normal_bins=res.normal_bins, cfg=Config(normal_mode="ratio"))
    mm = N.normalise(res.bins, normal_bins=res.normal_bins, cfg=Config(normal_mode="mask"))
    u = ~(to["mask"] | rm["mask"]).to_numpy()
    c_to = np.corrcoef(smooth[u], np.log(to.ratio[u]))[0, 1]
    c_rm = np.corrcoef(smooth[u], np.log(rm.ratio[u]))[0, 1]
    c_mm = np.corrcoef(smooth[u], np.log(mm.ratio[u]))[0, 1]
    assert c_to > 0.3 and c_mm > 0.3
    assert abs(c_rm) < 0.05
    # a panel of normals carrying the same fixed pattern removes it as well
    pon = res.normal_bins[["chrom", "start", "end"]].assign(expected=res.normal_bins.depth)
    pn = N.normalise(res.bins, pon=pon)
    up = ~pn["mask"].to_numpy() & u
    assert abs(np.corrcoef(smooth[up], np.log(pn.ratio[up]))[0, 1]) < 0.05


def test_ratio_mode_male_x_on_diploid_scale(mini):
    """In ratio mode a normal-like male X keeps r = 1/2, as in tumour-only mode."""
    res = S.simulate(S.flat_profile(mini, sex="XY"), mini, sex="XY", seed=13, normal_depth=30)
    for nb in (N.normalise(res.bins), N.normalise(res.bins, normal_bins=res.normal_bins)):
        u = ~nb["mask"]
        x = u & (nb.chrom == "chrX")
        assert nb.depth[x].sum() / nb.expected[x].sum() == pytest.approx(0.5, abs=0.03)


def test_estimate_noise_kappa_and_phi(mini):
    """kappa ~ E[L^2]/E[L]^2 (+ fixed-pattern term); phi_b ~ 1 (binomial) when the
    simulation has no extra haplotype dispersion; rho_bb is the fixed prior."""
    sigma = 0.25
    k_reads = np.exp(sigma**2)
    clean, fp = [], []
    for seed in range(3):
        res = S.simulate(S.flat_profile(mini), mini, seed=20 + seed, fixed_pattern_sd=0.0,
                         wave_amp=0.0, lowmap_frac=0.0, read_len_sigma=sigma)
        nz = N.estimate_noise(N.normalise(res.bins), res.hap)
        clean.append(nz["kappa_raw"])
        assert nz["rho_bb"] == Config().rho_bb and nz["n_pairs_hap"] > 1000
        assert nz["phi_b"] >= 1.0 and 0.85 < nz["phi_b_raw"] < 1.15
        res = S.simulate(S.flat_profile(mini), mini, seed=30 + seed, fixed_pattern_sd=0.05,
                         wave_amp=0.0, lowmap_frac=0.0, read_len_sigma=sigma)
        nb = N.normalise(res.bins)
        nz = N.estimate_noise(nb, res.hap)
        n_sb = nz["superbin_bp"] / 10_000
        mol_per_sb = nb.n_reads[~nb["mask"]].mean() * n_sb
        fp.append(nz["kappa_raw"] - mol_per_sb * 0.05**2 / n_sb)
    assert np.mean(clean) == pytest.approx(k_reads, rel=0.06)
    assert np.mean(fp) == pytest.approx(k_reads, rel=0.08)


def test_estimate_noise_floors(flat_sim):
    nb = N.normalise(flat_sim.bins)
    nz = N.estimate_noise(nb, flat_sim.hap, Config(kappa_min=5.0, phi_min=3.0, rho_bb=0.002))
    assert nz["kappa"] == 5.0 and nz["phi_b"] == 3.0 and nz["rho_bb"] == 0.002
    assert {"kappa_raw", "phi_b_raw", "n_pairs_depth", "n_pairs_hap"} <= set(nz)


def test_estimate_noise_without_haplotags(flat_sim):
    nb = N.normalise(flat_sim.bins)
    empty = flat_sim.hap.iloc[:0]
    with pytest.warns(UserWarning, match="phi_b"):
        nz = N.estimate_noise(nb, empty)
    assert nz["phi_b"] == Config().phi_min and nz["n_pairs_hap"] == 0
    sparse = flat_sim.hap.assign(n_h1=flat_sim.hap.n_h1 * 0.01, n_h2=flat_sim.hap.n_h2 * 0.01)
    with pytest.warns(UserWarning, match="phi_b"):
        assert N.estimate_noise(nb, sparse)["phi_b"] == Config().phi_min


def test_gc_fit_does_not_crash_on_oscillating_extremes(mini):
    """Benchmark reproduction: used to raise 'GC curve did not converge'."""
    res = S.simulate(S.flat_profile(mini), mini, purity=0.3, depth=30, tumour_only=False,
                     normal_depth=30.0, seed=1266758537)
    nb = N.normalise(res.bins, normal_bins=res.normal_bins)
    sel = _auto_unmasked(nb)
    assert np.median(nb.ratio[sel]) == pytest.approx(1.0)
    assert np.isfinite(nb.expected[sel]).all()


def test_small_genomes(flat_sim):
    b = flat_sim.bins
    small = b[(b.chrom == "chr1") & (b.start < 20_000_000)]            # 2,000 bins: fewer strata
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        nb = N.normalise(small)
    assert np.median(nb.ratio[~nb["mask"]]) == pytest.approx(1.0)
    tiny = b[(b.chrom == "chr1") & (b.start < 4_000_000)]              # 400 bins: no GC curve
    with pytest.warns(UserWarning, match="too few bins"):
        nb = N.normalise(tiny)
    assert np.median(nb.ratio[~nb["mask"]]) == pytest.approx(1.0)


def test_n_reads_normal_and_ratio_mode_kappa(mini):
    """kappa is a per-sample quantity in ratio mode; the normal's counts are carried
    separately in n_reads_normal (ratio mode only; NaN otherwise, column always present)."""
    res = S.simulate(S.flat_profile(mini), mini, seed=15, normal_depth=30, fixed_pattern_sd=0.0)
    to = N.normalise(res.bins)
    rm = N.normalise(res.bins, normal_bins=res.normal_bins)
    mm = N.normalise(res.bins, normal_bins=res.normal_bins, cfg=Config(normal_mode="mask"))
    assert to.n_reads_normal.isna().all() and mm.n_reads_normal.isna().all()
    assert np.array_equal(rm.n_reads_normal.to_numpy(), res.normal_bins.n_reads.to_numpy())
    k_to = N.estimate_noise(to, res.hap)["kappa_raw"]
    nz = N.estimate_noise(rm, res.hap)
    assert nz["ratio_mode"]
    assert nz["kappa_raw"] == pytest.approx(k_to, rel=0.12)


def test_infer_sex(mini):
    xx = S.simulate(S.flat_profile(mini), mini, seed=14, normal_depth=30)
    xy = S.simulate(S.flat_profile(mini, sex="XY"), mini, sex="XY", seed=14, normal_depth=30)
    assert N.infer_sex(xx.bins) == "XX" and N.infer_sex(xx.bins, xx.normal_bins) == "XX"
    assert N.infer_sex(xy.bins) == "XY" and N.infer_sex(xy.bins, xy.normal_bins) == "XY"


def test_no_gc_column_warns(flat_sim):
    b = flat_sim.bins.assign(gc=np.nan)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        nb = N.normalise(b)
    assert any("GC correction skipped" in str(x.message) for x in w)
    assert np.median(nb.ratio[_auto_unmasked(nb)]) == pytest.approx(1.0)


@pytest.mark.slow
def test_full_genome_normalise_speed():
    import time
    hg = S.genome("hg38")
    res = S.simulate(S.random_profile(np.random.default_rng(4), hg), hg, seed=4, normal_depth=30)
    t = time.time()
    nb = N.normalise(res.bins, normal_bins=res.normal_bins)
    nz = N.estimate_noise(nb, res.hap)
    elapsed = time.time() - t
    print(f"hg38 normalise + estimate_noise: {elapsed:.1f} s; kappa {nz['kappa']:.3f}")
    assert elapsed < 30
