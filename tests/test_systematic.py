"""Tests of the systematic-error work of 0.3.0: covariates fitted within segments
(Config.covariate_refit), the depth-wave estimate and allowance and the haplotype
allowance (Config.systematic_allowance), and robust_pieces."""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from wafel import lik, normalise as nz, subclonal
from wafel import simulate as S
from wafel.schema import Config

import _synth
from _synth import SegSpec, synth_genome

MB = 1_000_000
OFF = dict(covariate_refit=False, systematic_allowance=False, robust_pieces=False)


# --------------------------------------------------------------------------- #
# the haplotype allowance
# --------------------------------------------------------------------------- #
def _bimodal_curve():
    g = subclonal.B_SPLINE_GRID
    vals = -2000 * (g - 0.62) ** 2 * (g - 0.9) ** 2 * 50 - 30 * np.exp(-((g - 0.75) / 0.02) ** 2)
    return subclonal.BafCurve.from_values(vals)


@pytest.mark.parametrize("which", ["pieces", "bimodal"])
def test_max_in_matches_brute_force(which):
    rng = np.random.default_rng(1)
    if which == "pieces":
        n = rng.integers(20, 300, 40).astype(float)
        a = rng.binomial(n.astype(int), np.where(rng.random(40) < 0.5, 0.7, 0.3)).astype(float)
        curve = subclonal.BafCurve.from_pieces(a, n, 1e-4, 0.005)
    else:
        curve = _bimodal_curve()
        fine = curve(np.linspace(0.5, 1, 20001))
        assert np.sum((fine[1:-1] > fine[:-2]) & (fine[1:-1] > fine[2:])) >= 2   # really two modes
    lo = rng.uniform(0.5, 1.0, 300)
    hi = np.minimum(lo + rng.uniform(0, 0.2, 300), 1.0)
    got = curve.max_in(lo, hi)
    brute = np.array([curve(np.linspace(x, y, 4001)).max() for x, y in zip(lo, hi)])
    assert np.all(got >= brute - 1e-6)
    assert np.max(got - brute) < 1e-3          # never above the curve by more than a cubic bulge
    # degenerate interval: the curve itself
    np.testing.assert_allclose(curve.max_in(lo, lo), curve(lo))


def test_allowance_interval_and_settings():
    np.testing.assert_allclose(subclonal.b_allowed_low([0.5, 1.0, 0.8], 0.06), [0.5, 0.94, 0.764])
    assert subclonal.flip_frac_of(Config()) == 0.06
    assert subclonal.flip_frac_of(Config(switch_rate=0.15)) == 0.03
    assert subclonal.flip_frac_of(Config(flip_frac=0.01)) == 0.01
    assert subclonal.flip_frac_of(Config(flip_frac=0.01, systematic_allowance=False)) == 0.0
    with pytest.raises(ValueError):
        subclonal.flip_frac_of(Config(flip_frac=0.7))


def _pulled_loh_genome(seed=3, pull=0.05):
    """Clonal genome at purity 0.9 whose LOH segments (2+0) have haplotype fractions
    pulled towards 0.5 by switched labels on a share ``pull`` of their molecules."""
    rng = np.random.default_rng(seed)
    spec = []
    for k in range(12):
        spec += [SegSpec(40 * MB, [(1, 1)], [1.0], chrom=f"c{k}"),
                 SegSpec(30 * MB, [[(2, 0)], [(2, 1)], [(1, 0)]][k % 3][0:1], [1.0], chrom=f"c{k}")]
    seg, pcs, noise, truth = synth_genome(rng, 0.9, None, spec)
    loh = truth.index[(truth["n_min1"] == 0) & (truth["n_maj1"] == 2)]
    for sid in loh:
        m = pcs["segment_id"] == sid
        n = pcs.loc[m, "n_h1"] + pcs.loc[m, "n_h2"]
        maj = np.maximum(pcs.loc[m, "n_h1"], pcs.loc[m, "n_h2"])
        moved = np.round(pull * n)
        new_maj, new_min = maj - moved, n - maj + moved
        h1_major = pcs.loc[m, "n_h1"] >= pcs.loc[m, "n_h2"]
        pcs.loc[m, "n_h1"] = np.where(h1_major, new_maj, new_min)
        pcs.loc[m, "n_h2"] = np.where(h1_major, new_min, new_maj)
        a, nn = pcs.loc[m, "n_h1"].to_numpy(float), (pcs.loc[m, "n_h1"] + pcs.loc[m, "n_h2"]).to_numpy(float)
        seg.loc[seg["segment_id"] == sid, "b"] = lik.baf_mle(a, nn, 1e-4, 0.005)["b"]
    return seg, pcs, noise, truth, loh


def test_flip_allowance_keeps_pulled_loh_clonal():
    seg, pcs, noise, truth, loh = _pulled_loh_genome(pull=0.04)
    psi = truth.attrs["psi"]
    old, _, _ = subclonal.call_subclones(seg, pcs, 0.9, psi, noise, Config(**OFF))
    new, _, _ = subclonal.call_subclones(seg, pcs, 0.9, psi, noise, Config())
    in_loh = old["segment_id"].isin(loh)
    print("0.2.0 subclonal LOH segments:", int((old.loc[in_loh, "call"] == "subclonal").sum()), "of", len(loh))
    assert (old.loc[in_loh, "call"] == "subclonal").sum() >= len(loh) // 2
    assert (new.loc[new["segment_id"].isin(loh), "call"] == "clonal").all()
    # a pull beyond the allowance (12% of the molecules) is still seen
    seg2, pcs2, noise2, truth2, loh2 = _pulled_loh_genome(pull=0.12)
    new2, _, _ = subclonal.call_subclones(seg2, pcs2, 0.9, truth2.attrs["psi"], noise2, Config())
    assert (new2.loc[new2["segment_id"].isin(loh2), "call"] == "subclonal").sum() >= len(loh2) // 2


def test_flip_allowance_keeps_balanced_margin():
    """A balanced state has no allowance: a small subclonal imbalance on 1+1 is found as
    before (dev_b is measured from b = 0.5 exactly)."""
    rng = np.random.default_rng(4)
    spec = [SegSpec(60 * MB, [(1, 1)], [1.0], chrom=f"c{k}") for k in range(8)]
    spec += [SegSpec(60 * MB, [(2, 0)], [1.0], chrom="c8"),
             SegSpec(40 * MB, [(1, 1), (2, 0)], [0.6, 0.4], chrom="c9")]
    seg, pcs, noise, truth = synth_genome(rng, 0.7, None, spec)
    cfg = Config(covariate_refit=False, robust_pieces=False)
    calls, _, _ = subclonal.call_subclones(seg, pcs, 0.7, truth.attrs["psi"], noise, cfg)
    assert calls.loc[calls["chrom"] == "c9", "call"].eq("subclonal").all()


# --------------------------------------------------------------------------- #
# depth: sigma_wave enters the subclonal stage
# --------------------------------------------------------------------------- #
def test_sigma_wave_widens_depth_and_raises_minimum():
    rng = np.random.default_rng(5)
    spec = [SegSpec(50 * MB, [(1, 1)], [1.0], chrom=f"c{k}") for k in range(10)]
    spec += [SegSpec(50 * MB, [(2, 1)], [1.0], chrom="c10"), SegSpec(50 * MB, [(1, 0)], [1.0], chrom="c11")]
    seg, pcs, noise, truth = synth_genome(rng, 0.7, None, spec)
    # a depth wave of +5% on one balanced segment: a depth-only call at 0.2.0
    seg.loc[seg["chrom"] == "c3", "r"] *= 1.05
    psi = truth.attrs["psi"]
    old, _, _ = subclonal.call_subclones(seg, pcs, 0.7, psi, noise, Config(**OFF))
    assert old.loc[old["chrom"] == "c3", "call"].iloc[0] == "subclonal"
    noisy = dict(noise, sigma_wave=0.02)
    new, _, _ = subclonal.call_subclones(seg, pcs, 0.7, psi, noisy, Config())
    assert new.loc[new["chrom"] == "c3", "call"].iloc[0] == "clonal"
    prep = subclonal.prepare(seg, pcs, noisy, Config())
    view = subclonal.systematic_view(prep, Config())
    np.testing.assert_allclose(view.se_r, np.sqrt(prep.se_r**2 + (0.02 * prep.r) ** 2))
    assert view.margin_r_eff == pytest.approx(0.06)
    assert subclonal.systematic_view(prep, Config(**OFF)) is prep
    # the fit's own test is unchanged
    ct_fit = subclonal.clonal_test(prep, 0.7, psi, Config())
    ct_old = subclonal.clonal_test(subclonal.prepare(seg, pcs, noise, Config(**OFF)), 0.7, psi, Config(**OFF))
    np.testing.assert_array_equal(ct_fit.subclonal, ct_old.subclonal)


# --------------------------------------------------------------------------- #
# robust_pieces
# --------------------------------------------------------------------------- #
def test_one_phase_set_cannot_make_a_call():
    rng = np.random.default_rng(6)
    spec = [SegSpec(50 * MB, [(1, 1)], [1.0], chrom=f"c{k}") for k in range(10)]
    spec += [SegSpec(50 * MB, [(2, 1)], [1.0], chrom="c10"), SegSpec(50 * MB, [(1, 0)], [1.0], chrom="c11"),
             SegSpec(40 * MB, [(1, 1), (2, 0)], [0.6, 0.4], chrom="c12")]
    seg, pcs, noise, truth = synth_genome(rng, 0.7, None, spec)
    sid = int(seg.loc[seg["chrom"] == "c2", "segment_id"].iloc[0])
    m = pcs.index[pcs["segment_id"] == sid]
    big = m[np.argmax((pcs.loc[m, "n_h1"] + pcs.loc[m, "n_h2"]).to_numpy())]
    n = pcs.loc[big, "n_h1"] + pcs.loc[big, "n_h2"]
    pcs.loc[big, ["n_h1", "n_h2"]] = [round(0.75 * n), n - round(0.75 * n)]   # one biased phase set
    psi = truth.attrs["psi"]
    old, _, _ = subclonal.call_subclones(seg, pcs, 0.7, psi, noise, Config(**OFF))
    assert old.loc[old["chrom"] == "c2", "call"].iloc[0] == "subclonal"
    new, _, _ = subclonal.call_subclones(seg, pcs, 0.7, psi, noise, Config())
    row = new.loc[new["chrom"] == "c2"].iloc[0]
    assert row["call"] == "clonal" and "one_phase_set" in row["flags"]
    assert new.loc[new["chrom"] == "c12", "call"].eq("subclonal").all()   # spread over many: kept
    # a call that rests on depth as well is not checked
    no_robust, _, _ = subclonal.call_subclones(seg, pcs, 0.7, psi, noise, Config(robust_pieces=False))
    assert no_robust.loc[no_robust["chrom"] == "c2", "call"].iloc[0] == "subclonal"


def test_phase_set_rows_sum_to_the_curve():
    rng = np.random.default_rng(7)
    seg, pcs, noise, _ = synth_genome(rng, 0.7, None, [SegSpec(30 * MB, [(2, 1)], [1.0], chrom="c1")])
    pcs = pd.concat([pcs, pcs.iloc[:3].assign(start=pcs["start"].iloc[:3] + 1)])   # two pieces of a phase set
    seg.loc[0, "n_pieces"] = len(pcs)
    for cfg in (Config(), Config(switch_rate=0.15)):
        prep = subclonal.prepare(seg, pcs, noise, cfg)
        keys, rows = prep.ps_rows[0]
        assert len(keys) == pcs["ps"].nunique() == rows.shape[0]
        np.testing.assert_allclose(prep.curves[0](subclonal.B_SPLINE_GRID), rows.sum(axis=0), atol=1e-6)


# --------------------------------------------------------------------------- #
# covariates and waves on simulated bins
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def mini_matched():
    g = S.genome("mini")
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 25_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr3", 30_000_000, 50_000_000, cn_a1=3, cn_b1=1)
    return S.simulate(prof, g, seed=2, purity=0.7, normal_depth=30.0, tumour_only=False)


def _norm_seg(res, cfg, bins=None):
    from wafel import segment as sg
    b = nz.normalise(res.bins if bins is None else bins, normal_bins=res.normal_bins, cfg=cfg)
    noise = nz.estimate_noise(b, res.hap, cfg)
    segs, _ = sg.segment(b, res.hap, cfg, noise=noise)
    return b, noise, segs


def test_waves_estimate():
    """On a flat genome (on the mini genome's 147 window pairs the estimate is noisy:
    each copy-number step adds outlying pairs, and the sampling variance subtracted is
    of the size of the wave variance)."""
    g = S.genome("mini")
    res = S.simulate(S.flat_profile(g), g, seed=2, purity=0.7, normal_depth=30.0, tumour_only=False)
    cfg = Config(genome="mini")
    b, noise, segs = _norm_seg(res, cfg)
    w0 = nz.estimate_waves(b, segs, noise)
    assert w0["sigma_wave"] < 0.01
    # a smooth wave of SD 4% over the tumour
    # a smooth Gaussian field of SD 4% (correlation length about 1 Mb, so windows 5 Mb
    # apart are independent), in the tumour only
    from scipy.ndimage import gaussian_filter1d
    bins = res.bins.copy()
    rng = np.random.default_rng(8)
    field = np.zeros(len(bins))
    for c in pd.unique(bins["chrom"]):
        m = (bins["chrom"] == c).to_numpy()
        z = gaussian_filter1d(rng.normal(size=m.sum()), 100)   # 100 bins = 1 Mb
        field[m] = z
    lw = 0.04 * field / field.std()
    wave = np.exp(lw)
    # the target: SD of the field's 1 Mb window means (what sigma_wave describes)
    target = pd.Series(lw).groupby([bins["chrom"].to_numpy(), bins["start"].to_numpy() // MB]).mean().std()
    bins["depth"] = np.round(bins["depth"] * wave)
    bins["n_reads"] = bins["n_reads"] * wave
    b2, noise2, segs2 = _norm_seg(res, cfg, bins)
    w = nz.estimate_waves(b2, segs2, noise2)
    print(w0, w, target)
    assert 0.75 * target < w["sigma_wave"] < 1.25 * target
    assert 0.75 * target < w["sigma_wave_lag"] < 1.25 * target


def test_all_switches_off_is_0_2_0_noise_and_segments(mini_matched):
    from wafel import pipeline
    res = mini_matched
    cfg = Config(genome="mini", **OFF)
    b, noise, segs, _ = pipeline.segment_tables(res.bins, res.hap, cfg, normal_bins=res.normal_bins)
    assert "covariates" not in b.attrs and "sigma_wave" not in noise
    b0, noise0, segs0 = _norm_seg(res, cfg)
    pd.testing.assert_frame_equal(segs, segs0)


# --------------------------------------------------------------------------- #
# every new switch at its 0.2.0 value reproduces 0.2.0
# --------------------------------------------------------------------------- #
V020 = dict(parsimony_tiebreak="any", covariate_refit=False, systematic_allowance=False, robust_pieces=False)


def test_switches_at_0_2_0_values_reproduce_0_2_0(tmp_path):
    """tests/data/v020_mini_*.tsv were written by wafel 0.2.0 (commit 827e594) from the
    tables simulated here (simulator defaults are unchanged in 0.3.0), after a round trip
    through TSV files as here (the text form of the haplotype counts differs from the
    simulated floats in the last digit, which moves b by about 1e-7)."""
    from pathlib import Path
    from wafel import io, pipeline
    g = S.genome("mini")
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 25_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr2", 5_000_000, 20_000_000, cn_a1=1, cn_b1=0)
    prof = S.with_event(prof, "chr2", 30_000_000, 50_000_000, cn_a1=1, cn_b1=1, frac1=0.65, cn_a2=2, cn_b2=1,
                        frac2=0.35)
    prof = S.with_event(prof, "chr3", 30_000_000, 50_000_000, cn_a1=3, cn_b1=1)
    res = S.simulate(prof, g, seed=2, purity=0.7, normal_depth=30.0, tumour_only=False)
    tabs = {}
    for k, df in (("bins", res.bins), ("hap", res.hap), ("normal", res.normal_bins)):
        io.write_table(df, tmp_path / f"{k}.tsv.gz")
        tabs[k] = io.read_table(tmp_path / f"{k}.tsv.gz")
    out = pipeline.run_from_tables(tabs["bins"], tabs["hap"], normal_bins=tabs["normal"],
                                   cfg=Config(genome="mini", **V020), sex="XX")
    d = Path(__file__).resolve().parent / "data"
    ref_calls = io.read_table(d / "v020_mini_calls.tsv")
    ref_sol = io.read_table(d / "v020_mini_solutions.tsv")
    calls = out.calls[ref_calls.columns].reset_index(drop=True)
    pd.testing.assert_frame_equal(calls, ref_calls, check_dtype=False, rtol=1e-9, atol=1e-12)
    pd.testing.assert_frame_equal(out.solutions[ref_sol.columns].reset_index(drop=True), ref_sol,
                                  check_dtype=False, rtol=1e-9, atol=1e-12)
    assert "covariates" not in out.info["normalisation"] and "sigma_wave" not in out.noise


def test_wave_lag_pairs_inside_segments():
    """Copy-number steps leak into the lag estimate over whole chromosomes; pairs inside
    one segment do not see them (Config.wave_lag_pairs)."""
    g = S.genome("mini")
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 25_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr2", 10_000_000, 40_000_000, cn_a1=1, cn_b1=1, frac1=0.7, cn_a2=2, cn_b2=1,
                        frac2=0.3)
    prof = S.with_event(prof, "chr3", 30_000_000, 50_000_000, cn_a1=3, cn_b1=1)
    res = S.simulate(prof, g, seed=2, purity=0.7, normal_depth=30.0, tumour_only=False)
    b, noise, segs = _norm_seg(res, Config(genome="mini"))
    chrom = nz.estimate_waves(b, segs, noise, "chromosome")
    seg = nz.estimate_waves(b, segs, noise, "segment")
    print(chrom, seg)
    assert chrom["sigma_wave_lag_chromosome"] == seg["sigma_wave_lag_chromosome"]
    assert chrom["sigma_wave_lag"] == chrom["sigma_wave_lag_chromosome"] > 0.015
    assert seg["sigma_wave_lag"] == seg["sigma_wave_lag_segment"] < 0.01
    with pytest.raises(ValueError):
        nz.estimate_waves(b, segs, noise, "arm")

