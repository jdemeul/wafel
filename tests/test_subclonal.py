"""Tests of wafel.subclonal: calibration, power, accuracy, special cases and merging.

All tests call at the true purity/psi so that the caller is tested in isolation from
the purity/ploidy fit (tests/test_fit.py covers the combination).
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from wafel import lik, subclonal
from wafel.schema import CALL_COLUMNS, SEGMENT_COLUMNS, Config

from _synth import SegSpec, as_spec, synth_genome, synth_realistic

RHO, PSI = 0.7, 2.0
MB = 1_000_000


def _flags(calls: pd.DataFrame) -> pd.Series:
    return calls["flags"]


def _background(n: int = 10) -> list[SegSpec]:
    """Clonal diploid / LOH segments on other chromosomes (realistic median tag_frac)."""
    st = [(1, 1), (2, 1), (1, 0)]
    return [SegSpec(30 * MB, [st[k % 3]], [1.0], chrom=f"bg{k}") for k in range(n)]


def _pairs_equal(row, s1, s2) -> bool:
    got = {(row.n_maj1, row.n_min1), (row.n_maj2, row.n_min2)}
    return got == {tuple(map(float, s1)), tuple(map(float, s2))}


# --------------------------------------------------------------------------- #
# likelihood plumbing
# --------------------------------------------------------------------------- #
def test_spline_matches_exact_likelihood():
    rng = np.random.default_rng(0)
    for b_true, L in [(0.62, 100 * MB), (0.97, 20 * MB), (0.5, 250 * MB)]:
        spec = [SegSpec(L, [(2, 1) if b_true < 0.9 else (2, 0)], [1.0])]
        seg, pcs, noise, _ = synth_genome(rng, 0.95 if b_true > 0.9 else 0.5, 2.0, spec)
        a = pcs["n_h1"].to_numpy()
        n = a + pcs["n_h2"].to_numpy()
        curve = subclonal.BafCurve.from_pieces(a, n, noise["rho_bb"], 0.005)  # phi_b = 1
        b = np.sort(np.r_[rng.uniform(0.5, 1.0, 200), curve.b_hat + rng.normal(0, 0.003, 50).clip(-0.4, 0.4)])
        b = b.clip(0.5, 1.0)
        exact = lik.segment_baf_loglik(a, n, b, noise["rho_bb"], 0.005)
        near = exact > exact.max() - 50  # the region that matters for tests and intervals
        assert np.max(np.abs(curve(b[near]) - exact[near])) < 0.02
        assert curve.ll_hat >= exact.max() - 1e-3


def test_benjamini_hochberg():
    p = np.array([0.01, 0.04, np.nan, 0.03, 0.5])
    q = subclonal.benjamini_hochberg(p)  # m = 4: 0.01*4/1, min(0.03*4/2, 0.04*4/3), ...
    assert np.isnan(q[2])
    assert np.allclose(q[[0, 1, 3, 4]], [0.04, 0.16 / 3, 0.16 / 3, 0.5])


# --------------------------------------------------------------------------- #
# calibration on clonal genomes
# --------------------------------------------------------------------------- #
def test_calibration_clonal_genomes():
    """Clonal genomes: the fraction of segments called subclonal is <= FDR (in fact ~0)."""
    n_sub = n_tot = n_state_ok = 0
    for seed in range(4):
        rng = np.random.default_rng(100 + seed)
        seg, pcs, noise, truth = synth_realistic(rng, 0.65, n_segments=200, wgd=seed % 2 == 1)
        calls, _, _ = subclonal.call_subclones(seg, pcs, 0.65, truth.attrs["psi"], noise)
        n_sub += int((calls["call"] == "subclonal").sum())
        n_tot += len(calls)
        # every merged call must agree with the truth of its first constituent
        m = calls.merge(truth, on="segment_id", suffixes=("", "_t"))
        n_state_ok += int(((m.n_maj1 == m.n_maj1_t) & (m.n_min1 == m.n_min1_t)).sum())
    print(f"clonal genomes: {n_sub}/{n_tot} segments called subclonal; "
          f"{n_state_ok}/{n_tot} with the true clonal state")
    assert n_tot > 600
    assert n_sub / n_tot <= Config().fdr
    assert n_state_ok / n_tot >= 0.98


# --------------------------------------------------------------------------- #
# power and accuracy
# --------------------------------------------------------------------------- #
SCENARIOS = [
    ("gain_major", (1, 1), (2, 1)),
    ("loss_minor", (1, 1), (1, 0)),
    ("cnloh", (1, 1), (2, 0)),
]
EQUIVALENT_AT_HALF = {"cnloh": ((1, 0), (2, 1))}
"""At tau = 0.5, 50% (1,1) + 50% (2,0) has exactly the mean copy numbers of 50% (1,0)
+ 50% (2,1): the two pairs are indistinguishable from any bulk data."""


@pytest.fixture(scope="module")
def power_calls():
    rng = np.random.default_rng(7)
    spec, keys = [], []
    for name, s1, s2 in SCENARIOS:
        for tau in (0.3, 0.5):
            for rep in range(20):
                spec.append(SegSpec(20 * MB, [s1, s2], [1.0 - tau, tau], chrom=f"{name}_{tau}_{rep}"))
                keys.append((name, tau))
    seg, pcs, noise, truth = synth_genome(rng, RHO, PSI, spec + _background())
    calls, _, alts = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    return calls, alts, truth, keys


@pytest.mark.parametrize("name,s1,s2", SCENARIOS)
@pytest.mark.parametrize("tau", [0.3, 0.5])
def test_power_and_accuracy(power_calls, name, s1, s2, tau):
    """20 replicates of 20 Mb per scenario at purity 0.7: called, right pair, interval."""
    called, right, cover = _scenario_stats(power_calls[0], name, s1, s2, tau)
    assert called >= 0.9
    assert right.mean() >= 0.9
    assert cover[right].mean() >= 0.8  # pooled over scenarios >= 0.9: see below


def test_interval_coverage_pooled(power_calls):
    covs = []
    for name, s1, s2 in SCENARIOS:
        for tau in (0.3, 0.5):
            _, right, cover = _scenario_stats(power_calls[0], name, s1, s2, tau)
            covs.append(cover[right])
    pooled = np.concatenate(covs).mean()
    print(f"pooled 95% interval coverage over {sum(len(c) for c in covs)} segments: {pooled:.3f}")
    assert pooled >= 0.9


def _scenario_stats(calls, name, s1, s2, tau):
    sel = calls[calls["chrom"].str.startswith(f"{name}_{tau}_")]
    assert len(sel) == 20
    called = (sel["call"] == "subclonal").mean()
    alt = EQUIVALENT_AT_HALF.get(name) if tau == 0.5 else None
    right = np.array([_pairs_equal(r, s1, s2) or (alt is not None and _pairs_equal(r, *alt))
                      for r in sel.itertuples()])
    truth_frac1 = 1.0 - tau if tau < 0.5 else 0.5
    cover = ((sel["frac1_lo"] <= truth_frac1) & (truth_frac1 <= sel["frac1_hi"])).to_numpy()
    print(f"{name} tau={tau}: called {called:.2f}, right pair {right.mean():.2f}, "
          f"interval covers {cover[right].mean():.2f}, mean frac1 {sel['frac1'].mean():.3f}")
    if alt is not None:  # the indistinguishable pair is reported, not hidden
        assert _flags(sel).str.contains("ambiguous_pair").mean() >= 0.5
    return called, right, cover


def test_alternatives_table(power_calls):
    _, alts, _, _ = power_calls
    assert list(alts.columns) == subclonal.ALT_COLUMNS
    assert alts["n_tot1"].notna().all() and alts["n_tot2"].notna().all()
    assert len(alts) > 0
    assert (alts["rank"] >= 2).all()
    assert np.allclose(alts["frac1"] + alts["frac2"], 1.0)


def test_small_low_fraction_depends_on_the_clonal_rule():
    """2 Mb at tau 0.1 shifts b by ~0.018. Under the old "interval" rule (significantly
    beyond the 0.01 margin) such segments are not called; under Battenberg's rule (the
    default: significant against the clonal state and the estimate at least 0.01 away)
    a good part of them is. These segments ARE subclonal, so calling them is right."""
    rng = np.random.default_rng(8)
    spec = [SegSpec(2 * MB, [(1, 1), s2], [0.9, 0.1], chrom=f"s{k}_{r}")
            for k, s2 in enumerate([(2, 1), (1, 0)]) for r in range(40)]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec + _background())
    fracs = {}
    for rule in ("interval", "min_deviation"):
        # Benjamini-Hochberg only, so that the two rules are compared like for like
        cfg = replace(Config(), clonal_rule=rule, clonal_multiplicity="bh")
        calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise, cfg)
        small = calls[calls["chrom"].str.startswith("s")]
        fracs[rule] = (small["call"] == "subclonal").mean()
        other = calls[~calls["chrom"].str.startswith("s")]
        assert (other["call"] == "subclonal").sum() == 0      # the clonal background stays clonal
    print(f"2 Mb, tau 0.1 called subclonal: {fracs}")
    assert fracs["interval"] <= 0.05
    assert fracs["min_deviation"] >= 0.25
    assert Config().clonal_rule == "min_deviation"


def test_unknown_clonal_rule_raises():
    rng = np.random.default_rng(9)
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, _background())
    with pytest.raises(ValueError, match="clonal_rule"):
        subclonal.call_subclones(seg, pcs, RHO, PSI, noise, replace(Config(), clonal_rule="nope"))


def test_look_elsewhere_factor():
    """clonal_multiplicity "scan_bh" (the default) multiplies each p-value by tested
    length / segment length before Benjamini-Hochberg: a short segment needs more
    evidence than a long one with the same p-value, q-values never fall below those of
    plain "bh", and scan_genome_length replaces the tested length."""
    rng = np.random.default_rng(10)
    spec = [SegSpec(2 * MB, [(1, 1), (2, 1)], [0.85, 0.15], chrom="short"),
            SegSpec(40 * MB, [(1, 1), (2, 1)], [0.85, 0.15], chrom="long")]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec + _background())
    cfg = Config()
    assert cfg.clonal_multiplicity == "scan_bh" and cfg.scan_genome_length is None
    prep = subclonal.prepare(seg, pcs, noise, cfg)
    ct = {m: subclonal.clonal_test(prep, RHO, PSI, replace(cfg, clonal_multiplicity=m))
          for m in ("bh", "scan_bh", "scan")}
    ok = ct["bh"].in_test
    length = (prep.seg["end"] - prep.seg["start"]).to_numpy(float)
    total = length[ok].sum()
    p = ct["bh"].p
    np.testing.assert_allclose(ct["scan"].q[ok], np.minimum(1.0, p[ok] * total / length[ok]))
    assert np.all(ct["scan_bh"].q[ok] >= ct["bh"].q[ok] - 1e-15)
    assert np.all(ct["scan_bh"].q[ok] >= ct["scan"].q[ok] - 1e-15)
    wide = subclonal.clonal_test(prep, RHO, PSI, replace(cfg, clonal_multiplicity="scan",
                                                         scan_genome_length=10 * total))
    np.testing.assert_allclose(wide.q[ok], np.minimum(1.0, p[ok] * 10 * total / length[ok]))
    with pytest.raises(ValueError, match="clonal_multiplicity"):
        subclonal.clonal_test(prep, RHO, PSI, replace(cfg, clonal_multiplicity="nope"))


def test_look_elsewhere_spares_long_events_and_drops_short_weak_ones():
    """40 x 2 Mb and 10 x 40 Mb segments of (1,1) with 10% (2,1). Without the look-elsewhere
    factor a good part of the short ones is called; with it (the default) few are, while
    the long ones are still called."""
    rng = np.random.default_rng(11)
    spec = ([SegSpec(2 * MB, [(1, 1), (2, 1)], [0.9, 0.1], chrom=f"s{r}") for r in range(40)]
            + [SegSpec(40 * MB, [(1, 1), (2, 1)], [0.9, 0.1], chrom=f"l{r}") for r in range(10)])
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec + _background())
    frac = {}
    for m in ("bh", "scan_bh"):
        calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise, replace(Config(), clonal_multiplicity=m))
        sub = calls["call"] == "subclonal"
        frac[m] = (sub[calls["chrom"].str.startswith("s")].mean(), sub[calls["chrom"].str.startswith("l")].mean())
        assert sub[~calls["chrom"].str.match(r"[sl]\d")].sum() == 0      # the clonal background stays clonal
    print(f"called subclonal (2 Mb, 40 Mb): {frac}")
    assert frac["scan_bh"][0] <= frac["bh"][0]
    assert frac["scan_bh"][0] <= 0.5 * max(frac["bh"][0], 0.1)
    assert frac["scan_bh"][1] >= 0.8


def test_three_populations_flagged_complex():
    """(1,1) 40%, (2,1) 40%, (1,0) 20%: mean copy numbers (1.4, 0.8) lie on no line
    between two neighbouring states; the best pair is reported with flag ``complex``."""
    rng = np.random.default_rng(9)
    spec = [SegSpec(20 * MB, [(1, 1), (2, 1), (1, 0)], [0.4, 0.4, 0.2], chrom=f"t{r}") for r in range(10)]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec + _background())
    calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    tri = calls[calls["chrom"].str.startswith("t")]
    print("three populations: calls", tri["call"].value_counts().to_dict(),
          "complex", _flags(tri).str.contains("complex").mean())
    assert (tri["call"] == "subclonal").all()
    assert _flags(tri).str.contains("complex").all()


# --------------------------------------------------------------------------- #
# special cases
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def special_calls():
    rng = np.random.default_rng(10)
    spec = _background() + [
        SegSpec(20 * MB, [(1, 1), (2, 2)], [0.5, 0.5], chrom="bal"),           # balanced diagonal
        SegSpec(20 * MB, [(1, 0)], [1.0], chrom="chrX", phased=False, normal_cn=1),     # male X
        SegSpec(20 * MB, [(2, 0)], [1.0], chrom="desert", tag_frac=0.003),     # het desert (phased!)
        SegSpec(10 * MB, [(10, 0)], [1.0], chrom="ampdesert", tag_frac=0.003),  # amplified desert
        SegSpec(5 * MB, [(10, 5)], [1.0], chrom="amp"),                        # high copy number
        SegSpec(20_000, [(2, 1)], [1.0], chrom="tiny"),                        # too little data
    ]
    seg, pcs, noise, truth = synth_genome(rng, RHO, PSI, spec)
    calls, pcs2, alts = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    roh, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise, Config(het_source="normal"))
    return (calls.set_index("chrom", drop=False), seg.set_index("chrom", drop=False),
            roh.set_index("chrom", drop=False))


def test_balanced_diagonal_mixture(special_calls):
    c = special_calls[0].loc["bal"]
    assert "balanced" in c["flags"]
    assert c["call"] == "subclonal"
    assert {(c.n_maj1, c.n_min1), (c.n_maj2, c.n_min2)} == {(1.0, 1.0), (2.0, 2.0)}
    assert c["frac1_lo"] <= 0.5 <= c["frac1_hi"]


def test_unphased_total_only():
    """No haplotagging at all (e.g. no heterozygous calls): every segment is total-only.

    (On a genome that is otherwise phased, an autosomal segment without tags is a
    het desert instead; see test_het_desert.)
    """
    rng = np.random.default_rng(13)
    spec = [SegSpec(30 * MB, [s], [1.0], chrom=f"bg{k}", phased=False)
            for k, s in enumerate([(1, 1), (2, 1), (1, 0), (2, 2)])]
    spec += [SegSpec(20 * MB, [(2, 1)], [1.0], chrom="unph", phased=False),
             SegSpec(20 * MB, [(1, 1), (2, 1)], [0.5, 0.5], chrom="unphsub", phased=False)]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec)
    calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    calls = calls.set_index("chrom", drop=False)
    assert _flags(calls).str.contains("total_only").all()
    assert not _flags(calls).str.contains("het_desert").any()
    c = calls.loc["unph"]
    assert c["call"] == "clonal" and c["n_tot1"] == 3 and np.isnan(c["n_maj1"]) and np.isnan(c["n_min1"])
    assert "unphased" in c["flags"] and "total_only" in c["flags"]
    s = calls.loc["unphsub"]
    assert s["call"] == "subclonal"
    assert {s.n_tot1, s.n_tot2} == {2.0, 3.0}
    assert np.isnan([s.n_maj1, s.n_min1, s.n_maj2, s.n_min2]).all()
    assert s["frac1_lo"] <= 0.5 <= s["frac1_hi"]


def test_male_x_hemizygous(special_calls):
    c = special_calls[0].loc["chrX"]
    assert c["normal_cn"] == 1
    assert c["call"] == "clonal" and c["n_tot1"] == 1 and c["n_maj1"] == 1 and c["n_min1"] == 0
    assert "hemizygous" in c["flags"] and "total_only" not in c["flags"]


def test_het_desert_tumour_only(special_calls):
    """Hets called in the tumour: a desert is LOH when the callable-minor bound at this
    purity is below one copy; an amplified desert (10 copies) is total-only."""
    calls, seg, _ = special_calls
    assert bool(seg.loc["desert", "phased"]) and bool(seg.loc["desert", "desert"])
    c = calls.loc["desert"]
    assert "het_desert" in c["flags"] and "total_only" not in c["flags"]
    assert c["n_maj1"] == 2 and c["n_min1"] == 0 and c["n_min"] == 0 and c["n_tot1"] == 2
    assert float(subclonal.desert_minor_bound(2, RHO, Config())) < 1
    amp = calls.loc["ampdesert"]
    assert float(subclonal.desert_minor_bound(10, RHO, Config())) >= 1
    assert "het_desert" in amp["flags"] and "total_only" in amp["flags"]
    assert amp["n_tot1"] == 10 and np.isnan(amp["n_maj1"]) and np.isnan(amp["n_min1"])


def test_het_desert_normal_is_roh(special_calls):
    """Hets called in the normal: a desert is germline ROH, alleles unknown."""
    roh = special_calls[2]
    for name, tot in (("desert", 2), ("ampdesert", 10)):
        c = roh.loc[name]
        assert "roh" in c["flags"] and "total_only" in c["flags"] and "het_desert" not in c["flags"]
        assert c["n_tot1"] == tot and np.isnan(c["n_maj1"]) and np.isnan(c["n_min1"])


def test_high_cn(special_calls):
    c = special_calls[0].loc["amp"]
    assert "high_cn" in c["flags"] and "total_only" in c["flags"] and c["call"] == "clonal"
    assert c["n_tot1"] == 15 and np.isnan(c["n_maj1"]) and np.isnan(c["n_min1"])
    assert np.isnan(c["p_clonal"])


def test_low_conf(special_calls):
    c = special_calls[0].loc["tiny"]
    assert "low_conf" in c["flags"] and c["call"] == "clonal"
    assert np.isnan(c["q_clonal"])


def test_output_columns(special_calls):
    calls = special_calls[0]
    assert list(calls.columns) == SEGMENT_COLUMNS + CALL_COLUMNS
    clonal = calls[calls["call"] == "clonal"]
    assert (clonal["frac1"] == 1).all() and (clonal["frac2"] == 0).all() and clonal["n_maj2"].isna().all()
    assert calls["n_tot1"].notna().all() and clonal["n_tot2"].isna().all()
    sub = calls[calls["call"] == "subclonal"]
    assert sub["n_tot2"].notna().all()


# --------------------------------------------------------------------------- #
# merging
# --------------------------------------------------------------------------- #
def test_merge_identical_neighbours():
    rng = np.random.default_rng(11)
    spec = _background() + [as_spec((15 * MB, (2, 1))), as_spec((10 * MB, (2, 1))), as_spec((20 * MB, (1, 1)))]
    for s in spec[-3:]:
        s.chrom = "m"
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec)
    calls, pcs2, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    m = calls[calls["chrom"] == "m"]
    assert len(m) == 2
    first = m.iloc[0]
    orig = seg[seg["chrom"] == "m"]
    assert first["start"] == orig["start"].iloc[0] and first["end"] == orig["end"].iloc[1]
    assert first["n_bins"] == orig["n_bins"].iloc[:2].sum()
    assert first["n_tagged"] == orig["n_tagged"].iloc[:2].sum()
    assert (first["n_maj1"], first["n_min1"]) == (2.0, 1.0)
    # pieces: re-keyed to existing ids, counts conserved, merged segment owns both sets
    assert pcs2["segment_id"].isin(calls["segment_id"]).all()
    assert (pcs2["n_h1"] + pcs2["n_h2"]).sum() == pytest.approx((pcs["n_h1"] + pcs["n_h2"]).sum())
    own = pcs2[pcs2["segment_id"] == first["segment_id"]]
    assert len(own) == first["n_pieces"] == orig["n_pieces"].iloc[:2].sum()
    # merged b was re-estimated with lik.baf_mle and is close to the (2,1) expectation
    assert first["b"] == pytest.approx(float(lik.major_fraction(2, 1, RHO)), abs=0.01)
    assert first["se_r"] == pytest.approx(float(lik.depth_se(first["r"], first["n_reads"], noise["kappa"])))


def test_invalid_inputs():
    rng = np.random.default_rng(12)
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, _background(3))
    with pytest.raises(ValueError):
        subclonal.call_subclones(seg.drop(columns="se_r"), pcs, RHO, PSI, noise)
    bad = pcs.copy()
    bad.loc[0, "segment_id"] = 999
    with pytest.raises(ValueError):
        subclonal.call_subclones(seg, bad, RHO, PSI, noise)
    with pytest.raises(ValueError):
        subclonal.call_subclones(seg, pcs, 1.5, PSI, noise)


def test_tiny_fraction_reported_clonal_with_margin_flag():
    """A long cnLOH subclone in 4% of cells at purity 0.95 shifts b by ~0.019, beyond
    the 0.01 margin, so the clonal model is rejected; the fitted fraction is below
    tau_min, so the dominant state is reported clonal with flag ``margin``."""
    rng = np.random.default_rng(14)
    spec = [SegSpec(150 * MB, [(1, 1), (2, 0)], [0.96, 0.04], chrom=f"g{r}") for r in range(6)]
    seg, pcs, noise, _ = synth_genome(rng, 0.95, PSI, spec + _background())
    calls, _, _ = subclonal.call_subclones(seg, pcs, 0.95, PSI, noise)
    g = calls[calls["chrom"].str.startswith("g")]
    print("4% cnLOH:", g["call"].value_counts().to_dict(), _flags(g).value_counts().to_dict())
    flagged = _flags(g).str.contains("margin")
    assert flagged.sum() >= 4
    assert (g.loc[flagged, "call"] == "clonal").all()
    assert (g.loc[flagged, "n_maj1"] == 1).all() and (g.loc[flagged, "n_min1"] == 1).all()
    assert (g.loc[flagged, "q_clonal"] <= Config().fdr).all()


def test_pairs_not_restricted_by_balanced_flag():
    """A (1,1)+(2,1) segment misclassified as balanced (p_balanced forced high) is still
    fitted with all one-step pairs: it must not come out as (1,1)+(2,2)."""
    rng = np.random.default_rng(15)
    spec = _background() + [SegSpec(20 * MB, [(1, 1), (2, 1)], [0.7, 0.3], chrom="weak")]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec)
    seg.loc[seg["chrom"] == "weak", "p_balanced"] = 0.5
    calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    c = calls.set_index("chrom").loc["weak"]
    assert "balanced" in c["flags"] and c["call"] == "subclonal"
    assert {(c.n_maj1, c.n_min1), (c.n_maj2, c.n_min2)} == {(1.0, 1.0), (2.0, 1.0)}


def test_no_merge_across_large_gap():
    """Identical clonal neighbours separated by more than cfg.max_gap (a centromere) stay
    two segments; without the gap they merge."""
    rng = np.random.default_rng(16)
    spec = _background() + [SegSpec(15 * MB, [(2, 1)], [1.0], chrom="g"),
                            SegSpec(15 * MB, [(2, 1)], [1.0], chrom="g")]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec)
    second = seg.index[seg["chrom"] == "g"][1]
    sid = seg.loc[second, "segment_id"]
    shift = 3 * MB
    seg.loc[second, ["start", "end"]] += shift
    pcs.loc[pcs["segment_id"] == sid, ["start", "end"]] += shift
    calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    assert (calls["chrom"] == "g").sum() == 2
    seg.loc[second, ["start", "end"]] -= shift
    pcs.loc[pcs["segment_id"] == sid, ["start", "end"]] -= shift
    calls, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    assert (calls["chrom"] == "g").sum() == 1


def test_merge_rejoins_split_phase_set():
    """A phase set split by an old boundary is re-joined when both pieces confidently
    agree on orientation; tagged molecules are conserved."""
    rng = np.random.default_rng(17)
    spec = _background() + [SegSpec(10 * MB, [(2, 1)], [1.0], chrom="j"),
                            SegSpec(10 * MB, [(2, 1)], [1.0], chrom="j")]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec)
    ids = seg.loc[seg["chrom"] == "j", "segment_id"].tolist()
    tot = pcs["n_h1"] + pcs["n_h2"]  # use well-supported pieces: tiny ones are never confident
    last = tot[pcs["segment_id"] == ids[0]].idxmax()
    first = tot[pcs["segment_id"] == ids[1]].idxmax()
    pcs.loc[first, "ps"] = pcs.loc[last, "ps"]
    if (pcs.loc[last, "n_h1"] > pcs.loc[last, "n_h2"]) != (pcs.loc[first, "n_h1"] > pcs.loc[first, "n_h2"]):
        h1, h2 = pcs.at[first, "n_h1"], pcs.at[first, "n_h2"]
        pcs.at[first, "n_h1"], pcs.at[first, "n_h2"] = h2, h1
    n_before = int((pcs["segment_id"].isin(ids)).sum())
    calls, pcs2, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    merged = calls[calls["chrom"] == "j"]
    assert len(merged) == 1
    own = pcs2[pcs2["segment_id"] == merged["segment_id"].iloc[0]]
    assert len(own) == n_before - 1 == merged["n_pieces"].iloc[0]
    assert (own["n_h1"] + own["n_h2"]).sum() == pytest.approx(
        (pcs.loc[pcs["segment_id"].isin(ids), "n_h1"] + pcs.loc[pcs["segment_id"].isin(ids), "n_h2"]).sum())


def test_effective_counts_widen_intervals():
    """noise['phi_b'] > 1 divides the counts: same fraction, wider interval."""
    rng = np.random.default_rng(18)
    spec = _background() + [SegSpec(20 * MB, [(1, 1), (2, 1)], [0.7, 0.3], chrom="e")]
    seg, pcs, noise, _ = synth_genome(rng, RHO, PSI, spec)
    c1, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, noise)
    c4, _, _ = subclonal.call_subclones(seg, pcs, RHO, PSI, {**noise, "phi_b": 4.0})
    w1 = c1.set_index("chrom").loc["e"]
    w4 = c4.set_index("chrom").loc["e"]
    # depth information is unaffected by phi_b, so the interval widens by less than 2x
    assert w4["frac1_hi"] - w4["frac1_lo"] > 1.15 * (w1["frac1_hi"] - w1["frac1_lo"])
    with pytest.raises(ValueError):
        subclonal.call_subclones(seg, pcs, RHO, PSI, {"kappa": 1.2, "rho_bb": 1e-4})
