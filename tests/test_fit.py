"""Tests of wafel.fit: purity/ploidy recovery, flags, manual overrides, speed."""
from __future__ import annotations

import time
from dataclasses import replace

import numpy as np
import pytest

from wafel import fit, subclonal
from wafel.schema import CALL_COLUMNS, SEGMENT_COLUMNS, SOLUTION_COLUMNS, Config

import _synth
from _synth import SegSpec, _neighbour, realistic_spec, synth_genome, synth_realistic

RECOVERY = {
    "near_diploid_0.7": dict(purity=0.7),
    "low_purity_0.25": dict(purity=0.25),
    "high_purity_0.95": dict(purity=0.95),
    "wgd_0.6": dict(purity=0.6, wgd=True),
    "subclonal25_0.7": dict(purity=0.7, frac_subclonal=0.25, tau=0.3),
}


@pytest.fixture(scope="module", params=list(RECOVERY), ids=list(RECOVERY))
def recovered(request):
    kw = dict(RECOVERY[request.param])
    purity = kw.pop("purity")
    rng = np.random.default_rng(1000 + list(RECOVERY).index(request.param))
    seg, pcs, noise, truth = synth_realistic(rng, purity, n_segments=200, **kw)
    res = fit.fit_and_call(seg, pcs, noise)
    return request.param, purity, truth, res


def test_purity_psi_recovery(recovered):
    name, purity, truth, res = recovered
    psi = truth.attrs["psi"]
    print(f"{name}: purity {res.rho:.3f} (true {purity}), psi {res.psi:.3f} (true {psi:.3f}), "
          f"ploidy {res.ploidy:.3f}, flags {res.flags}")
    assert abs(res.rho - purity) <= 0.02
    assert abs(res.psi - psi) <= 0.1
    assert abs(res.ploidy - psi) <= 0.1  # psi of the simulation is the true mean ploidy


def test_result_tables(recovered):
    name, purity, truth, res = recovered
    assert list(res.solutions.columns) == SOLUTION_COLUMNS
    assert res.solutions["rank"].tolist() == list(range(1, len(res.solutions) + 1))
    assert res.solutions["purity"].iloc[0] == pytest.approx(res.rho)
    assert list(res.calls.columns) == SEGMENT_COLUMNS + CALL_COLUMNS
    assert res.distance.shape == (len(res.psi_axis), len(res.rho_axis))
    assert res.pieces["segment_id"].isin(res.calls["segment_id"]).all()
    if name == "wgd_0.6":
        odd = ((truth["n_maj1"] + truth["n_min1"]) % 2 == 1).mean()
        assert odd > 0.1
        assert bool(res.solutions["wgd"].iloc[0])
    if name == "subclonal25_0.7":
        frac = res.solutions["frac_subclonal"].iloc[0]
        print(f"subclonal genome fraction called {frac:.3f} (true about 0.25)")
        assert 0.2 <= frac <= 0.3
    else:
        assert res.solutions["frac_subclonal"].iloc[0] <= 0.01


def test_grid_search_api():
    rng = np.random.default_rng(5)
    seg, pcs, noise, truth = synth_realistic(rng, 0.5, n_segments=120)
    cand, d, rho_axis, psi_axis = fit.grid_search(seg, Config())
    assert d.shape == (len(psi_axis), len(rho_axis))
    assert rho_axis[0] == pytest.approx(0.05) and rho_axis[-1] == pytest.approx(1.0)
    assert psi_axis[0] == pytest.approx(0.6) and psi_axis[-1] == pytest.approx(6.0)
    assert set(cand.columns) <= set(SOLUTION_COLUMNS)
    assert (cand["goodness_of_fit"] >= 80).all() and cand["flags"].iloc[0] == ""
    assert abs(cand["purity"].iloc[0] - 0.5) <= 0.02
    assert np.all(np.diff(cand["distance"]) >= 0)


def test_refine_removes_subclonal_pull():
    """Started off the truth, refinement on clonal segments returns to it."""
    rng = np.random.default_rng(6)
    seg, pcs, noise, truth = synth_realistic(rng, 0.7, n_segments=200, frac_subclonal=0.3, tau=0.3)
    psi = truth.attrs["psi"]
    rho1, psi1 = fit.refine(seg, pcs, 0.72, psi + 0.1, noise, Config())
    print(f"refine from (0.72, {psi + 0.1:.3f}) -> ({rho1:.4f}, {psi1:.4f}); truth (0.7, {psi:.4f})")
    assert abs(rho1 - 0.7) <= 0.005 and abs(psi1 - psi) <= 0.02


def test_nonaberrant():
    rng = np.random.default_rng(7)
    spec = [SegSpec(100_000_000, [(1, 1)], [1.0], chrom=f"chr{k}") for k in range(1, 11)]
    seg, pcs, noise, _ = synth_genome(rng, 0.6, 2.0, spec)
    res = fit.fit_and_call(seg, pcs, noise)
    assert "nonaberrant" in res.flags and np.isnan(res.rho) and res.ploidy == 2
    assert (res.calls["call"] == "clonal").all()
    assert (res.calls["n_maj1"] == 1).all() and (res.calls["n_min1"] == 1).all()
    assert list(res.solutions.columns) == SOLUTION_COLUMNS
    # a supplied purity is honoured
    res2 = fit.fit_and_call(seg, pcs, noise, purity=0.6)
    assert res2.rho == 0.6 and "nonaberrant" in res2.flags and "manual" in res2.flags
    assert (res2.calls["n_maj1"] == 1).all() and (res2.calls["call"] == "clonal").all()


@pytest.fixture(scope="module")
def genome_for_manual():
    rng = np.random.default_rng(8)
    return synth_realistic(rng, 0.55, n_segments=150)


def test_manual_purity_and_ploidy(genome_for_manual):
    seg, pcs, noise, truth = genome_for_manual
    target = truth.attrs["psi"]
    res = fit.fit_and_call(seg, pcs, noise, purity=0.55, ploidy=target)
    print(f"manual: target ploidy {target:.3f}, called {res.ploidy:.3f}, psi {res.psi:.3f}")
    assert res.rho == 0.55 and "manual" in res.flags
    assert abs(res.ploidy - target) <= 0.05
    # a deliberately wrong override is applied, not second-guessed
    res2 = fit.fit_and_call(seg, pcs, noise, purity=0.8, ploidy=3.0)
    assert res2.rho == 0.8 and abs(res2.ploidy - 3.0) <= 0.3 and "manual" in res2.flags


def test_manual_purity_only_and_ploidy_only(genome_for_manual):
    seg, pcs, noise, truth = genome_for_manual
    psi = truth.attrs["psi"]
    r1 = fit.fit_and_call(seg, pcs, noise, purity=0.55)
    assert r1.rho == 0.55 and abs(r1.psi - psi) <= 0.1
    r2 = fit.fit_and_call(seg, pcs, noise, ploidy=psi)
    assert abs(r2.rho - 0.55) <= 0.02 and abs(r2.ploidy - psi) <= 0.1
    with pytest.raises(ValueError):
        fit.fit_and_call(seg, pcs, noise, purity=1.5)


def test_wgd_versus_half_subclonal_is_reported():
    """40% of the genome at a 50% subclone: identical to a doubled clonal genome with
    odd states. Whichever interpretation wins, the other must be flagged."""
    rng = np.random.default_rng(9)
    seg, pcs, noise, truth = synth_realistic(rng, 0.7, n_segments=200, frac_subclonal=0.4, tau=0.5)
    res = fit.fit_and_call(seg, pcs, noise)
    print(f"50% subclone: chose purity {res.rho:.3f}, ploidy {res.ploidy:.2f}, flags {res.flags}")
    print(res.solutions[["rank", "purity", "ploidy", "distance", "frac_subclonal", "wgd", "flags"]].round(3))
    assert "alt_lower_ploidy_subclonal" in res.flags  # doubled wins; halved leaves 60% clonal
    sols = res.solutions
    truth_like = sols[(sols["purity"] - 0.7).abs() <= 0.02]
    assert len(truth_like) >= 1  # the true (subclonal) interpretation is listed


def test_ambiguous_without_loh_at_low_purity():
    """Below purity 0.5, adding one copy of each allele at purity rho / (1 - rho) fits
    exactly as well; without any LOH or deletion nothing breaks the tie."""
    rng = np.random.default_rng(10)
    states = [(1, 1), (2, 1), (2, 2), (3, 1)]
    spec = [SegSpec(60_000_000, [states[k % 4]], [1.0], chrom=f"chr{k}") for k in range(30)]
    seg, pcs, noise, _ = synth_genome(rng, 0.3, None, spec)
    res = fit.fit_and_call(seg, pcs, noise)
    print(res.solutions[["rank", "purity", "ploidy", "distance", "flags"]].round(4))
    assert "ambiguous" in res.flags
    purities = res.solutions["purity"].to_numpy()
    assert np.any(np.abs(purities - 0.3) <= 0.02) and np.any(np.abs(purities - 0.3 / 0.7) <= 0.02)


def test_speed_400_segments():
    rng = np.random.default_rng(11)
    seg, pcs, noise, truth = synth_realistic(rng, 0.6, n_segments=400, frac_subclonal=0.15, tau=0.3)
    assert len(seg) >= 380
    t0 = time.perf_counter()
    res = fit.fit_and_call(seg, pcs, noise)
    dt = time.perf_counter() - t0
    print(f"{len(seg)} segments, {len(pcs)} pieces: fit_and_call {dt:.1f} s")
    # 0.2.0 took 12 s here and 0.3.0 takes 29 s on the same machine: every candidate
    # solution is called twice (ranked as 0.2.0 did, reported with the allowances), and
    # this genome has 15% of its segments subclonal, each with a two-state fit. On the real
    # COLO829 and HG008 counts the whole fit takes 1.4 and 1.3 times as long as 0.2.0.
    assert dt < 45
    assert abs(res.rho - 0.6) <= 0.02


def _odd_genome(seed: int, purity: float = 0.65, f50: float = 0.03, f25: float = 0.02):
    """Near-diploid genome with ``f50`` of its length in subclones at tau 0.5 and ``f25``
    at tau 0.25. With few 0.25 subclones the doubled solution has the smaller distance
    (the 0.5 subclones become clonal odd states there, the clonal ones stay exact)."""
    rng = np.random.default_rng(seed)
    spec = realistic_spec(rng, n_segments=250, frac_subclonal=f50, tau=0.5)
    total = sum(s.length for s in spec)
    acc = 0
    for i in rng.permutation(len(spec)):
        s = spec[i]
        if acc >= f25 * total:
            break
        if len(s.states) > 1 or s.normal_cn != 2:
            continue
        s.states, s.fracs = [s.states[0], _neighbour(rng, s.states[0])], [0.75, 0.25]
        acc += s.length
    return synth_genome(rng, purity, None, spec)


def test_low_odd_fraction_prefers_halved_solution():
    seg, pcs, noise, truth = _odd_genome(0)
    res = fit.fit_and_call(seg, pcs, noise)
    sols = res.solutions
    print(sols[["rank", "purity", "ploidy", "distance", "frac_subclonal", "flags"]].round(4))
    assert abs(res.rho - 0.65) <= 0.02 and abs(res.ploidy - truth.attrs["psi"]) <= 0.1
    assert "preferred_over_x2" in res.flags
    # its own half-ploidy counterpart calls most of the genome subclonal: no reverse flag
    assert "alt_lower_ploidy_subclonal" not in res.flags
    doubled = sols[(sols["purity"] - 0.65 / 1.35).abs() <= 0.02].iloc[0]
    assert doubled["distance"] < sols["distance"].iloc[0]  # it did win on distance
    assert "demoted" in doubled["flags"]
    odd = float(doubled["flags"].split("odd_frac=")[1].split(";")[0])
    assert odd < Config().min_odd_frac


def test_true_wgd_with_odd_states_stays_wgd():
    rng = np.random.default_rng(21)
    seg, pcs, noise, truth = synth_realistic(rng, 0.6, n_segments=200, wgd=True,
                                             frac_subclonal=0.05, tau=0.3)
    odd = (truth["n_maj1"] % 2 == 1) | (truth["n_min1"] % 2 == 1)
    w = (truth["end"] - truth["start"]).to_numpy(float)
    assert np.sum(w * (odd & ~truth["subclonal"])) / w.sum() >= 0.2
    res = fit.fit_and_call(seg, pcs, noise)
    print(f"WGD: purity {res.rho:.3f}, ploidy {res.ploidy:.2f}, flags {res.flags}")
    assert abs(res.rho - 0.6) <= 0.02 and bool(res.solutions["wgd"].iloc[0])
    assert "preferred_over_x2" not in res.flags and "demoted" not in res.solutions["flags"].iloc[0]


def _x3_genome(seed: int, frac: float, purity: float = 0.7):
    """Near-diploid, loss-heavy genome (ploidy ~1.8, so that x3 stays inside the psi
    range) with ``frac`` of its length (at least; whole segments) at 2/3 (1,1) + 1/3 (1,0)."""
    rng = np.random.default_rng(seed)
    old = _synth.PALETTE
    _synth.PALETTE = {(1, 1): 0.5, (1, 0): 0.3, (2, 1): 0.1, (2, 0): 0.1}
    try:
        spec = realistic_spec(rng, n_segments=200)
    finally:
        _synth.PALETTE = old
    total, acc = sum(s.length for s in spec), 0
    for i in rng.permutation(len(spec)):
        s = spec[i]
        if acc >= frac * total:
            break
        if s.states[0] == (1, 1):
            s.states, s.fracs = [(1, 1), (1, 0)], [2 / 3, 1 / 3]
            acc += s.length
    seg, pcs, noise, truth = synth_genome(rng, purity, None, spec)
    return seg, pcs, noise, truth, acc / total


def test_x3_few_third_subclones_pick_truth():
    """About 4% of the genome at tau = 1/3: the tripled solution (all clonal states
    multiples of 3 except those 4%) has the smaller distance but is demoted."""
    seg, pcs, noise, truth, frac = _x3_genome(0, 0.03)
    res = fit.fit_and_call(seg, pcs, noise)
    print(f"x3, {frac:.3f} of genome at 1/3:")
    print(res.solutions[["rank", "purity", "ploidy", "distance", "frac_subclonal", "flags"]].round(4))
    assert frac < Config().min_odd_frac
    assert abs(res.rho - 0.7) <= 0.02 and abs(res.ploidy - truth.attrs["psi"]) <= 0.1
    assert "preferred_over_x3" in res.flags
    tripled = res.solutions[(res.solutions["purity"] - 0.7 / 1.6).abs() <= 0.02]
    assert len(tripled) == 1 and "demoted" in tripled["flags"].iloc[0]


def test_x3_many_third_subclones_listed_and_flagged():
    """A third of the genome at tau = 1/3 reads equally well as a tripled clonal genome.
    Whichever wins, the true solution is listed and the alternative is flagged."""
    seg, pcs, noise, truth, frac = _x3_genome(0, 0.33)
    res = fit.fit_and_call(seg, pcs, noise)
    print(f"x3, {frac:.3f} of genome at 1/3: chose {res.rho:.3f}/{res.ploidy:.2f}, flags {res.flags}")
    sols = res.solutions
    assert ((sols["purity"] - 0.7).abs() <= 0.02).any()
    if abs(res.rho - 0.7) > 0.02:
        assert "alt_lower_ploidy_subclonal_x3" in res.flags


def test_refine_recovers_from_off_lattice_start():
    """Started where almost no segment passes the clonal test, refinement must not give
    up: it falls back to a robust fit over all segments and returns to the truth."""
    rng = np.random.default_rng(31)
    seg, pcs, noise, truth = synth_realistic(rng, 0.7, n_segments=120, frac_subclonal=0.3, tau=0.3,
                                             depth=60)
    psi = truth.attrs["psi"]
    from wafel import subclonal
    prep = subclonal.prepare(seg, pcs, noise, Config())
    start = (0.71, psi - 0.25)
    ct = subclonal.clonal_test(prep, *start, Config())
    clonal_frac = float(np.sum(prep.n_bins * ~(ct.q <= 0.05)) / prep.n_bins.sum())
    rho1, psi1 = fit.refine(seg, pcs, *start, noise, Config())
    print(f"off-lattice start {start}: {clonal_frac:.3f} of genome clonal; refined to "
          f"({rho1:.4f}, {psi1:.4f}), truth (0.7, {psi:.4f})")
    assert clonal_frac < fit.REFINE_MIN_CLONAL_FRAC
    assert abs(rho1 - 0.7) <= 0.01 and abs(psi1 - psi) <= 0.03


def test_mostly_subclonal_flag():
    rng = np.random.default_rng(32)
    seg, pcs, noise, truth = synth_realistic(rng, 0.7, n_segments=150, frac_subclonal=0.6, tau=0.3)
    res = fit.fit_and_call(seg, pcs, noise)
    print(f"60% subclonal: {res.rho:.3f}/{res.ploidy:.2f}, flags {res.flags}, "
          f"frac_subclonal {res.solutions['frac_subclonal'].iloc[0]:.3f}")
    assert "mostly_subclonal" in res.flags


def test_pure_tumour_only_passes_strict_stage():
    """Purity 1, tumour-only: every LOH region is a het desert (no hets called). Desert
    LOH must count as zero-allele genome, so the strict acceptance stage passes."""
    rng = np.random.default_rng(33)
    spec = realistic_spec(rng, n_segments=150)
    for s in spec:
        if s.states[0][1] == 0 and s.normal_cn == 2:
            s.tag_frac = 0.003
    seg, pcs, noise, truth = synth_genome(rng, 1.0, None, spec)
    assert seg["desert"].sum() > 5
    res = fit.fit_and_call(seg, pcs, noise)
    top = res.solutions.iloc[0]
    print(f"purity 1 tumour-only: {res.rho:.3f}/{res.ploidy:.2f}, flags {top['flags']!r}")
    assert res.rho >= 0.98 and abs(res.ploidy - truth.attrs["psi"]) <= 0.1
    assert not any(f.startswith("relaxed") for f in top["flags"].split(";"))
    des = res.calls[res.calls["flags"].str.contains("het_desert")]
    assert (des["n_min1"] == 0).all()


def _sol(distance, frac_subclonal, ploidy, accepted=True):
    return dict(accepted=accepted, distance=distance, frac_subclonal=frac_subclonal, ploidy=ploidy, flags="")


def test_parsimony_tiebreak():
    a, b, c = _sol(0.0130, 0.087, 2.0), _sol(0.0137, 0.068, 2.1), _sol(0.0200, 0.0, 2.0)
    for mode in ("any", "down"):
        sols = [dict(x) for x in (a, b, c)]
        fit._parsimony_tiebreak(sols, mode)
        assert sols[0]["distance"] == b["distance"] and "fewer_subclonal" in sols[0]["flags"]
        assert sols[2]["distance"] == c["distance"]


def _modes(sols):
    out = {}
    for mode in fit.PARSIMONY_MODES:
        s = [dict(x, name=k) for k, x in enumerate(sols)]
        fit._parsimony_tiebreak(s, mode)
        out[mode] = [x["name"] for x in s]
    return out


def test_parsimony_tiebreak_modes_up_and_down():
    # leader at ploidy 1.5; the doubled reading at 3.0 is within 10% and less subclonal
    up = _modes([_sol(0.020, 0.30, 1.5), _sol(0.021, 0.05, 3.0), _sol(0.040, 0.0, 1.6)])
    assert up["any"] == [1, 0, 2]             # 0.2.0: moves to twice the ploidy
    assert up["down"] == [0, 1, 2]            # may not raise the ploidy
    assert up["off"] == [0, 1, 2]
    # leader at ploidy 3.1; the halved reading at 1.55 is within 10% and less subclonal
    down = _modes([_sol(0.020, 0.30, 3.1), _sol(0.0215, 0.05, 1.55)])
    assert down["any"] == down["down"] == [1, 0] and down["off"] == [0, 1]
    # with "down", the least subclonal of the admissible ones is chosen, not the overall least
    mixed = _modes([_sol(0.020, 0.30, 2.0), _sol(0.0205, 0.02, 4.0), _sol(0.021, 0.10, 2.4),
                    _sol(0.0212, 0.15, 2.5)])
    assert mixed["any"][0] == 1 and mixed["down"][0] == 2 and mixed["off"][0] == 0
    # the bound is inclusive: 1.25 times the leader's ploidy may move
    edge = _modes([_sol(0.020, 0.30, 2.0), _sol(0.021, 0.05, 2.5), _sol(0.021, 0.0, 2.5001)])
    assert edge["down"][0] == 1 and edge["any"][0] == 2
    # not accepted, too far, or gaining less than PARSIMONY_MIN_DIFF: nothing moves
    for sols in ([_sol(0.020, 0.30, 2.0), _sol(0.021, 0.05, 2.0, accepted=False)],
                 [_sol(0.020, 0.30, 2.0), _sol(0.0221, 0.05, 2.0)],
                 [_sol(0.020, 0.30, 2.0), _sol(0.021, 0.295, 2.0)]):
        assert all(v == [0, 1] for v in _modes(sols).values())
    with pytest.raises(ValueError, match="parsimony_tiebreak"):
        fit._parsimony_tiebreak([_sol(0.02, 0.3, 2.0), _sol(0.02, 0.1, 2.0)], "up")
    assert Config().parsimony_tiebreak == "down"


MB = 1_000_000


def _cnloh_burden_genome(seed: int, purity: float = 0.7):
    """Clonal anchors (1+0, 2+1, 2+0, 2+2 among 1+1) plus nine 20 Mb regions of subclonal
    copy-neutral LOH at 10, 20 and 30% of cells: a third of the genome subclonal. ASCAT's
    squared distance is then smallest near purity 0.8, where those regions look more
    nearly integer."""
    rng = np.random.default_rng(seed)
    spec = [SegSpec(60 * MB, [(1, 1)], [1.0], chrom="a1"), SegSpec(30 * MB, [(1, 0)], [1.0], chrom="a1"),
            SegSpec(30 * MB, [(2, 1)], [1.0], chrom="a2"), SegSpec(40 * MB, [(1, 1)], [1.0], chrom="a2"),
            SegSpec(20 * MB, [(2, 0)], [1.0], chrom="a3"), SegSpec(20 * MB, [(2, 2)], [1.0], chrom="a3"),
            SegSpec(20 * MB, [(1, 1)], [1.0], chrom="a3")]
    for k, tau in enumerate((0.1, 0.2, 0.3) * 3):
        spec += [SegSpec(5 * MB, [(1, 1)], [1.0], chrom=f"e{k}"),
                 SegSpec(20 * MB, [(1, 1), (2, 0)], [1 - tau, tau], chrom=f"e{k}"),
                 SegSpec(5 * MB, [(1, 1)], [1.0], chrom=f"e{k}")]
    return synth_genome(rng, purity, None, spec)


def test_refinement_restarts_escape_a_biased_purity():
    """From purity 0.79 (truth 0.70) the clonal anchors fail the clonality test, are left
    out of the refit, and the plain refinement stays put. Restarted from shifted purities
    it reaches the truth, where far less of the genome is off the lattice."""
    seg, pcs, noise, truth = _cnloh_burden_genome(41)
    cfg = Config()
    prep = subclonal.prepare(seg, pcs, noise, cfg)
    inp = fit._grid_input(prep.seg, cfg)
    start = (0.79, fit._psi_for_ploidy(inp, 0.79, fit._raw_ploidy(inp, 0.7, truth.attrs["psi"])))
    plain = fit._refine_prepared(prep, *start, cfg)
    rho, psi, rho_first, psi_first, restarted = fit._refine_with_restarts(prep, inp, *start, cfg)
    f_plain = fit._off_lattice(prep, *plain, cfg)[0]
    f_restart = fit._off_lattice(prep, rho, psi, cfg)[0]
    print(f"plain refit {plain[0]:.3f} (off lattice {f_plain:.2f}); with restarts {rho:.3f} "
          f"(off lattice {f_restart:.2f}); truth 0.70")
    assert abs(plain[0] - 0.7) > 0.05
    assert restarted and abs(rho - 0.7) <= 0.02
    assert (rho_first, psi_first) == plain
    assert f_restart <= f_plain - cfg.restart_min_gain
    # disabled: identical to the plain refinement
    off = fit._refine_with_restarts(prep, inp, *start, replace(cfg, purity_restarts=()))
    assert off == (plain[0], plain[1], plain[0], plain[1], False)


def test_fit_with_heavy_subclonal_burden_recovers_purity():
    seg, pcs, noise, truth = _cnloh_burden_genome(42)
    res = fit.fit_and_call(seg, pcs, noise)
    old = fit.fit_and_call(seg, pcs, noise, replace(Config(), purity_restarts=()))
    print(f"with restarts {res.rho:.3f} {res.flags}; without {old.rho:.3f} {old.flags}; truth 0.70")
    assert abs(res.rho - 0.7) <= 0.03
    assert "purity_restart" in res.flags
    assert abs(old.rho - 0.7) > 0.05          # what the restarts repair
    assert res.solutions["frac_subclonal"].iloc[0] < old.solutions["frac_subclonal"].iloc[0]


def test_restarts_leave_a_clonal_genome_alone():
    rng = np.random.default_rng(5)
    seg, pcs, noise, truth = synth_realistic(rng, 0.7, n_segments=150)
    cfg = Config()
    prep = subclonal.prepare(seg, pcs, noise, cfg)
    inp = fit._grid_input(prep.seg, cfg)
    plain = fit._refine_prepared(prep, 0.72, truth.attrs["psi"], cfg)
    assert fit._refine_with_restarts(prep, inp, 0.72, truth.attrs["psi"], cfg) == (plain[0], plain[1], plain[0], plain[1], False)


def test_exact_distance_ties_go_to_the_lower_ploidy():
    a = dict(accepted=True, distance=0.0021990001, ploidy=4.14, frac_subclonal=0.0)
    b = dict(accepted=True, distance=0.0021990002, ploidy=2.14, frac_subclonal=0.0)
    c = dict(accepted=True, distance=0.0021991, ploidy=1.5, frac_subclonal=0.0)
    sols = sorted([a, b, c], key=fit._rank_key)
    assert sols[0] is b and sols[1] is a and sols[2] is c


def test_ranking_uses_calls_without_allowances():
    # the tie-break reads rank_frac_subclonal when present, frac_subclonal otherwise
    a = dict(accepted=True, distance=0.020, frac_subclonal=0.05, rank_frac_subclonal=0.30, ploidy=2.0, flags="")
    b = dict(accepted=True, distance=0.021, frac_subclonal=0.20, rank_frac_subclonal=0.05, ploidy=2.1, flags="")
    sols = [a, b]
    fit._parsimony_tiebreak(sols, "down")
    assert sols[0] is b
    rng = np.random.default_rng(12)
    seg, pcs, noise, truth = synth_realistic(rng, 0.7, n_segments=120, frac_subclonal=0.2, tau=0.3)
    noise = dict(noise, sigma_wave=0.03)
    res = fit.fit_and_call(seg, pcs, noise)                    # rank_with_allowance False (default)
    res_t = fit.fit_and_call(seg, pcs, noise, replace(Config(), rank_with_allowance=True))
    # the reported calls carry the allowances either way
    assert res.solutions["frac_subclonal"].iloc[0] == pytest.approx(
        (res.calls["n_bins"] * (res.calls["call"] == "subclonal")).sum() / res.calls["n_bins"].sum())
    assert abs(res.rho - 0.7) <= 0.02 and abs(res_t.rho - 0.7) <= 0.02
    assert Config().rank_with_allowance is False
