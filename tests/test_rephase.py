"""Tests of piece orientation and haplotype-block stitching (wafel.rephase)."""
import warnings

import numpy as np
import pandas as pd
import pytest

from wafel import fit, normalise, rephase, segment
from wafel import simulate as S
from wafel.schema import Config

warnings.filterwarnings("ignore", message="too few phased")

CFG = Config(genome="mini")
#: |parental-A fraction - 0.5| above which a truth region counts as clearly imbalanced
CLEAR = 0.05
#: noise dict for hand-built tables
NOISE = {"kappa": 1.0, "phi_b": 1.0, "rho_bb": 1e-4}


def _profile(g):
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 25_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr1", 28_000_000, 45_000_000, cn_a1=1, cn_b1=0)
    prof = S.with_event(prof, "chr1", 45_000_000, 60_000_000, cn_a1=1, cn_b1=2)
    prof = S.with_event(prof, "chr2", 5_000_000, 20_000_000, cn_a1=2, cn_b1=0)
    prof = S.with_event(prof, "chr3", 30_000_000, 50_000_000, cn_a1=1, cn_b1=1, frac1=0.6,
                        cn_a2=2, cn_b2=1, frac2=0.4)
    return prof


def _pipeline(switch_rate, seed):
    g = S.genome("mini")
    res = S.simulate(_profile(g), g, seed=seed, purity=0.7, tumour_only=False,
                     switch_rate_per_mb=switch_rate)
    nb = normalise.normalise(res.bins, cfg=CFG)
    noise = normalise.estimate_noise(nb, res.hap, CFG)
    seg, pcs = segment.segment(nb, res.hap, CFG, noise=noise, sex="XX")
    fr = fit.fit_and_call(seg, pcs, noise, CFG, purity=0.7, ploidy=res.params["ploidy"])
    ph = rephase.rephase(fr.calls, fr.pieces, noise, CFG)
    return res, fr, ph


def _annotate_truth(res, ph):
    """Add h1_is_b (H1 is parental B at the piece midpoint) and fa (parental-A fraction)."""
    tp = res.truth_phaselets.set_index(["chrom", "ps"])
    sw = res.truth_switches
    mid = ((ph["start"] + ph["end"]) // 2).to_numpy()
    h1_is_b = np.empty(len(ph), bool)
    for i, (c, ps, m) in enumerate(zip(ph["chrom"], ph["ps"], mid)):
        flipped = bool(tp.loc[(c, ps), "flipped"])
        n_sw = int(((sw["chrom"] == c) & (sw["ps"] == ps) & (sw["pos"] <= m)).sum()) if len(sw) else 0
        h1_is_b[i] = flipped ^ bool(n_sw % 2)
    ts = res.truth_segments
    fa = np.full(len(ph), np.nan)
    for c, grp in ts.groupby("chrom"):
        sel = np.flatnonzero(ph["chrom"].to_numpy() == c)
        k = np.searchsorted(grp["end"].to_numpy(), mid[sel], side="right")
        ok = k < len(grp)
        kk = np.minimum(k, len(grp) - 1)
        inside = ok & (grp["start"].to_numpy()[kk] <= mid[sel])
        fa[sel[inside]] = grp["fa"].to_numpy()[kk[inside]]
    return ph.assign(h1_is_b=h1_is_b, fa=fa)


@pytest.fixture(scope="module")
def low_switch():
    res, fr, ph = _pipeline(0.02, seed=3)
    return res, fr, _annotate_truth(res, ph)


@pytest.fixture(scope="module")
def high_switch():
    res, fr, ph = _pipeline(0.5, seed=4)
    return res, fr, _annotate_truth(res, ph)


def test_schema_and_posteriors(low_switch):
    _, fr, ph = low_switch
    assert list(ph.columns[:11]) == rephase.PHASELET_COLUMNS
    assert len(ph) == len(fr.pieces)
    assert ph["post_h1_major"].between(0, 1).all()
    conf = ph["confident"]
    assert (conf == ((ph.post_h1_major > rephase.CONFIDENT_POSTERIOR)
                     | (ph.post_h1_major < 1 - rephase.CONFIDENT_POSTERIOR))).all()
    assert (ph.loc[~conf, "hap_block"] == -1).all() and (ph.loc[conf, "hap_block"] >= 0).all()
    assert not ph.loc[~conf, "flip"].any()
    # balanced and unphased segments: posterior exactly 0.5, never placed
    calls = fr.calls.set_index("segment_id")
    bal = calls.index[calls["flags"].str.contains("balanced") | ~calls["phased"]]
    sel = ph["segment_id"].isin(bal)
    assert sel.any()
    assert (ph.loc[sel, "post_h1_major"] == 0.5).all() and (ph.loc[sel, "hap_block"] == -1).all()


@pytest.mark.parametrize("which", ["low_switch", "high_switch"])
def test_confident_orientations_match_truth(which, request):
    _, _, ph = request.getfixturevalue(which)
    clear = (ph["fa"] - 0.5).abs() > CLEAR
    c = ph[ph["confident"] & clear]
    assert len(c) >= 100
    truth_h1_major = (~c["h1_is_b"]) == (c["fa"] > 0.5)
    acc = float(np.mean((c["post_h1_major"] > 0.5) == truth_h1_major))
    print(f"{which}: {len(c)} confident pieces, orientation accuracy {acc:.4f}")
    assert acc >= 0.99
    # stitched blocks: flip agrees with the truth up to one global flip per block
    agree = n = 0
    for _, grp in c.groupby("hap_block"):
        a = int((grp["flip"] == grp["h1_is_b"]).sum())
        agree += max(a, len(grp) - a)
        n += len(grp)
    print(f"{which}: block agreement {agree / n:.4f}")
    assert agree / n >= 0.99


def test_blocks_longer_than_phaselets(low_switch):
    res, _, ph = low_switch
    spans = rephase.block_spans(ph)
    n50_blocks = rephase.n50(spans["length"])
    tp = res.truth_phaselets
    n50_ps = rephase.n50(tp["end"] - tp["start"])
    print(f"block N50 {n50_blocks / 1e6:.1f} Mb vs phaselet N50 {n50_ps / 1e6:.2f} Mb; "
          f"links used {ph.attrs['n_links_used']}")
    assert n50_blocks > 10 * n50_ps
    # chr1 33-60 Mb: two imbalanced segments with opposite major haplotypes (A then B),
    # linked through phase sets spanning 45 Mb -> one block (33 Mb, not 28 Mb: the
    # simulated germline ROH at 31.5-32.2 Mb is a desert that no phase set crosses)
    q = ph[(ph["chrom"] == "chr1") & (ph["start"] >= 33_000_000) & ph["confident"]]
    assert q["hap_block"].nunique() == 1
    assert ph.attrs["n_links_used"] >= 1


def test_deserts_never_placed(low_switch):
    _, fr, ph = low_switch
    calls = fr.calls.set_index("segment_id")
    des = calls.index[calls["desert"] | calls["flags"].str.contains("het_desert|roh")]
    sel = ph["segment_id"].isin(des)
    assert (ph.loc[sel, "hap_block"] == -1).all() and not ph.loc[sel, "confident"].any()


def test_desert_flags_exclude_segment():
    calls = _hand_calls()
    calls["desert"] = [False, False, True]
    calls.loc[1, "flags"] = "roh;total_only"
    pieces = pd.DataFrame([
        (0, "chr1", 0, 1_000_000, 10, 300.0, 100.0),
        (1, "chr1", 1_000_000, 2_000_000, 10, 300.0, 100.0),
        (2, "chr1", 2_000_000, 3_000_000, 10, 300.0, 100.0),
    ], columns=["segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"])
    ph = rephase.rephase(calls, pieces, NOISE, Config())
    assert list(ph["hap_block"]) == [0, -1, -1]
    assert list(ph["post_h1_major"][1:]) == [0.5, 0.5]


def test_effective_counts_soften_posteriors():
    calls = _hand_calls().iloc[:1]
    pieces = pd.DataFrame([(0, "chr1", 0, 100_000, 10, 14.0, 6.0)],
                          columns=["segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"])
    p1 = rephase.rephase(calls, pieces, dict(NOISE, phi_b=1.0))["post_h1_major"].iloc[0]
    p4 = rephase.rephase(calls, pieces, dict(NOISE, phi_b=4.0))["post_h1_major"].iloc[0]
    assert 0.5 < p4 < p1
    with pytest.raises(ValueError, match="phi_b"):
        rephase.rephase(calls, pieces, {"rho_bb": 1e-4})


def test_balanced_regions_unplaced(low_switch):
    _, _, ph = low_switch
    bal = (ph["fa"] - 0.5).abs() < 0.01
    assert bal.sum() > 100
    assert (ph.loc[bal, "hap_block"] == -1).mean() >= 0.98


def test_switch_error_pieces_oriented_separately(high_switch):
    res, _, ph = high_switch
    clear = (ph["fa"] - 0.5).abs() > CLEAR
    multi = ph[clear].groupby(["segment_id", "ps"]).filter(lambda g: len(g) >= 2)
    # keep phase sets with a simulated switch: a phase set can also be split by a noisy
    # one-bin tail whose orientation crossed the 0.99 cut by chance, and that selection
    # is enriched for exactly such errors (about 1% of confident pieces by design)
    sw = res.truth_switches
    has_sw = set(zip(sw["chrom"], sw["ps"]))
    multi = multi[[k in has_sw for k in zip(multi["chrom"], multi["ps"])]]
    multi = multi[multi["confident"]]
    assert len(multi) >= 15  # switch errors produce several pieces per phase set
    truth_h1_major = (~multi["h1_is_b"]) == (multi["fa"] > 0.5)
    acc = float(np.mean((multi["post_h1_major"] > 0.5) == truth_h1_major))
    print(f"pieces of split phase sets: {len(multi)}, accuracy {acc:.4f}")
    assert acc >= 0.99
    # the split pieces of a phase set do carry opposite orientations
    opp = multi.groupby(["segment_id", "ps"])["post_h1_major"].agg(lambda x: (x > 0.5).nunique() == 2)
    assert opp.mean() >= 0.7


def test_parity_union_find():
    uf = rephase._ParityUnionFind(4)
    assert uf.union(0, 1, 1) and uf.union(1, 2, 1) and uf.union(3, 2, 0)
    for i, p in zip(range(4), (0, 1, 0, 0)):
        root, par = uf.find(i)
        assert root == 0 and par == p
    assert not uf.union(0, 3, 1)   # contradicts 0 ~ 3 (same parity)
    assert uf.union(0, 3, 0)


def _hand_calls():
    """Three imbalanced segments on chr1; phase set 10 spans all three."""
    calls = pd.DataFrame({"segment_id": [0, 1, 2], "chrom": "chr1",
                          "start": [0, 1_000_000, 2_000_000], "end": [1_000_000, 2_000_000, 3_000_000],
                          "b": [0.7, 0.7, 0.7], "phased": True, "flags": ""})
    return calls


def test_strong_links_win_over_a_contradicting_weak_link():
    calls = _hand_calls()
    # ps 10: H1 major in seg 0, 1 and 2 (strong); ps 20: H1 major in seg 0, minor in seg 2,
    # weakly (a switch error inside ps 20) -> contradicts the chain 0-1-2 and is dropped
    pieces = pd.DataFrame([
        (0, "chr1", 800_000, 1_000_000, 10, 140.0, 60.0),
        (1, "chr1", 1_000_000, 2_000_000, 10, 700.0, 300.0),
        (2, "chr1", 2_000_000, 2_200_000, 10, 140.0, 60.0),
        (0, "chr1", 900_000, 1_000_000, 20, 49.0, 21.0),
        (2, "chr1", 2_000_000, 2_100_000, 20, 21.0, 49.0),
    ], columns=["segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"])
    ph = rephase.rephase(calls, pieces, NOISE, Config())
    assert ph["confident"].all()
    assert ph["hap_block"].nunique() == 1
    assert ph.attrs["n_links_conflicting"] == 1
    # ps 10 is H1 = haplotype A everywhere; ps 20 is H1 = A in seg 0 and B in seg 2
    flip = dict(zip(zip(ph["segment_id"], ph["ps"]), ph["flip"]))
    assert not flip[(0, 10)] and not flip[(1, 10)] and not flip[(2, 10)]
    assert not flip[(0, 20)] and flip[(2, 20)]


def test_unlinked_segments_are_separate_blocks_and_balanced_breaks_nothing():
    calls = _hand_calls()
    calls.loc[1, "flags"] = "balanced"
    calls.loc[1, "b"] = 0.5
    pieces = pd.DataFrame([
        (0, "chr1", 0, 1_000_000, 10, 300.0, 100.0),
        (1, "chr1", 1_000_000, 2_000_000, 11, 500.0, 500.0),
        (2, "chr1", 2_000_000, 3_000_000, 12, 100.0, 300.0),
    ], columns=["segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"])
    ph = rephase.rephase(calls, pieces, NOISE, Config())
    assert list(ph["hap_block"]) == [0, -1, 1]
    assert ph.loc[1, "post_h1_major"] == 0.5
    # haplotype A of each block is its first segment's major haplotype
    assert not ph.loc[0, "flip"] and ph.loc[2, "flip"]


def test_input_validation():
    calls = _hand_calls()
    bad = pd.DataFrame([(7, "chr1", 0, 10, 1, 1.0, 1.0)],
                       columns=["segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"])
    with pytest.raises(ValueError, match="segment ids"):
        rephase.rephase(calls, bad, NOISE)
    with pytest.raises(ValueError, match="column"):
        rephase.rephase(calls.drop(columns="b"), bad, NOISE)
