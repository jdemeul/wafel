"""Tests of the two-pass segmentation."""
import itertools
import warnings

import numpy as np
import pandas as pd
import pytest

from wafel import lik
from wafel import normalise as N
from wafel import segment as G
from wafel import simulate as S
from wafel.schema import PIECE_COLUMNS, SEGMENT_COLUMNS, Config

warnings.filterwarnings("ignore", message="too few phased")


@pytest.fixture(scope="module")
def mini():
    return S.genome("mini")


def _run(prof, g, seed, sex="XX", breakpoints=None, cfg=None, **kw):
    """Simulate, normalise, segment. Germline ROH is off unless asked for (ROH >= 500 kb
    are het deserts and become forced segments); cfg defaults to the 'mini' genome."""
    kw.setdefault("roh_frac", 0.0)
    cfg = cfg or Config(genome="mini")
    res = S.simulate(prof, g, seed=seed, sex=sex, **kw)
    nb = N.normalise(res.bins)
    seg, pcs = G.segment(nb, res.hap, cfg=cfg, sex=sex, breakpoints=breakpoints)
    return res, nb, seg, pcs


def _boundaries(seg, chrom):
    s = seg[seg.chrom == chrom]
    return np.r_[s.start.to_numpy()[1:], s.end.to_numpy()[:-1]]


# --------------------------------------------------------------------------- #
# exactness of the two optimisers against brute force
# --------------------------------------------------------------------------- #
def _brute_pelt(x, xh, wh, s2, pen, m):
    """Exhaustive search over all breakpoint subsets honouring the minimum length."""
    n = x.size

    def cost(s, t):
        seg = x[s:t]
        c = ((seg - seg.mean()) ** 2).sum() / s2
        w = wh[s:t]
        if w.sum() > 0:
            mu = (w * xh[s:t]).sum() / w.sum()
            c += 4 * (w * (xh[s:t] - mu) ** 2).sum()
        return c

    best, arg = np.inf, None
    for k in range(0, n // m):
        for bps in itertools.combinations(range(m, n - m + 1), k):
            pts = (0,) + bps + (n,)
            if any(b - a < m for a, b in zip(pts[:-1], pts[1:])):
                continue
            v = sum(cost(a, b) for a, b in zip(pts[:-1], pts[1:])) + pen * k
            if v < best - 1e-9:
                best, arg = v, bps
    return list(arg)


def test_pass1_pelt_is_exact():
    rng = np.random.default_rng(0)
    for trial in range(12):
        n = 13
        x = rng.normal(0, 1, n) + np.r_[np.zeros(6), np.full(n - 6, rng.uniform(0, 3))]
        xh = rng.normal(0, 0.1, n)
        wh = rng.integers(0, 20, n).astype(float)
        pen, m = rng.uniform(1, 8), int(rng.integers(1, 4))
        got = list(G._pelt_two_track(x, xh, wh, 1.0, pen, m))
        assert got == _brute_pelt(x, xh, wh, 1.0, pen, m)


def test_pass2_dp_is_exact():
    rng = np.random.default_rng(1)
    for trial in range(10):
        A = 7
        r = rng.normal(1, 0.05, A) + np.r_[np.zeros(3), np.full(A - 3, 0.2)]
        w = rng.uniform(100, 1000, A)
        a = rng.integers(0, 100, A).astype(float)
        n = np.full(A, 100.0)
        ll = lik.pieces_grid(a, n, 1e-4, 0.005)
        cum = np.vstack([np.zeros((1, ll.shape[1])), np.cumsum(ll, axis=0)])
        beta = 10.0
        got = list(G._pass2_dp(r, w, cum, beta))

        def cost(i, j):
            mu = (w[i:j] * r[i:j]).sum() / w[i:j].sum()
            return (w[i:j] * (r[i:j] - mu) ** 2).sum() - 2 * ll[i:j].sum(axis=0).max()

        best, arg = np.inf, None
        for k in range(A):
            for bps in itertools.combinations(range(1, A), k):
                pts = (0,) + bps + (A,)
                v = sum(cost(i, j) for i, j in zip(pts[:-1], pts[1:])) + beta * (k + 1)
                if v < best - 1e-9:
                    best, arg = v, [0, *bps]
        assert got == arg


# --------------------------------------------------------------------------- #
# calibration and accuracy on simulations
# --------------------------------------------------------------------------- #
def test_flat_genome_false_breakpoints(mini):
    """No copy-number change: one segment per stretch (8 stretches in 'mini')."""
    extra = []
    for seed in range(4):
        _, _, seg, _ = _run(S.flat_profile(mini), mini, seed=100 + seed)
        assert seg.attrs["n_stretches"] == 8
        extra.append(len(seg) - 8)
    print(f"false breakpoints on flat 'mini' (4 seeds x 8 stretches): {extra}")
    assert sum(extra) <= 1


def test_clonal_breakpoints_recovered(mini):
    prof = S.flat_profile(mini)
    events = [("chr1", 5_003_217, 5_154_881, 1, 0),      # 150 kb loss
              ("chr1", 31_017_000, 33_012_345, 2, 1),    # 2 Mb gain
              ("chr2", 10_000_500, 20_004_100, 2, 0),    # 10 Mb CN-LOH
              ("chr3", 40_123_456, 40_423_456, 5, 1),    # 300 kb amplification
              ("chrX", 45_000_000, 45_105_000, 0, 0)]    # 105 kb homozygous deletion
    for c, s, e, a, b in events:
        prof = S.with_event(prof, c, s, e, cn_a1=a, cn_b1=b)
    _, _, seg, _ = _run(prof, mini, seed=5, purity=0.7, tumour_only=False)
    tol = 5 * 10_000  # a few bins: per-bin noise moves the step by up to ~4 bins
    for c, s, e, *_ in events:
        bd = _boundaries(seg, c)
        assert np.min(np.abs(bd - s)) <= tol, (c, s, bd)
        assert np.min(np.abs(bd - e)) <= tol, (c, e, bd)
    assert len(seg) == 8 + 2 * len(events)


@pytest.mark.parametrize("kind", ["subclonal_gain", "subclonal_cnloh"])
def test_subtle_subclonal_event_separated(mini, kind):
    """A 20 Mb subclonal event is separated from balanced neighbours.

    subclonal_gain: (1,1) -> (2,1) in 18% of cells at purity 0.7, b shift 0.03 and r
    shift 0.064. subclonal_cnloh: copy-neutral, b shift 0.05, no depth change (the
    smallest copy-neutral shift reliably separated at 30x with 400 kb phaselets at the
    default penalty; 0.03 is not, see test below).
    """
    rho = 0.7
    if kind == "subclonal_gain":
        db = 0.03
        f = (2 * (0.5 + db) - 1) / (1 - (0.5 + db)) / rho
        state2 = dict(cn_a2=2, cn_b2=1)
    else:
        db = 0.05
        f = 2 * db / rho
        state2 = dict(cn_a2=2, cn_b2=0)
    s0, e0 = 34_000_000, 54_000_000
    prof = S.with_event(S.flat_profile(mini), "chr2", s0, e0, cn_a1=1, cn_b1=1,
                        frac1=1 - f, frac2=f, **state2)
    errs = []
    for seed in range(2):
        res, _, seg, _ = _run(prof, mini, seed=seed, purity=rho)
        bd = _boundaries(seg, "chr2")
        errs += [np.min(np.abs(bd - s0)), np.min(np.abs(bd - e0))]
        ev = seg[(seg.chrom == "chr2") & (seg.start < 44e6) & (seg.end > 44e6)].iloc[0]
        assert ev.b == pytest.approx(0.5 + db, abs=0.01)
        assert len(seg) == 10
    print(f"{kind}: boundary errors (bp) {errs}; phaselet N50 {res.params['phaselet_n50']:.0f}")
    # boundaries of weak steps are placed within about 1-4 N50 phaselets (8-seed sweeps:
    # median ~150 kb, maximum ~1.9 Mb for the subclonal gain)
    assert max(errs) <= 2_000_000


def test_weak_copy_neutral_event_is_imbalanced_but_unresolved(mini):
    """Copy-neutral b shift 0.03 over 20 Mb: the evidence shows as an imbalanced segment,
    but with 400 kb phaselets and the default BIC penalty its boundaries are not resolved
    (documented limitation; orientation-marginalised BAF has little power per phaselet)."""
    rho, db = 0.7, 0.03
    f = 2 * db / rho
    prof = S.with_event(S.flat_profile(mini), "chr2", 34_000_000, 54_000_000, cn_a1=1,
                        cn_b1=1, frac1=1 - f, cn_a2=2, cn_b2=0, frac2=f)
    _, _, seg, _ = _run(prof, mini, seed=0, purity=rho)
    ev = seg[(seg.chrom == "chr2") & (seg.start < 44e6) & (seg.end > 44e6)].iloc[0]
    assert ev.b > 0.51 and ev.lrt_balanced > 10


def test_switch_errors_split_pieces_not_segments(mini):
    prof = S.with_event(S.flat_profile(mini), "chr1", 28_000_000, 60_000_000, cn_a1=2, cn_b1=1)
    res, nb, seg, pcs = _run(prof, mini, seed=8, purity=0.8, switch_rate_per_mb=1.0,
                             tumour_only=False)
    assert len(seg) == 8
    sw = res.truth_switches
    ph = res.truth_phaselets.set_index("ps")
    sw = sw[(sw.chrom == "chr1") & (sw.pos > 28_500_000) & (sw.pos < 59_500_000)]
    # switches with at least 50 kb of phaselet on both sides and no other switch nearby
    ok = []
    for r in sw.itertuples():
        p = ph.loc[r.ps]
        others = sw[(sw.ps == r.ps) & (sw.pos != r.pos)].pos
        if r.pos - p.start > 50_000 and p.end - r.pos > 50_000 and (np.abs(others - r.pos) > 100_000).all():
            ok.append(r.ps)
    assert len(ok) >= 5
    seg_id = seg[(seg.chrom == "chr1") & (seg.start >= 28_000_000)].segment_id.iloc[0]
    pc = pcs[pcs.segment_id == seg_id]
    n_pieces = pc.groupby("ps").size()
    detected = np.mean([n_pieces.get(ps, 0) >= 2 for ps in ok])
    print(f"switch errors split into separate pieces: {detected:.2f} of {len(ok)}")
    assert detected >= 0.7
    # without switch errors, phaselets inside a segment are single pieces
    _, _, seg0, pcs0 = _run(prof, mini, seed=8, purity=0.8, switch_rate_per_mb=0.0,
                            tumour_only=False)
    sid0 = seg0[(seg0.chrom == "chr1") & (seg0.start >= 28_000_000)].segment_id.iloc[0]
    assert pcs0[pcs0.segment_id == sid0].groupby("ps").size().max() == 1


def test_pieces_conserve_tagged_counts(mini):
    prof = S.random_profile(np.random.default_rng(9), mini, n_clonal=6, n_subclonal=2)
    res, nb, seg, pcs = _run(prof, mini, seed=9)
    u = ~nb["mask"]
    assert pcs.n_h1.sum() == pytest.approx(nb.n_h1[u].sum(), rel=1e-9)
    assert pcs.n_h2.sum() == pytest.approx(nb.n_h2[u].sum(), rel=1e-9)
    assert seg.n_tagged.sum() == pytest.approx((nb.n_h1 + nb.n_h2)[u].sum(), rel=1e-9)
    assert seg.n_bins.sum() == u.sum()
    assert list(seg.columns) == SEGMENT_COLUMNS and list(pcs.columns) == PIECE_COLUMNS
    # segment summaries are consistent with their bins
    for r in seg.sample(5, random_state=0).itertuples():
        bb = nb[u & (nb.chrom == r.chrom) & (nb.start >= r.start) & (nb.end <= r.end)]
        assert r.r == pytest.approx(bb.depth.sum() / bb.expected.sum())
        assert r.n_reads == pytest.approx(bb.n_reads.sum())
        assert r.n_pieces == (pcs.segment_id == r.segment_id).sum()


def test_supplied_breakpoints_only_where_copy_number_changes(mini):
    s0, e0 = 30_012_300, 35_004_000
    prof = S.with_event(S.flat_profile(mini), "chr1", s0, e0, cn_a1=2, cn_b1=1)
    bps = pd.DataFrame({"chrom": ["chr1", "chr1", "chr3"], "pos": [s0, 45_000_000, 10_000_000]})
    _, _, seg, _ = _run(prof, mini, seed=10, breakpoints=bps)
    bd1 = _boundaries(seg, "chr1")
    assert np.min(np.abs(bd1 - 30_010_000)) == 0
    assert np.min(np.abs(bd1 - 45_000_000)) > 1_000_000
    assert len(seg) == 10


def test_columns_and_noise_conversion(mini):
    """New columns; phi_b scales the haplotype evidence (effective counts)."""
    prof = S.with_event(S.flat_profile(mini), "chr1", 30_000_000, 40_000_000, cn_a1=2, cn_b1=1)
    res = S.simulate(prof, mini, seed=21, normal_depth=30, roh_frac=0.0)
    nb = N.normalise(res.bins, normal_bins=res.normal_bins)
    nz = N.estimate_noise(nb, res.hap)
    seg, pcs = G.segment(nb, res.hap, cfg=Config(genome="mini"), noise=nz)
    u = ~nb["mask"]
    assert seg.n_reads_normal.sum() == pytest.approx(nb.n_reads_normal[u].sum())
    ev = seg[(seg.chrom == "chr1") & (seg.start >= 29e6)].iloc[0]
    assert ev.se_r == pytest.approx(float(lik.depth_se(ev.r, ev.n_reads, nz["kappa"], ev.n_reads_normal)))
    assert ev.p_balanced < 1e-10 and (seg.p_balanced[seg.phased] <= 1).all()
    assert (seg.p_balanced[~seg.phased] == 1.0).all() and not seg.desert.any()
    seg_to, _ = G.segment(N.normalise(res.bins), res.hap, cfg=Config(genome="mini"))
    assert seg_to.n_reads_normal.isna().all()
    # a larger phi_b widens the b standard error by about sqrt(phi_b); raw counts kept
    seg4, pcs4 = G.segment(nb, res.hap, cfg=Config(genome="mini"), noise={**nz, "phi_b": 4.0})
    ev4 = seg4[(seg4.chrom == "chr1") & (seg4.start >= 29e6)].iloc[0]
    assert ev4.se_b / ev.se_b == pytest.approx(2.0, rel=0.15)
    assert pcs4.n_h1.sum() == pytest.approx(pcs.n_h1.sum())
    with pytest.raises(ValueError, match="phi_b"):
        G.segment(nb, res.hap, noise={"kappa": 1.0, "rho_bb": 1e-4})


def test_het_desert_validation_case(mini):
    """Purity 0.95 tumour-only copy-neutral LOH (2,0) over 40 Mb has the depth of 1+1 and
    no tags: it must become separate desert segments with the right boundaries."""
    s0, e0 = 10_000_000, 50_000_000      # spans the centromere gap (25-28 Mb)
    prof = S.with_event(S.flat_profile(mini), "chr1", s0, e0, cn_a1=2, cn_b1=0)
    _, _, seg, _ = _run(prof, mini, seed=22, purity=0.95, tumour_only=True)
    d = seg[seg.desert]
    assert set(d.chrom) == {"chr1"} and len(d) == 2
    assert abs(d.start.min() - s0) <= 20_000 and abs(d.end.max() - e0) <= 20_000
    assert d.n_bins.sum() >= 0.95 * (e0 - s0 - 3_000_000) / 10_000
    assert len(seg) == 8 + 2
    # at purity 0.6 hets are still called in the LOH region: no desert
    _, _, seg6, _ = _run(prof, mini, seed=22, purity=0.6, tumour_only=True)
    assert not seg6.desert.any()


def test_short_tagless_runs_are_not_deserts(mini):
    res = S.simulate(S.flat_profile(mini), mini, seed=23, roh_frac=0.0)
    bins, hap = res.bins.copy(), res.hap.copy()

    def strip(chrom, s, e):
        sel = (bins.chrom == chrom) & (bins.start >= s) & (bins.end <= e)
        bins.loc[sel, ["n_h1", "n_h2"]] = 0.0
        return ~((hap.chrom == chrom) & (hap.start >= s) & (hap.end <= e))

    hap = hap[strip("chr2", 40_000_000, 40_300_000)]           # 30 bins: an ordinary ROH
    hap = hap[strip("chr3", 40_000_000, 41_000_000)]           # 100 bins: a desert
    # stray tagged molecules inside the desert do not break it
    stray = (bins.chrom == "chr3") & (bins.start == 40_500_000)
    bins.loc[stray, "n_h1"] = 1.0
    seg, _ = G.segment(N.normalise(bins), hap, cfg=Config(genome="mini"))
    d = seg[seg.desert]
    assert list(zip(d.chrom, d.start, d.end)) == [("chr3", 40_000_000, 41_000_000)]


def test_interleaved_phase_sets_do_not_inflate_atoms(mini):
    import time
    res = S.simulate(S.flat_profile(mini), mini, seed=24, roh_frac=0.0)
    nb = N.normalise(res.bins)
    cfg = Config(genome="mini")
    t = time.time()
    seg0, pcs0 = G.segment(nb, res.hap, cfg=cfg)
    t0 = time.time() - t
    hap = res.hap.copy()
    k = hap.start // 10_000
    # every other bin carries a second, interleaved phase set; every third bin is untagged
    alt = (k % 2 == 1)
    hap.loc[alt, "ps"] = hap.loc[alt, "ps"] + 7
    hap = hap[k % 3 != 0]
    bins = nb.copy()
    drop = (bins.start // 10_000) % 3 == 0
    bins.loc[drop, ["n_h1", "n_h2"]] = 0.0
    t = time.time()
    seg1, pcs1 = G.segment(bins, hap, cfg=cfg, noise=N.estimate_noise(nb, res.hap))
    t1 = time.time() - t
    print(f"atoms {seg0.attrs['n_atoms']} -> {seg1.attrs['n_atoms']}, {t0:.2f} s -> {t1:.2f} s")
    # the relabelling doubles the number of phase sets (and splits short phaselets into
    # genuinely sequential ones), yet atoms grow far less than bins (24,000)
    assert seg1.attrs["n_atoms"] <= 1.5 * seg0.attrs["n_atoms"]
    assert t1 < 3.0 + 2 * t0
    assert len(seg1) == 8
    u = ~bins["mask"]
    assert pcs1.n_h1.sum() == pytest.approx(bins.n_h1[u].sum())


def test_xy_par_edges_are_forced(mini):
    """For XY the PAR edges of cfg.genome are forced boundaries (hg38 PAR1 on 'mini' chrX)."""
    res = S.simulate(S.flat_profile(mini, sex="XY"), mini, sex="XY", seed=25, roh_frac=0.0)
    seg, _ = G.segment(N.normalise(res.bins), res.hap, cfg=Config(genome="hg38"), sex="XY")
    x = seg[seg.chrom == "chrX"]
    assert 2_780_000 in set(x.end) and 2_780_000 in set(x.start)
    assert x[x.end == 2_780_000].normal_cn.iloc[0] == 2
    assert (x[x.start >= 2_780_000].normal_cn == 1).all()


def test_male_x_normal_cn(mini):
    _, _, seg, _ = _run(S.flat_profile(mini, sex="XY"), mini, seed=11, sex="XY")
    x = seg.chrom == "chrX"
    assert (seg.normal_cn[x] == 1).all() and (seg.normal_cn[~x] == 2).all()
    assert (~seg.phased[x]).all() and seg.b[x].isna().all()
    assert seg.r[x].median() == pytest.approx(0.5, abs=0.03)
    # PARs (hg38): a segment mostly inside PAR1 is diploid
    assert G.normal_cn("chrX", 0, 2_000_000, "XY", "hg38") == 2
    assert G.normal_cn("X", 2_000_000, 10_000_000, "XY", "hg38") == 1
    assert G.normal_cn("chrY", 3_000_000, 9_000_000, "XY", "hs1") == 1
    assert G.normal_cn("chrX", 3_000_000, 9_000_000, "XX", "hg19") == 2
    with pytest.raises(ValueError):
        G.normal_cn("chrX", 0, 1, "XY", "mm10")


@pytest.mark.slow
def test_full_genome_segment_speed():
    import time
    hg = S.genome("hg38")
    prof = S.random_profile(np.random.default_rng(6), hg, n_subclonal=8, ccfs=(0.3, 0.6))
    res = S.simulate(prof, hg, seed=6, depth=30)
    nb = N.normalise(res.bins)
    t = time.time()
    seg, pcs = G.segment(nb, res.hap)
    elapsed = time.time() - t
    print(f"hg38 segment: {elapsed:.1f} s, {len(seg)} segments, {seg.attrs['n_atoms']} atoms")
    assert elapsed < 180
