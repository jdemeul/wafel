import time
import warnings

import numpy as np
import pandas as pd
import pysam
import pytest

from wafel import count
from wafel.simulate_bam import default_segments, simulate_bam

SMALL = {"chrA": 400_000, "chrB": 300_000}


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    out = tmp_path_factory.mktemp("small")
    return simulate_bam(out, contigs=SMALL, depth=8.0, read_len_mean=8_000,
                        phase_block_mean=100_000, write_normal=True, normal_depth=6.0,
                        indel_rate=0.003, seed=4)


def test_files_and_indices(small):
    for k in ("ref", "vcf", "tumour_bam", "normal_bam"):
        assert small[k].exists()
    assert small["ref"].with_suffix(".fa.fai").exists()
    assert (small["vcf"].parent / (small["vcf"].name + ".tbi")).exists()
    with pysam.AlignmentFile(str(small["tumour_bam"])) as af:
        assert af.has_index()
        assert dict(zip(af.references, af.lengths)) == SMALL
        last = (-1, -1)
        for r in af.fetch(until_eof=True):
            key = (r.reference_id, r.reference_start)
            assert key >= last  # coordinate-sorted
            last = key
    fa = pysam.FastaFile(str(small["ref"]))
    seq = fa.fetch("chrA")
    assert "N" * 100 in seq  # the N run
    assert set(seq) <= set("ACGTN")


def test_reads_match_reference_and_haplotypes(small):
    fa = pysam.FastaFile(str(small["ref"]))
    hets = small["truth_hets"]
    het = {(c, p): (r, a, ap, ps, fl) for c, p, r, a, ap, ps, fl in
           zip(hets["chrom"], hets["pos"], hets["ref"], hets["alt"], hets["alt_parent"],
               hets["ps"], hets["flipped"])}
    n_checked = n_mismatch = n_bases = 0
    with pysam.AlignmentFile(str(small["tumour_bam"])) as af:
        for i, r in enumerate(af.fetch("chrA")):
            if i >= 40:
                break
            ref = fa.fetch("chrA", r.reference_start, r.reference_end)
            q = r.query_sequence
            hp = r.get_tag("HP") if r.has_tag("HP") else 0
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                n_bases += 1
                h = het.get(("chrA", rp))
                if h is None:
                    n_mismatch += q[qp] != ref[rp - r.reference_start]
                    continue
                refb, altb, alt_parent, ps, flipped = h
                if q[qp] not in (refb, altb):
                    continue  # sequencing error at a het
                parent = 0 if q[qp] == (altb if alt_parent == 0 else refb) else 1
                if hp and r.get_tag("PS") == ps:
                    expect_hp = 1 if (parent == 1) == bool(flipped) else 2
                    assert hp == expect_hp
                    n_checked += 1
    assert n_checked > 50
    assert n_mismatch / n_bases < 0.005  # seq_error = 0.001


def test_vcf_matches_truth(small):
    hets = count.load_phased_hets(str(small["vcf"]))
    truth = small["truth_hets"]
    for c in SMALL:
        t = truth[truth["chrom"] == c]
        assert hets[c].pos.tolist() == t["pos"].tolist()
        # H1 allele is the allele of parental A unless the block is flipped
        a_allele = np.where(t["alt_parent"] == 0, t["alt"], t["ref"])
        b_allele = np.where(t["alt_parent"] == 0, t["ref"], t["alt"])
        h1 = np.where(t["flipped"], b_allele, a_allele)
        assert bytes(hets[c].h1).decode() == "".join(h1)
    ph = small["truth_phaselets"]
    assert set(ph["ps"]) == set(truth["ps"])
    assert ph["flipped"].dtype == bool


def test_normal_is_balanced(small):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bins, hap, qc = count.count_bam(small["normal_bam"], reference=small["ref"],
                                        vcf=small["vcf"], tag_mode="tags", contigs=list(SMALL))
    ph = small["truth_phaselets"]
    fl = dict(zip(zip(ph["chrom"], ph["ps"]), ph["flipped"]))
    f = np.array([fl[k] for k in zip(hap["chrom"], hap["ps"])])
    n_a = np.where(f, hap["n_h2"], hap["n_h1"]).sum()
    n = (hap["n_h1"] + hap["n_h2"]).sum()
    assert abs(n_a / n - 0.5) < 4 * 0.5 / np.sqrt(n)
    assert qc["mean_depth"] == pytest.approx(6.0, rel=0.15)


def test_deterministic(tmp_path):
    kw = dict(contigs={"c1": 120_000}, depth=3.0, read_len_mean=5_000, seed=9,
              segments=pd.DataFrame({"chrom": ["c1"], "start": [0], "end": [120_000],
                                     "cn_a": [1], "cn_b": [1]}))
    a = simulate_bam(tmp_path / "a", **kw)
    b = simulate_bam(tmp_path / "b", **kw)
    pd.testing.assert_frame_equal(a["truth_hets"], b["truth_hets"])
    ra = [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence)
          for r in pysam.AlignmentFile(str(a["tumour_bam"])).fetch(until_eof=True)]
    rb = [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence)
          for r in pysam.AlignmentFile(str(b["tumour_bam"])).fetch(until_eof=True)]
    assert ra == rb and len(ra) > 10


def test_segments_must_tile(tmp_path):
    seg = pd.DataFrame({"chrom": ["c1"], "start": [0], "end": [50_000], "cn_a": [1], "cn_b": [1]})
    with pytest.raises(ValueError, match="tile"):
        simulate_bam(tmp_path, contigs={"c1": 100_000}, segments=seg)


def test_default_segments_cover_contigs():
    seg = default_segments({"x": 300, "y": 200})
    assert seg.groupby("chrom")["end"].max().to_dict() == {"x": 300, "y": 200}
    assert (seg["frac2"] > 0).sum() == 1


# --------------------------------------------------------------------------- #
# throughput (slow): alignments per second for both haplotype paths
# --------------------------------------------------------------------------- #
@pytest.mark.slow
def test_throughput(tmp_path, capsys):
    contigs = {"chr1": 12_000_000, "chr2": 8_000_000}
    t0 = time.perf_counter()
    sim = simulate_bam(tmp_path, contigs=contigs, depth=30.0, read_len_mean=15_000,
                       indel_rate=0.003, seed=2)
    t_sim = time.perf_counter() - t0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # warm the numba cache so compile time is not measured
        count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=sim["vcf"],
                        tag_mode="vcf", contigs=["chr2"])
        res = {}
        for mode in ("tags", "vcf"):
            t0 = time.perf_counter()
            _, _, qc = count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=sim["vcf"],
                                       tag_mode=mode)
            dt = time.perf_counter() - t0
            res[mode] = (qc["n_alignments_used"], dt, qc["n_alignments_used"] / dt)
    with capsys.disabled():
        print(f"\nsimulated {sum(contigs.values()) / 1e6:.0f} Mb at 30x in {t_sim:.1f} s")
        for mode, (n, dt, rate) in res.items():
            print(f"count tag_mode={mode}: {n} alignments in {dt:.2f} s = {rate:,.0f} aln/s; "
                  f"7M alignments ~ {7e6 / rate / 60:.1f} min on one core")
    for mode, (n, dt, rate) in res.items():
        assert rate > 1_000
