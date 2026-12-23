import warnings

import numpy as np
import pandas as pd
import pysam
import pytest

from wafel import count, schema
from wafel.simulate_bam import simulate_bam

BIN = 10_000
CLEN = 35_000  # three full bins and one truncated bin


# --------------------------------------------------------------------------- #
# hand-built alignments
# --------------------------------------------------------------------------- #
def _write_ref(path, seq_by_contig):
    with open(path, "w") as fh:
        for c, s in seq_by_contig.items():
            fh.write(f">{c}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    pysam.faidx(str(path))
    return path


def _plain_ref(length=CLEN):
    rng = np.random.default_rng(5)
    return "".join(rng.choice(list("ACGT"), length))


def _write_bam(path, reads, contigs=(("chr1", CLEN),), index=True):
    """reads: list of dicts with start, cigar (list of tuples), optional flag, mapq,
    seq, tags, name."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": l} for c, l in contigs]}
    reads = sorted(reads, key=lambda r: (r.get("tid", 0), r["start"]))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, r in enumerate(reads):
            a = pysam.AlignedSegment(out.header)
            a.query_name = r.get("name", f"r{i}")
            a.flag = r.get("flag", 0)
            a.reference_id = r.get("tid", 0)
            a.reference_start = r["start"]
            a.mapping_quality = r.get("mapq", 60)
            a.cigartuples = r["cigar"]
            qlen = sum(l for op, l in r["cigar"] if op in (0, 1, 4, 7, 8))
            a.query_sequence = r.get("seq", "A" * qlen)
            if "tags" in r:
                a.set_tags(r["tags"])
            out.write(a)
    if index:
        pysam.index(str(path))
    return path


def _count(tmp_path, reads, ref=None, **kw):
    bam = _write_bam(tmp_path / "x.bam", reads)
    cfg = schema.Config(bin_size=BIN)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return count.count_bam(bam, reference=ref, cfg=cfg, **kw)


def test_deletions_and_refskip(tmp_path):
    reads = [dict(start=1000, cigar=[(0, 1000), (2, 60), (0, 1000)]),   # long del: gap
             dict(start=1000, cigar=[(0, 1000), (2, 49), (0, 1000)]),   # short del: covered
             dict(start=1000, cigar=[(0, 1000), (3, 10000), (0, 1000)]),  # N: gap
             dict(start=1000, cigar=[(4, 50), (0, 500), (1, 30), (0, 500), (5, 10)])]  # I/S/H
    bins, hap, qc = _count(tmp_path, reads)
    assert bins["depth"].sum() == 2000 + 2049 + 2000 + 1000
    # long deletion [2000, 2060) and N [2000, 12000) do not count, short one does
    assert bins["depth"].tolist()[:2] == [2000 + 2049 + 1000 + 1000, 1000]
    assert qc["n_alignments_used"] == 4


def test_max_del_threshold_is_config(tmp_path):
    reads = [dict(start=1000, cigar=[(0, 1000), (2, 49), (0, 1000)])]
    bam = _write_bam(tmp_path / "x.bam", reads)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b, _, _ = count.count_bam(bam, cfg=schema.Config(bin_size=BIN, max_del_as_covered=40))
    assert b["depth"].sum() == 2000


def test_split_read_weights_sum_to_one(tmp_path):
    reads = [dict(start=1000, cigar=[(0, 6000), (4, 4000)], name="m"),          # primary, soft clip
             dict(start=20000, cigar=[(5, 6000), (0, 4000)], name="m", flag=0x800)]  # supplementary
    bins, _, qc = _count(tmp_path, reads)
    assert bins["n_reads"].sum() == pytest.approx(1.0)
    assert bins.loc[0, "n_reads"] == pytest.approx(0.6)  # midpoint 4000
    assert bins.loc[2, "n_reads"] == pytest.approx(0.4)  # midpoint 22000
    assert qc["read_length_mean"] == 10000  # primary only
    assert qc["n_molecules"] == pytest.approx(1.0)


def test_lowmapq_and_filtered_flags(tmp_path):
    reads = [dict(start=21000, cigar=[(0, 2000)], mapq=5),       # low MAPQ, midpoint 22000
             dict(start=1000, cigar=[(0, 2000)], flag=0x100),     # secondary
             dict(start=1000, cigar=[(0, 2000)], flag=0x400),     # duplicate
             dict(start=1000, cigar=[(0, 2000)], flag=0x200),     # QC fail
             dict(start=1000, cigar=[(0, 2000)], mapq=20)]        # exactly at cut-off: used
    bins, _, qc = _count(tmp_path, reads)
    assert bins["n_lowmapq"].tolist() == [0, 0, 1, 0]
    assert bins["n_lowmapq"].dtype == np.int64
    assert bins["depth"].tolist() == [2000, 0, 0, 0]
    assert bins["n_reads"].tolist() == [1.0, 0, 0, 0]
    assert qc["n_lowmapq"] == 1 and qc["n_alignments_used"] == 1


def test_alignment_spanning_three_bins(tmp_path):
    reads = [dict(start=5000, cigar=[(0, 22000)]),
             dict(start=33000, cigar=[(0, 2000)])]  # runs to the contig end
    bins, _, qc = _count(tmp_path, reads)
    assert bins["depth"].tolist() == [5000, 10000, 7000, 2000]
    assert bins["end"].tolist() == [10000, 20000, 30000, 35000]
    assert bins["n_reads"].tolist() == [0, 1.0, 0, 1.0]  # midpoints 16000, 34000
    assert bins["depth"].sum() == 24000  # total depth == total aligned bases
    assert qc["mean_depth"] == pytest.approx(24000 / CLEN)


def test_total_depth_equals_aligned_bases(tmp_path):
    rng = np.random.default_rng(2)
    reads, total = [], 0
    for _ in range(50):
        start = int(rng.integers(0, 20000))
        cig, ref = [], 0
        for _ in range(int(rng.integers(1, 6))):
            m = int(rng.integers(1, 3000))
            cig.append((0, m))
            ref += m
            total += m
            d = int(rng.integers(1, 100))
            cig.append((2, d))
            ref += d
            if d < 50:
                total += d
        cig.append((0, 10))
        total += 10
        if start + ref + 10 > CLEN:
            total -= sum(l for op, l in cig if op == 0) + sum(l for op, l in cig if op == 2 and l < 50)
            continue
        reads.append(dict(start=start, cigar=cig))
    bins, _, _ = _count(tmp_path, reads)
    assert bins["depth"].sum() == total


def test_gc_and_n_valid(tmp_path):
    seq = ("G" * 5000 + "a" * 5000           # bin 0: gc 0.5 (lower case counts)
           + "N" * 4000 + "C" * 6000          # bin 1: 6000 valid, gc 1
           + "n" * 10000                      # bin 2: all N
           + "AT" * 2500)                     # bin 3 (truncated): gc 0
    ref = _write_ref(tmp_path / "ref.fa", {"chr1": seq})
    bins, _, _ = _count(tmp_path, [dict(start=0, cigar=[(0, 100)])], ref=str(ref))
    assert bins["n_valid"].tolist() == [10000, 6000, 0, 5000]
    assert bins["gc"].iloc[0] == pytest.approx(0.5)
    assert bins["gc"].iloc[1] == pytest.approx(1.0)
    assert np.isnan(bins["gc"].iloc[2])
    assert bins["gc"].iloc[3] == pytest.approx(0.0)
    # no reference: gc NaN, n_valid = bin length
    bins, _, _ = _count(tmp_path, [dict(start=0, cigar=[(0, 100)])])
    assert bins["gc"].isna().all()
    assert bins["n_valid"].tolist() == [10000, 10000, 10000, 5000]


def test_schema_and_default_contigs(tmp_path):
    bam = _write_bam(tmp_path / "x.bam", [dict(start=0, cigar=[(0, 100)])],
                     contigs=(("chr1", CLEN), ("chrUn_x", 5000), ("chrX", 12000)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bins, hap, qc = count.count_bam(bam, cfg=schema.Config(bin_size=BIN))
    assert list(bins.columns) == schema.BINS_COLUMNS
    assert list(hap.columns) == schema.HAP_COLUMNS and len(hap) == 0
    assert bins["chrom"].unique().tolist() == ["chr1", "chrX"]
    assert bins["n_het"].isna().all()
    assert qc["x_ratio"] == 0.0 or qc["x_ratio"] is None
    assert qc["tag_mode"] == "none"
    assert count.default_contigs(["1", "2", "X", "MT", "GL000"]) == ["1", "2", "X"]
    with pytest.raises(ValueError):
        count.default_contigs(["scaffold1"])
    with pytest.raises(ValueError, match="not in the BAM header"):
        count.count_bam(bam, contigs=["chr7"])


def test_missing_index_and_cram_without_reference(tmp_path):
    bam = _write_bam(tmp_path / "noidx.bam", [dict(start=0, cigar=[(0, 100)])], index=False)
    with pytest.raises(FileNotFoundError, match="index"):
        count.count_bam(bam)
    (tmp_path / "x.cram").write_bytes(b"CRAM")
    with pytest.raises(ValueError, match="reference"):
        count.count_bam(tmp_path / "x.cram")


def test_auto_without_tags_or_vcf_warns(tmp_path):
    bam = _write_bam(tmp_path / "x.bam", [dict(start=0, cigar=[(0, 100)])])
    with pytest.warns(UserWarning, match="without haplotypes"):
        bins, hap, qc = count.count_bam(bam, cfg=schema.Config(bin_size=BIN))
    assert len(hap) == 0 and bins["n_h1"].sum() == 0


def test_auto_probe_not_fooled_by_untagged_start(tmp_path):
    """A BAM whose first > AUTO_PROBE_N alignments are untagged (het-poor telomere) but
    whose body carries HP tags is detected as tagged."""
    contigs = (("chr1", 1_000_000), ("chr2", 200_000))
    n_head = count.AUTO_PROBE_N + 500
    reads = [dict(start=i * 100, cigar=[(0, 100)]) for i in range(n_head)]  # 0 .. 250 kb
    reads += [dict(start=400_000 + i * 1_000, cigar=[(0, 100)],
                   tags=[("HP", 1 + i % 2), ("PS", 400_001)]) for i in range(500)]
    reads += [dict(tid=1, start=i * 1_000, cigar=[(0, 100)]) for i in range(150)]
    bam = _write_bam(tmp_path / "t.bam", reads, contigs=contigs)
    with pysam.AlignmentFile(str(bam)) as af:  # the old "first alignments" probe would miss it
        first = [r.has_tag("HP") for _, r in zip(range(count.AUTO_PROBE_N), af.fetch("chr1"))]
    assert not any(first)
    assert count._detect_tags(str(bam), None, ["chr1", "chr2"])
    bins, hap, qc = count.count_bam(bam, cfg=schema.Config(bin_size=BIN),
                                    contigs=["chr1", "chr2"])
    assert qc["tag_mode"] == "tags" and bins["n_h1"].sum() > 0
    # no tags anywhere: still "no tags"
    untagged = [dict(r, tags=[]) for r in reads]
    bam2 = _write_bam(tmp_path / "u.bam", untagged, contigs=contigs)
    assert not count._detect_tags(str(bam2), None, ["chr1", "chr2"])


def test_somatic_haplotype_tags(tmp_path):
    """String HP tags of LongPhase-S / LongPhase-TO: 1-1 and 2-1 count as their germline
    haplotype, 3 is left untagged (int("1-1") used to stop the count)."""
    reads = [dict(start=i * 100, cigar=[(0, 1000)], tags=[("HP", hp), ("PS", 7)])
             for i, hp in enumerate(["1", "1-1", "2", "2-1", "2-1", "3", 1, 2])]
    bins, hap, qc = _count(tmp_path, reads, tag_mode="tags")
    assert hap["n_h1"].sum() == pytest.approx(3)
    assert hap["n_h2"].sum() == pytest.approx(4)
    assert set(hap["ps"]) == {7}


# --------------------------------------------------------------------------- #
# haplotype assignment on hand-built reads
# --------------------------------------------------------------------------- #
def _vcf(tmp_path, rows, ps_field=True, name="p.vcf"):
    """rows: (pos1, ref, alt, gt, ps)"""
    p = tmp_path / name
    with open(p, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=%d>\n" % CLEN)
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for pos, ref, alt, gt, ps in rows:
            fmt, val = ("GT:PS", f"{gt}:{ps}") if ps_field else ("GT", gt)
            fh.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\t{fmt}\t{val}\n")
    return p


def test_vcf_voting_rules(tmp_path):
    refseq = list(_plain_ref())
    # hets (0-based): 100 A>G 0|1 ps1; 200 C>T 1|0 ps1; 300 G>A 0|1 ps1;
    #                 5000 T>C 0|1 ps2; 5100 A>C 0|1 ps2; plus non-SNV / unphased records
    for p0, b in ((100, "A"), (200, "C"), (300, "G"), (5000, "T"), (5100, "A")):
        refseq[p0] = b
    rows = [(101, "A", "G", "0|1", 1), (201, "C", "T", "1|0", 1), (301, "G", "A", "0|1", 1),
            (5001, "T", "C", "0|1", 2), (5101, "A", "C", "0|1", 2),
            (401, "A", "AT", "0|1", 1), (501, "A", "G", "0/1", 1), (601, "A", "G", "1|1", 1)]
    vcf = _vcf(tmp_path, rows)
    ref = "".join(refseq)

    def seq_with(start, length, subs):
        s = list(ref[start:start + length])
        for p0, b in subs.items():
            s[p0 - start] = b
        return "".join(s)

    reads = [
        # H2 at all three ps1 sites (G at 100 = ALT on H2; C at 200 = REF on H2; A at 300)
        dict(name="h2", start=0, cigar=[(0, 1000)], seq=seq_with(0, 1000, {100: "G", 200: "C", 300: "A"})),
        # H1 at 100 and 200, other base at 300 -> H1
        dict(name="h1", start=0, cigar=[(0, 1000)], seq=seq_with(0, 1000, {100: "A", 200: "T", 300: "C"})),
        # one H1, one H2 vote, third site deleted -> tie -> untagged
        dict(name="tie", start=0, cigar=[(0, 300), (2, 5), (0, 695)],
             seq=seq_with(0, 300, {100: "A", 200: "C"}) + ref[305:1000]),
        # sites in a soft clip do not vote; 300 votes H2 via ALT
        dict(name="clip", start=250, cigar=[(4, 250), (0, 750)],
             seq="T" * 250 + seq_with(250, 750, {300: "A"})),
        # spans both phase sets: 1 vote in ps1 (H1), 2 votes in ps2 (H2) -> ps2, H2
        dict(name="ps2", start=200, cigar=[(0, 5000)],
             seq=seq_with(200, 5000, {200: "T", 300: "T", 5000: "C", 5100: "C"})),
        # an insertion before the site shifts query coordinates correctly
        dict(name="ins", start=0, cigar=[(0, 50), (1, 7), (0, 950)],
             seq=ref[0:50] + "GGGGGGG" + seq_with(50, 950, {100: "G", 200: "C", 300: "A"})),
    ]
    bam = _write_bam(tmp_path / "v.bam", reads)
    task = count._Task(bam=str(bam), reference=None, vcf=str(vcf), vcf_sample=None,
                       contig="chr1", length=CLEN, bin_size=BIN, min_mapq=20, max_del=50,
                       tag_mode="vcf", hets=None, keep_per_read=True)
    res = count._count_contig(task)
    names = [r.query_name for r in pysam.AlignmentFile(str(bam)).fetch("chr1")]
    got = dict(zip(names, zip(res["hp"].tolist(), res["ps"].tolist())))
    assert got["h2"] == (2, 1)
    assert got["h1"] == (1, 1)
    assert got["tie"][0] == 0
    assert got["clip"] == (2, 1)
    assert got["ps2"] == (2, 2)
    assert got["ins"] == (2, 1)
    assert res["n_hets"] == 5  # indel, unphased and hom records skipped
    hets = count.load_phased_hets(str(vcf))["chr1"]
    assert hets.pos.tolist() == [100, 200, 300, 5000, 5100]
    assert bytes(hets.h1).decode() == "ATGTA" and bytes(hets.h2).decode() == "GCACC"


def test_vcf_without_ps_is_one_phase_set(tmp_path):
    vcf = _vcf(tmp_path, [(101, "A", "G", "0|1", 7), (20001, "A", "G", "0|1", 9)], ps_field=False)
    hets = count.load_phased_hets(str(vcf))["chr1"]
    assert hets.ps.tolist() == [count.PS_NONE, count.PS_NONE]


def test_tags_without_ps_take_ps_from_vcf(tmp_path):
    vcf = _vcf(tmp_path, [(601, "A", "G", "0|1", 11), (25001, "A", "G", "0|1", 22)])
    reads = [dict(start=0, cigar=[(0, 1000)], tags=[("HP", 1)]),               # mid 500 -> next het ps 11
             dict(start=10000, cigar=[(0, 2000)], tags=[("HP", 2)]),           # mid 11000 -> ps 22
             dict(start=30000, cigar=[(0, 2000)], tags=[("HP", 2)]),           # after last het -> 22
             dict(start=0, cigar=[(0, 2000)], tags=[("HP", 1), ("PS", 5)])]    # has PS
    bam = _write_bam(tmp_path / "t.bam", reads)
    with pytest.warns(UserWarning, match="lack PS"):
        bins, hap, qc = count.count_bam(bam, vcf=vcf, cfg=schema.Config(bin_size=BIN), tag_mode="tags")
    assert qc["tag_mode"] == "tags"
    rows = sorted(zip(hap["start"], hap["ps"], hap["n_h1"], hap["n_h2"]))
    assert rows == [(0, 5, 1.0, 0.0), (0, 11, 1.0, 0.0), (10000, 22, 0.0, 1.0), (30000, 22, 0.0, 1.0)]
    assert bins["n_h1"].sum() == 2 and bins["n_h2"].sum() == 2
    assert bins["n_het"].tolist() == [1.0, 0.0, 1.0, 0.0]
    # without a VCF: PS = 0 and a warning
    with pytest.warns(UserWarning, match="PS = 0"):
        _, hap, _ = count.count_bam(bam, cfg=schema.Config(bin_size=BIN), tag_mode="tags")
    assert sorted(hap["ps"].unique().tolist()) == [0, 5]


# --------------------------------------------------------------------------- #
# simulated BAM, both tag paths
# --------------------------------------------------------------------------- #
LOWMAPQ = ("chr2", 200_000, 300_000)


@pytest.fixture(scope="module")
def sim(tmp_path_factory):
    out = tmp_path_factory.mktemp("sim")
    return simulate_bam(out, contigs={"chr1": 1_500_000, "chr2": 2_000_000}, depth=20.0,
                        purity=0.7, phase_block_mean=200_000, indel_rate=0.002,
                        lowmapq_regions=[LOWMAPQ], seed=11)


@pytest.fixture(scope="module")
def counted(sim):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=sim["vcf"], tag_mode="tags")
        v = count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=sim["vcf"], tag_mode="vcf")
        a = count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=sim["vcf"])
    return dict(tags=t, vcf=v, auto=a)


def _task(sim, contig, mode):
    with pysam.AlignmentFile(str(sim["tumour_bam"])) as af:
        length = af.get_reference_length(contig)
    return count._Task(bam=str(sim["tumour_bam"]), reference=str(sim["ref"]), vcf=str(sim["vcf"]),
                       vcf_sample=None, contig=contig, length=length, bin_size=BIN, min_mapq=20,
                       max_del=50, tag_mode=mode, hets=None, keep_per_read=True)


def test_tag_paths_agree_per_molecule(sim):
    for contig in ("chr1", "chr2"):
        t = count._count_contig(_task(sim, contig, "tags"))
        v = count._count_contig(_task(sim, contig, "vcf"))
        tagged = t["hp"] > 0
        assert tagged.mean() > 0.95
        agree = (v["hp"][tagged] == t["hp"][tagged]) & (v["ps"][tagged] == t["ps"][tagged])
        assert agree.mean() >= 0.99, agree.mean()


def test_tag_paths_give_same_tables(counted):
    bt, ht, qt = counted["tags"]
    bv, hv, qv = counted["vcf"]
    assert qt["tag_mode"] == "tags" and qv["tag_mode"] == "vcf"
    assert counted["auto"][2]["tag_mode"] == "vcf"
    cols = ["chrom", "start", "end", "gc", "n_valid", "depth", "n_reads", "n_lowmapq", "n_het"]
    pd.testing.assert_frame_equal(bt[cols], bv[cols])
    m = ht.merge(hv, on=["chrom", "start", "end", "ps"], how="outer", suffixes=("_t", "_v")).fillna(0)
    diff = (m["n_h1_t"] - m["n_h1_v"]).abs().sum() + (m["n_h2_t"] - m["n_h2_v"]).abs().sum()
    total = m[["n_h1_t", "n_h2_t"]].to_numpy().sum()
    assert diff / total < 0.01
    assert abs(qt["tagged_fraction"] - qv["tagged_fraction"]) < 0.01


def test_auto_uses_the_vote_with_a_vcf_and_the_tags_without(sim, counted):
    """tag_mode="auto" (0.3.0): a phased VCF means wafel's own read vote, even though the
    BAM carries HP/PS tags; only without a VCF are the BAM's tags used."""
    ba, ha, qa = counted["auto"]
    bv, hv, qv = counted["vcf"]
    assert qa["tag_mode"] == "vcf"
    pd.testing.assert_frame_equal(ba, bv)
    pd.testing.assert_frame_equal(ha, hv)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bn, hn, qn = count.count_bam(sim["tumour_bam"], reference=sim["ref"])
    bt, ht, qt = counted["tags"]
    assert qn["tag_mode"] == "tags"
    pd.testing.assert_frame_equal(hn, ht)
    pd.testing.assert_frame_equal(bn[["n_h1", "n_h2"]], bt[["n_h1", "n_h2"]])


def _segment_stats(bins, hap, truth, phaselets):
    lo_c, lo_s, lo_e = LOWMAPQ
    excl = (bins["chrom"] == lo_c) & (bins["end"] > lo_s - 50_000) & (bins["start"] < lo_e + 50_000)
    flipped = dict(zip(zip(phaselets["chrom"], phaselets["ps"]), phaselets["flipped"]))
    hap = hap.copy()
    fl = np.array([flipped[(c, p)] for c, p in zip(hap["chrom"], hap["ps"])])
    hap["n_a"] = np.where(fl, hap["n_h2"], hap["n_h1"])
    hap["n"] = hap["n_h1"] + hap["n_h2"]
    rows = []
    for _, s in truth.iterrows():
        sel = (bins["chrom"] == s["chrom"]) & (bins["start"] >= s["start"]) & (bins["end"] <= s["end"]) & ~excl
        b = bins[sel]
        hsel = (hap["chrom"] == s["chrom"]) & (hap["start"] >= s["start"]) & (hap["end"] <= s["end"])
        h = hap[hsel & hap["start"].isin(b["start"])]
        rows.append(dict(depth=b["depth"].sum() / (b["end"] - b["start"]).sum(),
                         n_reads=b["n_reads"].sum(), n_a=h["n_a"].sum(), n=h["n"].sum()))
    return pd.DataFrame(rows)


@pytest.mark.parametrize("mode", ["tags", "vcf"])
def test_depth_and_haplotype_fraction_match_truth(sim, counted, mode):
    bins, hap, _ = counted[mode]
    truth = sim["truth_segments"]
    st = _segment_stats(bins, hap, truth, sim["truth_phaselets"])
    # depth relative to the first (neutral) segment; SE from molecule counts with
    # kappa ~ E[L^2]/E[L]^2 ~ 1.07 for sigma = 0.25 (use 1.2 to be safe)
    obs = st["depth"] / st["depth"].iloc[0]
    exp = truth["exp_depth"] / truth["exp_depth"].iloc[0]
    se = obs * np.sqrt(1.2 / st["n_reads"] + 1.2 / st["n_reads"].iloc[0])
    z = (obs - exp) / se
    assert (z.abs() < 4).all(), pd.DataFrame(dict(obs=obs, exp=exp, z=z))
    # parental-A fraction after orienting phase sets with the truth
    fa = st["n_a"] / st["n"]
    se = np.sqrt(truth["exp_frac_a"] * (1 - truth["exp_frac_a"]) / st["n"])
    z = (fa - truth["exp_frac_a"]) / se
    assert (z.abs() < 4).all(), pd.DataFrame(dict(obs=fa, exp=truth["exp_frac_a"], z=z))
    # the subclonal segment (expected 0.574, ~5.8 SE from 0.5) is distinguishable from balanced
    sub = truth.index[truth["frac2"] > 0][0]
    assert fa.iloc[sub] - 0.5 > 3 * se.iloc[sub]


def test_lowmapq_region(sim, counted):
    bins = counted["tags"][0]
    c, s, e = LOWMAPQ
    inside = (bins["chrom"] == c) & (bins["start"] >= s + 20_000) & (bins["end"] <= e - 20_000)
    assert (bins.loc[inside, "n_lowmapq"] > 0).all()
    assert (bins.loc[inside, "depth"] == 0).all()
    assert counted["tags"][2]["n_lowmapq"] == bins["n_lowmapq"].sum() > 0


def test_qc_fields(counted):
    qc = counted["tags"][2]
    for k in ("n_alignments_used", "n_lowmapq", "n_molecules", "tagged_fraction", "tag_mode",
              "read_length_mean", "read_length_n50", "mean_depth", "contig_mean_depth",
              "x_ratio", "y_ratio", "n_phase_sets", "bin_size", "min_mapq"):
        assert k in qc
    assert 13_000 < qc["read_length_mean"] < 17_000
    assert qc["x_ratio"] is None and qc["y_ratio"] is None
    assert qc["tagged_fraction"] > 0.95
    import json
    json.dumps(qc)


def test_threads_identical(sim, counted):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b2, h2, q2 = count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=sim["vcf"],
                                     tag_mode="vcf", threads=2)
    b1, h1, q1 = counted["vcf"]
    pd.testing.assert_frame_equal(b1, b2)
    pd.testing.assert_frame_equal(h1, h2)
    assert q1 == q2


def test_cram_gives_same_bins(sim, counted, tmp_path):
    cram = tmp_path / "t.cram"
    pysam.view("-C", "-T", str(sim["ref"]), "-o", str(cram), str(sim["tumour_bam"]),
               catch_stdout=False)
    pysam.index(str(cram))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bc, hc, _ = count.count_bam(cram, reference=sim["ref"], vcf=sim["vcf"], tag_mode="tags")
    pd.testing.assert_frame_equal(bc, counted["tags"][0])
    pd.testing.assert_frame_equal(hc, counted["tags"][1])


def test_unindexed_vcf_preloaded(sim, counted, tmp_path):
    import gzip
    import shutil
    plain = tmp_path / "plain.vcf"
    with gzip.open(sim["vcf"], "rb") as src, open(plain, "wb") as dst:
        shutil.copyfileobj(src, dst)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b, h, _ = count.count_bam(sim["tumour_bam"], reference=sim["ref"], vcf=plain, tag_mode="vcf")
    pd.testing.assert_frame_equal(b, counted["vcf"][0])
    pd.testing.assert_frame_equal(h, counted["vcf"][1])


def test_vcf_filter_pass_only(tmp_path):
    """Records with FILTER other than PASS / '.' (Clair3 RefCall, LowQual) are ignored for
    voting and n_het by default, and used with vcf_pass_only=False."""
    p = tmp_path / "f.vcf"
    rows = [(101, "PASS", "1|0"), (2001, ".", "0|1"), (5001, "RefCall", "1|0"),
            (12001, "LowQual", "0|1"), (15001, "LowQual;RefCall", "1|0")]
    with open(p, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=%d>\n" % CLEN)
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for pos, filt, gt in rows:
            fh.write(f"chr1\t{pos}\t.\tA\tC\t50\t{filt}\t.\tGT:PS\t{gt}:1\n")
    hets = count.load_phased_hets(str(p))["chr1"]
    assert list(hets.pos) == [100, 2000]
    assert list(count.load_phased_hets(str(p), pass_only=False)["chr1"].pos) == [100, 2000, 5000, 12000, 15000]
    # a read covering only the LowQual het at 12000 (ALT C on H2) is tagged only without the filter
    read = dict(start=11_900, cigar=[(0, 200)], seq="A" * 100 + "C" + "A" * 99)
    bam = _write_bam(tmp_path / "f.bam", [read])
    cfg = schema.Config(bin_size=BIN)
    with pytest.warns(UserWarning, match="no molecule could be haplotagged"):
        b1, h1, _ = count.count_bam(bam, vcf=p, cfg=cfg, tag_mode="vcf")
    b2, h2, _ = count.count_bam(bam, vcf=p, cfg=cfg, tag_mode="vcf", vcf_pass_only=False)
    assert b1["n_h1"].sum() + b1["n_h2"].sum() == 0 and b2["n_h2"].sum() == 1.0
    assert b1["n_het"].sum() == 2 and b2["n_het"].sum() == 5
