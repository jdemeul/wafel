import gzip
import json
from dataclasses import dataclass

import numpy as np
import pandas as pd
import pytest

from wafel import io, schema


def _bins(n=5):
    rng = np.random.default_rng(0)
    df = pd.DataFrame({
        "chrom": ["1"] * 3 + ["X"] * (n - 3),  # numeric-looking chromosome names
        "start": np.arange(n, dtype=np.int64) * 10_000,
        "end": np.arange(1, n + 1, dtype=np.int64) * 10_000,
        "gc": rng.random(n),
        "n_valid": np.full(n, 10_000, np.int64),
        "depth": rng.integers(0, 400_000, n),
        "n_reads": rng.random(n) * 30,
        "n_lowmapq": rng.integers(0, 3, n),
        "n_h1": rng.random(n) * 10,
        "n_h2": rng.random(n) * 10,
        "n_het": [np.nan, 1.0, 2.0, 3.0, 4.0][:n],
    })[schema.BINS_COLUMNS]
    df["expected"] = rng.random(n)
    df["ratio"] = rng.random(n)
    df["mask"] = [True, False, False, True, False][:n]
    return df


def _check_roundtrip(df, path):
    io.write_table(df, path)
    back = io.read_table(path)
    assert list(back.columns) == list(df.columns)
    pd.testing.assert_frame_equal(back, df, check_dtype=False, check_exact=False, rtol=1e-12)
    for c in io.INT_COLUMNS:
        if c in back:
            assert back[c].dtype == np.int64
    for c in io.BOOL_COLUMNS:
        if c in back:
            assert back[c].dtype == bool
    if "chrom" in back:
        assert all(isinstance(x, str) for x in back["chrom"])
    return back


@pytest.mark.parametrize("suffix", [".tsv", ".tsv.gz"])
def test_bins_roundtrip(tmp_path, suffix):
    df = _bins()
    back = _check_roundtrip(df, tmp_path / f"bins{suffix}")
    assert back["chrom"].iloc[0] == "1"
    assert np.isnan(back["n_het"].iloc[0])
    if suffix.endswith(".gz"):
        with gzip.open(tmp_path / f"bins{suffix}", "rt") as fh:
            assert fh.readline().rstrip("\n").split("\t") == list(df.columns)


def test_hap_roundtrip(tmp_path):
    df = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 10_000], "end": [10_000, 20_000],
                       "ps": [123, 0], "n_h1": [1.5, 0.0], "n_h2": [2.0, 3.25]})[schema.HAP_COLUMNS]
    _check_roundtrip(df, tmp_path / "hap.tsv.gz")


def test_segments_pieces_calls_solutions_roundtrip(tmp_path):
    seg = pd.DataFrame({
        "segment_id": [0, 1], "chrom": ["chr1", "chr2"], "start": [0, 0],
        "end": [1_000_000, 500_000], "n_bins": [100, 50], "n_reads": [1000.5, 400.0],
        "r": [1.0, 0.7], "se_r": [0.01, 0.02], "n_tagged": [900.0, 10.0], "n_pieces": [3, 1],
        "tag_frac": [0.9, 0.025], "phased": [True, False], "b": [0.6, np.nan],
        "se_b": [0.01, np.nan], "lrt_balanced": [50.0, 0.0], "normal_cn": [2, 2],
        "n_reads_normal": [np.nan, 380.0], "p_balanced": [1e-9, 1.0], "desert": [False, True]})[schema.SEGMENT_COLUMNS]
    _check_roundtrip(seg, tmp_path / "segments.tsv")
    pieces = pd.DataFrame({"segment_id": [0, 0], "chrom": ["chr1", "chr1"], "start": [0, 5],
                           "end": [5, 10], "ps": [1, 2], "n_h1": [3.0, 4.0],
                           "n_h2": [1.0, 2.0]})[schema.PIECE_COLUMNS]
    _check_roundtrip(pieces, tmp_path / "pieces.tsv.gz")
    calls = seg.copy()
    for c in schema.CALL_COLUMNS:
        calls[c] = 0.5
    calls["call"] = ["clonal", "subclonal"]
    calls["flags"] = ["", "balanced;low_conf"]
    calls["n_maj2"] = [np.nan, 2.0]
    calls["n_maj1"] = [1.0, np.nan]        # alleles unknown: only the totals
    calls["n_tot1"] = [2.0, 3.0]
    back = _check_roundtrip(calls, tmp_path / "calls.tsv")
    assert back["desert"].dtype == bool and back["desert"].iloc[1]
    assert back["flags"].iloc[0] == ""
    sol = pd.DataFrame({"rank": [1, 2], "purity": [0.7, 0.35], "ploidy": [2.1, 4.2],
                        "psi": [2.1, 4.2], "distance": [0.1, 0.2],
                        "goodness_of_fit": [98.0, 95.0], "frac_subclonal": [0.1, 0.2],
                        "frac_homdel": [0.0, 0.0], "frac_loh": [0.1, 0.1], "n_segments": [10, 10],
                        "wgd": [False, True], "flags": ["", "close"]})[schema.SOLUTION_COLUMNS]
    _check_roundtrip(sol, tmp_path / "solutions.tsv")


def test_int_column_with_missing_raises(tmp_path):
    p = tmp_path / "x.tsv"
    p.write_text("chrom\tstart\tend\nchr1\t\t5\n")
    with pytest.raises(ValueError, match="start"):
        io.read_table(p)


SEVERUS_VCF = """##fileformat=VCFv4.2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="x">
##INFO=<ID=END,Number=1,Type=Integer,Description="x">
##INFO=<ID=WEIRD,Number=.,Type=String,Description="odd header pysam may dislike">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOUR
chr1\t1001\tsev_del1\tN\t<DEL>\t60\tPASS\tPRECISE;SVTYPE=DEL;SVLEN=-4000;END=5001\tGT\t0/1
chr2\t20001\tsev_bnd1\tN\tN]chr5:12345]\t60\tPASS\tSVTYPE=BND\tGT\t0/1
chr5\t12345\tsev_bnd2\tN\t[chr2:20001[N\t60\tPASS\tSVTYPE=BND\tGT\t0/1
chr3\t501\tsniff_tra\tN\t<TRA>\t60\tPASS\tSVTYPE=TRA;CHR2=chr7;END=9001\tGT\t0/1
chr1\t7001\tins\tN\t<INS>\t60\tPASS\tSVTYPE=INS;END=7001\tGT\t0/1
chr10\t101\tdup\tN\t<DUP>\t60\tPASS\tSVTYPE=DUP;END=301\tGT\t0/1
"""


@pytest.mark.parametrize("compressed", [False, True])
def test_breakpoints_vcf(tmp_path, compressed):
    import pysam
    p = tmp_path / "sv.vcf"
    p.write_text(SEVERUS_VCF)
    if compressed:
        p = pysam.tabix_compress(str(p), str(p) + ".gz")  # bgzip
        p = tmp_path / "sv.vcf.gz"
    bp = io.read_breakpoints(p)
    assert list(bp.columns) == ["chrom", "pos"]
    got = list(zip(bp["chrom"], bp["pos"]))
    expected = [("chr1", 1000), ("chr1", 5000), ("chr1", 7000), ("chr2", 20000),
                ("chr3", 500), ("chr5", 12344), ("chr7", 9000), ("chr10", 100), ("chr10", 300)]
    assert got == expected  # deduplicated (BND pair), natural chromosome order
    assert bp["pos"].dtype == np.int64


def test_breakpoints_bed(tmp_path):
    p = tmp_path / "bp.bed"
    p.write_text("track name=x\nchr2\t100\t200\tfoo\nchr1\t50\t60\nchr1\t60\t70\n")
    bp = io.read_breakpoints(p)
    assert list(zip(bp["chrom"], bp["pos"])) == [("chr1", 50), ("chr1", 60), ("chr1", 70),
                                                 ("chr2", 100), ("chr2", 200)]


def test_breakpoints_bad_extension(tmp_path):
    p = tmp_path / "bp.txt"
    p.write_text("x")
    with pytest.raises(ValueError):
        io.read_breakpoints(p)


@dataclass
class _DC:
    a: int
    b: np.ndarray


def test_write_json(tmp_path):
    obj = {"i": np.int64(3), "f": np.float32(0.5), "b": np.bool_(True), "arr": np.arange(3),
           "dc": _DC(1, np.array([1.5])), "cfg": schema.Config(), "none": None,
           "nanf": np.float64("nan")}
    p = tmp_path / "x.json"
    io.write_json(obj, p)
    back = json.loads(p.read_text())
    assert back["i"] == 3 and back["f"] == 0.5 and back["b"] is True
    assert back["arr"] == [0, 1, 2] and back["dc"] == {"a": 1, "b": [1.5]}
    assert back["cfg"]["bin_size"] == schema.Config().bin_size
    with pytest.raises(TypeError):
        io.write_json({"x": object()}, tmp_path / "y.json")


def test_write_json_is_strict(tmp_path):
    obj = {"a": float("nan"), "b": [float("inf"), -float("inf"), 1.0], "c": {"d": np.float64("nan")},
           "e": np.array([np.nan, 2.0])}
    p = tmp_path / "s.json"
    io.write_json(obj, p)
    text = p.read_text()
    assert "NaN" not in text and "Infinity" not in text
    back = json.loads(text, parse_constant=lambda c: pytest.fail(f"non-strict token {c}"))
    assert back == {"a": None, "b": [None, None, 1.0], "c": {"d": None}, "e": [None, 2.0]}


def test_new_columns_round_trip(tmp_path):
    df = pd.DataFrame({"chrom": ["chr1", "chrX"], "start": [0, 10], "end": [10, 20],
                       "desert": [True, False], "confident": [False, True], "flip": [True, False],
                       "n_tot1": [3.0, 1.0], "n_tot2": [np.nan, 2.0], "n_reads_normal": [np.nan, 5.0],
                       "p_balanced": [1.0, 1e-12], "n_maj1": [np.nan, 1.0], "flags": ["roh;total_only", ""]})
    p = tmp_path / "t.tsv.gz"
    io.write_table(df, p)
    back = io.read_table(p)
    for c in ("desert", "confident", "flip"):
        assert back[c].dtype == bool
    pd.testing.assert_frame_equal(back, df, check_dtype=False)
