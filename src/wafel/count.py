"""Count a long-read BAM/CRAM into fixed-width bins and haplotype tables.

``count_bam`` turns alignments into the two tables every later step works on
(docs/DESIGN.md section 4.1):

* ``bins`` (``schema.BINS_COLUMNS``): per fixed-width bin, reference GC and valid
  bases, aligned bases (``depth``), weighted molecules by midpoint (``n_reads``),
  low-MAPQ alignments, haplotagged molecules and phased hets.
* ``hap`` (``schema.HAP_COLUMNS``): per (bin, phase set), haplotagged molecules.

Each alignment is one draw of one molecule. It is placed at its reference midpoint
and weighted by the fraction of the read it covers,
``w = query_alignment_length / infer_read_length()``, so that the primary and
supplementary pieces of a split read add up to one molecule.

Haplotypes come from HP/PS tags (``tag_mode="tags"``) or from a vote over the phased
heterozygous SNVs of a VCF (``tag_mode="vcf"``); ``tag_mode="auto"`` takes the vote
whenever a VCF is given and the tags otherwise. The per-read Python loop only
collects pysam attributes into flat arrays; walking CIGARs, adding bases to bins
and voting at het sites happen in numba kernels on chunks of alignments.
"""
from __future__ import annotations

import gzip
import math
import os
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path

import numba
import numpy as np
import pandas as pd
import pysam

from .schema import BINS_COLUMNS, HAP_COLUMNS, Config

# --------------------------------------------------------------------------- #
# constants
# --------------------------------------------------------------------------- #
#: SAM flags that exclude an alignment: unmapped, secondary, QC-fail, duplicate
SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400
#: supplementary flag (excluded from read-length statistics only)
FLAG_SUPPLEMENTARY = 0x800
#: alignments inspected by tag_mode="auto" to decide whether the BAM carries HP tags
AUTO_PROBE_N = 2_000
#: ... taken from this many contigs (the first ones with reads) ...
AUTO_PROBE_CONTIGS = 4
#: ... at these fractions of each contig's length (start last: telomeres are het-poor) ...
AUTO_PROBE_SITES = (0.5, 0.25, 0.75, 0.0)
#: ... with at least this many per site, so a probe is never a handful of reads
AUTO_PROBE_MIN_PER_SITE = 50
#: flush a chunk of collected alignments to the numba kernels at this many reads ...
CHUNK_READS = 20_000
#: ... or at this many collected query bases (bounds memory in "vcf" mode)
CHUNK_BASES = 64_000_000
#: reference is read in windows of this many bins (bounds memory on 250 Mb contigs)
REF_CHUNK_BINS = 1_000
#: phase set assigned to molecules / hets with no phase-set information
PS_NONE = 0
#: VCF FILTER values of usable hets (with vcf_pass_only): PASS, or no filter applied
PASS_FILTERS = frozenset({"PASS", "."})

# CIGAR operation codes (SAM spec order)
_M, _I, _D, _N, _S, _EQ, _X = 0, 1, 2, 3, 4, 7, 8

_AUTOSOMES = [str(i) for i in range(1, 23)]
_PRIMARY = _AUTOSOMES + ["X", "Y"]


# --------------------------------------------------------------------------- #
# numba kernels
# --------------------------------------------------------------------------- #
@numba.njit(cache=True, nogil=True)
def _add_interval(depth, a, b, bin_size):
    """Add the bases of reference interval [a, b) to the bins they fall in."""
    n_bins = depth.shape[0]
    i = a // bin_size
    while a < b and i < n_bins:
        bin_end = (i + 1) * bin_size
        e = b if b < bin_end else bin_end
        depth[i] += e - a
        a = e
        i += 1


@numba.njit(cache=True, nogil=True)
def _accumulate_depth(r_start, cig_off, cig_op, cig_len, bin_size, max_del, depth):
    """Add each alignment's covered reference bases to ``depth``.

    M/=/X blocks are covered; deletions shorter than ``max_del`` are covered (they
    are bridged so the surrounding blocks merge); longer deletions and N are gaps.
    Insertions, clips and padding do not touch the reference.
    """
    for k in range(r_start.shape[0]):
        pos = r_start[k]
        run_start = -1  # start of the current covered run, -1 when none is open
        for j in range(cig_off[k], cig_off[k + 1]):
            op = cig_op[j]
            ln = cig_len[j]
            if op == _M or op == _EQ or op == _X or (op == _D and ln < max_del):
                if run_start < 0:
                    run_start = pos
                pos += ln
            elif op == _D or op == _N:
                if run_start >= 0:
                    _add_interval(depth, run_start, pos, bin_size)
                    run_start = -1
                pos += ln
        if run_start >= 0:
            _add_interval(depth, run_start, pos, bin_size)


@numba.njit(cache=True, nogil=True)
def _vote_haplotypes(r_start, r_end, cig_off, cig_op, cig_len, seq_off, seq,
                     var_pos, var_h1, var_h2, var_ps, out_hp, out_ps):
    """Assign each alignment a haplotype by voting over the phased hets it covers.

    A site votes H1 (H2) when the read base equals the allele on H1 (H2); other
    bases, deletions and clipped positions do not vote. The vote is restricted to
    the phase set with most voting sites on the read (first such set on ties); the
    majority haplotype wins, ties and zero votes leave the read untagged (hp = 0).
    """
    n_var = var_pos.shape[0]
    for k in range(r_start.shape[0]):
        out_hp[k] = 0
        out_ps[k] = 0
        if seq_off[k + 1] == seq_off[k]:
            continue  # no stored sequence
        lo = np.searchsorted(var_pos, r_start[k])
        hi = np.searchsorted(var_pos, r_end[k])
        if hi <= lo:
            continue
        m = hi - lo
        ps_list = np.empty(m, dtype=np.int64)
        c1 = np.zeros(m, dtype=np.int64)
        c2 = np.zeros(m, dtype=np.int64)
        n_ps = 0
        j = lo
        pos = r_start[k]
        q = seq_off[k]
        for c in range(cig_off[k], cig_off[k + 1]):
            if j >= hi:
                break
            op = cig_op[c]
            ln = cig_len[c]
            if op == _M or op == _EQ or op == _X:
                end = pos + ln
                while j < hi and var_pos[j] < end:
                    if var_pos[j] >= pos:
                        base = seq[q + (var_pos[j] - pos)]
                        h = 0
                        if base == var_h1[j]:
                            h = 1
                        elif base == var_h2[j]:
                            h = 2
                        if h > 0:
                            ps = var_ps[j]
                            slot = -1
                            for t in range(n_ps):
                                if ps_list[t] == ps:
                                    slot = t
                                    break
                            if slot < 0:
                                slot = n_ps
                                ps_list[slot] = ps
                                n_ps += 1
                            if h == 1:
                                c1[slot] += 1
                            else:
                                c2[slot] += 1
                    j += 1
                pos = end
                q += ln
            elif op == _D or op == _N:
                pos += ln
                while j < hi and var_pos[j] < pos:
                    j += 1  # sites inside a deletion / skip do not vote
            elif op == _I or op == _S:
                q += ln
        best = -1
        best_n = 0
        for t in range(n_ps):
            if c1[t] + c2[t] > best_n:
                best_n = c1[t] + c2[t]
                best = t
        if best >= 0 and c1[best] != c2[best]:
            out_hp[k] = 1 if c1[best] > c2[best] else 2
            out_ps[k] = ps_list[best]


# --------------------------------------------------------------------------- #
# inputs: contigs, index, VCF
# --------------------------------------------------------------------------- #
def _open_alignments(bam: str, reference: str | None) -> pysam.AlignmentFile:
    path = Path(bam)
    if not path.exists():
        raise FileNotFoundError(f"alignment file not found: {bam}")
    is_cram = path.suffix.lower() == ".cram"
    if is_cram and reference is None:
        raise ValueError(f"{bam}: CRAM input needs the reference FASTA (reference=...)")
    kw = {"reference_filename": str(reference)} if (is_cram and reference) else {}
    af = pysam.AlignmentFile(str(path), "rc" if is_cram else "rb", **kw)
    try:
        has_index = af.has_index()
    except (ValueError, AttributeError):
        has_index = False
    if not has_index:
        af.close()
        raise FileNotFoundError(f"{bam}: no index found (.bai/.csi/.crai); "
                                f"create one with `samtools index {bam}`")
    return af


def default_contigs(names: list[str]) -> list[str]:
    """Primary chromosomes present in ``names`` (chr1..chr22, chrX, chrY or 1..Y)."""
    present = set(names)
    for prefix in ("chr", ""):
        found = [prefix + c for c in _PRIMARY if prefix + c in present]
        if found:
            return found
    raise ValueError("no primary chromosomes (chr1..chrY or 1..Y) in the BAM header; "
                     "pass contigs=[...] explicitly")


def _strip_chr(c: str) -> str:
    return c[3:] if c.lower().startswith("chr") else c


@dataclass
class PhasedHets:
    """Phased heterozygous SNVs of one contig (0-based, sorted by position)."""
    pos: np.ndarray   # int64
    h1: np.ndarray    # uint8 ASCII base on haplotype 1
    h2: np.ndarray    # uint8 ASCII base on haplotype 2
    ps: np.ndarray    # int64 phase set

    @classmethod
    def empty(cls) -> "PhasedHets":
        return cls(np.zeros(0, np.int64), np.zeros(0, np.uint8),
                   np.zeros(0, np.uint8), np.zeros(0, np.int64))


def _vcf_is_indexed(vcf: str) -> bool:
    return any(os.path.exists(vcf + ext) for ext in (".tbi", ".csi"))


def _text_opener(path: str):
    """gzip.open for (b)gzipped files, open otherwise."""
    with open(path, "rb") as fh:
        return gzip.open if fh.read(2) == b"\x1f\x8b" else open


def _vcf_header_samples(vcf: str) -> list[str]:
    opener = _text_opener(vcf)
    with opener(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise ValueError(f"{vcf}: no #CHROM header line")


def _sample_column(vcf: str, sample: str | None) -> tuple[int, list[str]]:
    """Index (0-based, among sample columns) of the sample to read, and warnings."""
    samples = _vcf_header_samples(vcf)
    if not samples:
        raise ValueError(f"{vcf}: VCF has no sample columns (genotypes needed)")
    if sample is None:
        msgs = []
        if len(samples) > 1:
            msgs.append(f"{vcf}: {len(samples)} samples; using the first ({samples[0]}); "
                        "set vcf_sample to choose")
        return 0, msgs
    if sample not in samples:
        raise ValueError(f"{vcf}: sample {sample!r} not in {samples}")
    return samples.index(sample), []


def _filter_ok(value: str) -> bool:
    """FILTER is PASS or missing ('.'); anything else (RefCall, LowQual, ...) is not."""
    return value in PASS_FILTERS


def _parse_hp(value) -> int:
    """Germline haplotype of an HP tag; 0 for anything but haplotype 1 or 2.

    LongPhase-S and LongPhase-TO write strings: ``1-1`` (``2-1``) marks a read with somatic
    variants on germline haplotype 1 (2), ``3`` one whose germline haplotype is unknown."""
    head = str(value).split("-", 1)[0]
    return int(head) if head in ("1", "2") else 0


def _parse_het_lines(lines, sample_idx: int, contig_filter: str | None = None,
                     pass_only: bool = True) -> dict[str, PhasedHets]:
    """Parse VCF data lines into per-contig phased het SNVs (PASS / missing FILTER
    only when ``pass_only``)."""
    acc: dict[str, list] = {}
    for line in lines:
        if not line or line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        chrom = f[0]
        if contig_filter is not None and chrom != contig_filter:
            continue
        if pass_only and not _filter_ok(f[6]):
            continue
        ref, alt = f[3].upper(), f[4].upper()
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
            continue
        keys = f[8].split(":")
        vals = f[9 + sample_idx].split(":")
        try:
            gt = vals[keys.index("GT")]
        except (ValueError, IndexError):
            continue
        if gt == "0|1":
            h1, h2 = ref, alt
        elif gt == "1|0":
            h1, h2 = alt, ref
        else:
            continue  # unphased, homozygous, missing or multi-allelic
        ps = PS_NONE
        if "PS" in keys:
            i = keys.index("PS")
            if i < len(vals) and vals[i] not in (".", ""):
                ps = int(vals[i])
        acc.setdefault(chrom, []).append((int(f[1]) - 1, ord(h1), ord(h2), ps))
    out = {}
    for chrom, rows in acc.items():
        a = np.array(rows, dtype=np.int64)
        order = np.argsort(a[:, 0], kind="stable")
        a = a[order]
        keep = np.ones(len(a), bool)
        keep[1:] = a[1:, 0] != a[:-1, 0]  # duplicated positions: keep the first
        a = a[keep]
        out[chrom] = PhasedHets(a[:, 0].copy(), a[:, 1].astype(np.uint8),
                                a[:, 2].astype(np.uint8), a[:, 3].copy())
    return out


def load_phased_hets(vcf: str, contig: str | None = None, sample: str | None = None,
                     pass_only: bool = True) -> dict[str, PhasedHets]:
    """Phased het SNVs (single-base REF and ALT, GT 0|1 or 1|0) of a VCF.

    For ``0|1`` the ALT allele is on haplotype 2, for ``1|0`` on haplotype 1. Phase
    sets come from FORMAT/PS; records without one share phase set ``PS_NONE`` (0),
    i.e. one phase set per contig. With ``contig`` and a tabix/CSI index only that
    contig is read. Positions are 0-based.
    """
    vcf = str(vcf)
    for m in _sample_column(vcf, sample)[1]:
        warnings.warn(m, stacklevel=2)
    return _load_hets(vcf, contig, sample, pass_only)


def _load_hets(vcf: str, contig: str | None, sample: str | None,
               pass_only: bool = True) -> dict[str, PhasedHets]:
    """:func:`load_phased_hets` without warnings (safe to call in worker processes)."""
    idx, _ = _sample_column(vcf, sample)
    if contig is not None and _vcf_is_indexed(vcf):
        with pysam.TabixFile(vcf) as tbx:
            if contig not in tbx.contigs:
                return {}
            return _parse_het_lines(tbx.fetch(contig), idx, pass_only=pass_only)
    with _text_opener(vcf)(vcf, "rt") as fh:
        return _parse_het_lines(fh, idx, contig_filter=contig, pass_only=pass_only)


# --------------------------------------------------------------------------- #
# reference
# --------------------------------------------------------------------------- #
def _reference_bins(fasta: pysam.FastaFile, contig: str, length: int, bin_size: int
                    ) -> tuple[np.ndarray, np.ndarray]:
    """GC fraction of non-N bases and number of non-N bases per bin."""
    n_bins = math.ceil(length / bin_size)
    gc = np.full(n_bins, np.nan)
    n_valid = np.zeros(n_bins, np.int64)
    step = REF_CHUNK_BINS * bin_size
    for s in range(0, length, step):
        e = min(s + step, length)
        seq = np.frombuffer(fasta.fetch(contig, s, e).encode("ascii"), np.uint8) & 0xDF
        if seq.size != e - s:
            raise ValueError(f"reference {contig}:{s}-{e} returned {seq.size} bases")
        idx = (np.arange(s, e) // bin_size) - s // bin_size
        nb = idx[-1] + 1
        valid = np.bincount(idx, weights=(seq != ord("N")), minlength=nb)
        gcn = np.bincount(idx, weights=((seq == ord("G")) | (seq == ord("C"))), minlength=nb)
        b0 = s // bin_size
        n_valid[b0:b0 + nb] = valid.astype(np.int64)
        with np.errstate(invalid="ignore", divide="ignore"):
            gc[b0:b0 + nb] = np.where(valid > 0, gcn / np.maximum(valid, 1), np.nan)
    return gc, n_valid


# --------------------------------------------------------------------------- #
# per-contig worker
# --------------------------------------------------------------------------- #
@dataclass
class _Task:
    bam: str
    reference: str | None
    vcf: str | None
    vcf_sample: str | None
    contig: str
    length: int
    bin_size: int
    min_mapq: int
    max_del: int
    tag_mode: str           # resolved: "tags" | "vcf" | "none"
    hets: PhasedHets | None  # preloaded (unindexed VCF) or None (fetch in worker)
    keep_per_read: bool = False
    vcf_pass_only: bool = True


class _Chunk:
    """Flat per-alignment arrays collected by the Python loop."""

    def __init__(self, need_seq: bool):
        self.need_seq = need_seq
        self.start: list[int] = []
        self.end: list[int] = []
        self.cig: list[tuple[int, int]] = []
        self.cig_n: list[int] = []
        self.seqs: list[bytes] = []
        self.n_bases = 0

    def __len__(self) -> int:
        return len(self.start)

    def full(self) -> bool:
        return len(self.start) >= CHUNK_READS or self.n_bases >= CHUNK_BASES


def _count_contig(task: _Task) -> dict:
    """Count one contig. Returns arrays and messages (workers do not warn)."""
    msgs: list[str] = []
    bs = task.bin_size
    n_bins = math.ceil(task.length / bs)

    hets = task.hets
    if hets is None and task.vcf is not None:
        hets = _load_hets(task.vcf, task.contig, task.vcf_sample, task.vcf_pass_only).get(
            task.contig, PhasedHets.empty())
    if hets is None:
        hets = PhasedHets.empty()

    if task.reference is not None:
        fa = pysam.FastaFile(task.reference)
        if task.contig not in fa.references:
            raise ValueError(f"contig {task.contig} not in reference {task.reference}")
        ref_len = fa.get_reference_length(task.contig)
        if ref_len != task.length:
            raise ValueError(f"contig {task.contig}: BAM header length {task.length} "
                             f"!= reference length {ref_len}")
        gc, n_valid = _reference_bins(fa, task.contig, task.length, bs)
        fa.close()
    else:
        gc = np.full(n_bins, np.nan)
        n_valid = np.minimum(np.arange(1, n_bins + 1) * bs, task.length) - np.arange(n_bins) * bs

    depth = np.zeros(n_bins, np.int64)
    n_reads = np.zeros(n_bins)
    n_lowmapq = np.zeros(n_bins, np.int64)
    n_h = np.zeros((3, n_bins))
    tag_bin: list[np.ndarray] = []
    tag_ps: list[np.ndarray] = []
    tag_hp: list[np.ndarray] = []
    tag_w: list[np.ndarray] = []
    read_lengths: list[int] = []
    per_read_hp: list[np.ndarray] = []
    per_read_ps: list[np.ndarray] = []
    n_used = 0
    n_low = 0
    hp_no_ps = 0
    hp_bad = 0

    mode = task.tag_mode
    need_seq = mode == "vcf" and hets.pos.size > 0

    af = _open_alignments(task.bam, task.reference)

    def flush(ch: _Chunk, mids: list[int], ws: list[float], hps: list[int], pss: list[int]):
        if not len(ch):
            return
        r_start = np.asarray(ch.start, np.int64)
        r_end = np.asarray(ch.end, np.int64)
        cig = np.asarray(ch.cig, np.int64).reshape(-1, 2)
        cig_off = np.zeros(len(ch) + 1, np.int64)
        np.cumsum(np.asarray(ch.cig_n, np.int64), out=cig_off[1:])
        cig_op = cig[:, 0].copy()
        cig_len = cig[:, 1].copy()
        _accumulate_depth(r_start, cig_off, cig_op, cig_len, bs, task.max_del, depth)
        mid_bin = np.asarray(mids, np.int64) // bs
        w = np.asarray(ws, float)
        np.add.at(n_reads, mid_bin, w)
        if mode == "vcf":
            hp = np.zeros(len(ch), np.int64)
            ps = np.zeros(len(ch), np.int64)
            if need_seq:
                lens = np.fromiter((len(s) for s in ch.seqs), np.int64, len(ch))
                seq_off = np.zeros(len(ch) + 1, np.int64)
                np.cumsum(lens, out=seq_off[1:])
                seq = np.frombuffer(b"".join(ch.seqs), np.uint8)
                _vote_haplotypes(r_start, r_end, cig_off, cig_op, cig_len, seq_off, seq,
                                 hets.pos, hets.h1, hets.h2, hets.ps, hp, ps)
        elif mode == "tags":
            hp = np.asarray(hps, np.int64)
            ps = np.asarray(pss, np.int64)
        else:  # no haplotype information
            hp = np.zeros(len(ch), np.int64)
            ps = np.zeros(len(ch), np.int64)
        if task.keep_per_read:
            per_read_hp.append(hp.copy())
            per_read_ps.append(ps.copy())
        tagged = hp > 0
        if tagged.any():
            tag_bin.append(mid_bin[tagged])
            tag_ps.append(ps[tagged])
            tag_hp.append(hp[tagged])
            tag_w.append(w[tagged])

    ch = _Chunk(need_seq)
    mids: list[int] = []
    ws: list[float] = []
    hps: list[int] = []
    pss: list[int] = []
    use_tags = mode == "tags"
    min_mapq = task.min_mapq
    for r in af.fetch(task.contig):
        flag = r.flag
        if flag & SKIP_FLAGS:
            continue
        s = r.reference_start
        e = r.reference_end
        if e is None or e <= s:
            continue
        mid = (s + e) // 2
        if r.mapping_quality < min_mapq:
            n_lowmapq[mid // bs] += 1
            n_low += 1
            continue
        n_used += 1
        rl = r.infer_read_length()
        w = r.query_alignment_length / rl if rl else 1.0
        if not flag & FLAG_SUPPLEMENTARY and rl:
            read_lengths.append(rl)
        cig = r.cigartuples
        ch.start.append(s)
        ch.end.append(e)
        ch.cig.extend(cig)
        ch.cig_n.append(len(cig))
        mids.append(mid)
        ws.append(w)
        if use_tags:
            hp = 0
            ps = PS_NONE
            if r.has_tag("HP"):
                hp = _parse_hp(r.get_tag("HP"))
                if hp not in (1, 2):
                    hp_bad += 1
                    hp = 0
                elif r.has_tag("PS"):
                    ps = int(r.get_tag("PS"))
                else:
                    hp_no_ps += 1
                    if hets.pos.size:
                        j = min(int(np.searchsorted(hets.pos, mid)), hets.pos.size - 1)
                        ps = int(hets.ps[j])
            hps.append(hp)
            pss.append(ps)
        elif need_seq:
            sq = r.query_sequence
            b = sq.encode("ascii") if sq else b""
            ch.seqs.append(b)
            ch.n_bases += len(b)
        if ch.full():
            flush(ch, mids, ws, hps, pss)
            ch = _Chunk(need_seq)
            mids, ws, hps, pss = [], [], [], []
    flush(ch, mids, ws, hps, pss)
    af.close()

    if hp_bad:
        msgs.append(f"{task.contig}: {hp_bad} alignments with HP not in (1, 2) left untagged")
    if hp_no_ps:
        if task.vcf is not None and hets.pos.size:
            msgs.append(f"{task.contig}: {hp_no_ps} HP-tagged alignments lack PS; "
                        "phase set taken from the VCF")
        else:
            msgs.append(f"{task.contig}: {hp_no_ps} HP-tagged alignments lack PS and no "
                        f"phased VCF is available; using PS = {PS_NONE}")

    # haplotype table
    if tag_bin:
        tb = np.concatenate(tag_bin)
        tp = np.concatenate(tag_ps)
        th = np.concatenate(tag_hp)
        tw = np.concatenate(tag_w)
    else:
        tb = np.zeros(0, np.int64)
        tp = np.zeros(0, np.int64)
        th = np.zeros(0, np.int64)
        tw = np.zeros(0)
    np.add.at(n_h, (th, tb), tw)
    if tb.size:
        hap = (pd.DataFrame({"bin": tb, "ps": tp, "h1": np.where(th == 1, tw, 0.0),
                             "h2": np.where(th == 2, tw, 0.0)})
               .groupby(["bin", "ps"], sort=True).sum().reset_index())
        hap_bin = hap["bin"].to_numpy(np.int64)
        hap_df = pd.DataFrame({
            "chrom": task.contig,
            "start": hap_bin * bs,
            "end": np.minimum((hap_bin + 1) * bs, task.length),
            "ps": hap["ps"].to_numpy(np.int64),
            "n_h1": hap["h1"].to_numpy(float),
            "n_h2": hap["h2"].to_numpy(float),
        })
    else:
        hap_df = pd.DataFrame({c: pd.Series(dtype=t) for c, t in zip(
            HAP_COLUMNS, [str, np.int64, np.int64, np.int64, float, float])})

    starts = np.arange(n_bins, dtype=np.int64) * bs
    n_het = (np.bincount(hets.pos // bs, minlength=n_bins).astype(float)
             if task.vcf is not None else np.full(n_bins, np.nan))
    bins = pd.DataFrame({
        "chrom": task.contig,
        "start": starts,
        "end": np.minimum(starts + bs, task.length),
        "gc": gc,
        "n_valid": n_valid.astype(np.int64),
        "depth": depth,
        "n_reads": n_reads,
        "n_lowmapq": n_lowmapq,
        "n_h1": n_h[1],
        "n_h2": n_h[2],
        "n_het": n_het,
    })[BINS_COLUMNS]
    out = dict(contig=task.contig, bins=bins, hap=hap_df, n_used=n_used, n_low=n_low,
               read_lengths=np.asarray(read_lengths, np.int64), messages=msgs,
               n_hets=int(hets.pos.size))
    if task.keep_per_read:
        out["hp"] = np.concatenate(per_read_hp) if per_read_hp else np.zeros(0, np.int64)
        out["ps"] = np.concatenate(per_read_ps) if per_read_ps else np.zeros(0, np.int64)
    return out


# --------------------------------------------------------------------------- #
# driver
# --------------------------------------------------------------------------- #
def _contigs_with_reads(af: pysam.AlignmentFile, contigs: list[str]) -> list[str]:
    """``contigs`` that the index reports as holding mapped reads, in the given order.

    When the index carries no per-contig statistics (some CRAM indices), every contig
    is returned and empty ones simply contribute nothing to the probe.
    """
    try:
        stats = {s.contig: s.mapped for s in af.get_index_statistics()}
    except (ValueError, AttributeError, NotImplementedError):
        return list(contigs)
    return [c for c in contigs if stats.get(c, 0) > 0]


def _detect_tags(bam: str, reference: str | None, contigs: list[str]) -> bool:
    """True if any probed usable alignment carries an HP tag.

    Up to AUTO_PROBE_N usable alignments are read from AUTO_PROBE_SITES places (a
    quarter, half and three quarters along, then the start) of each of the first
    AUTO_PROBE_CONTIGS contigs that hold reads, sites visited round-robin over the
    contigs. Probing several places rather than the first alignments in file order
    keeps a BAM that starts in a het-poor (e.g. telomeric or centromeric) region,
    where a haplotagger leaves reads untagged, from falling back to VCF voting.
    """
    af = _open_alignments(bam, reference)
    try:
        lengths = dict(zip(af.references, af.lengths))
        chosen = _contigs_with_reads(af, contigs)[:AUTO_PROBE_CONTIGS]
        if not chosen:
            return False
        per_site = max(AUTO_PROBE_MIN_PER_SITE,
                       AUTO_PROBE_N // (len(chosen) * len(AUTO_PROBE_SITES)))
        seen = 0
        for frac in AUTO_PROBE_SITES:
            for c in chosen:
                taken = 0
                for r in af.fetch(c, int(frac * lengths[c])):
                    if r.flag & SKIP_FLAGS:
                        continue
                    if r.has_tag("HP"):
                        return True
                    taken += 1
                    seen += 1
                    if taken >= per_site:
                        break
                if seen >= AUTO_PROBE_N:
                    return False
    finally:
        af.close()
    return False


def _n50(lengths: np.ndarray) -> float | None:
    if lengths.size == 0:
        return None
    s = np.sort(lengths)[::-1]
    c = np.cumsum(s)
    return int(s[np.searchsorted(c, c[-1] / 2.0)])


def _qc(bins: pd.DataFrame, hap: pd.DataFrame, results: list[dict], tag_mode: str,
        cfg: Config) -> dict:
    lengths = np.concatenate([r["read_lengths"] for r in results]) if results else np.zeros(0)
    n_mol = float(bins["n_reads"].sum())
    n_tag = float(bins["n_h1"].sum() + bins["n_h2"].sum())
    blen = (bins["end"] - bins["start"]).to_numpy(float)
    per_bin = bins["depth"].to_numpy(float) / blen
    per_contig = {}
    for c, g in bins.groupby("chrom", sort=False):
        per_contig[str(c)] = float(g["depth"].sum() / (g["end"] - g["start"]).sum())
    auto = bins["chrom"].map(lambda c: _strip_chr(c) in _AUTOSOMES).to_numpy(bool).copy()
    if bins["gc"].notna().any():  # with a reference, ignore all-N bins
        auto &= bins["n_valid"].to_numpy() > 0
    auto_median = float(np.median(per_bin[auto])) if auto.any() else None

    def rel(name: str):
        key = next((c for c in per_contig if _strip_chr(c) == name), None)
        if key is None or not auto_median:
            return None
        return per_contig[key] / auto_median

    return dict(
        n_alignments_used=int(sum(r["n_used"] for r in results)),
        n_lowmapq=int(sum(r["n_low"] for r in results)),
        n_molecules=n_mol,
        tagged_fraction=(n_tag / n_mol) if n_mol > 0 else None,
        tag_mode=tag_mode,
        read_length_mean=float(lengths.mean()) if lengths.size else None,
        read_length_n50=_n50(lengths),
        mean_depth=float(bins["depth"].sum() / blen.sum()) if blen.sum() else None,
        contig_mean_depth=per_contig,
        autosomal_median_depth=auto_median,
        x_ratio=rel("X"),
        y_ratio=rel("Y"),
        n_phase_sets=int(hap[["chrom", "ps"]].drop_duplicates().shape[0]) if len(hap) else 0,
        n_phased_hets=int(sum(r["n_hets"] for r in results)),
        bin_size=int(cfg.bin_size),
        min_mapq=int(cfg.min_mapq),
    )


def count_bam(bam, reference=None, vcf=None, cfg=None, contigs=None, threads=1,
              tag_mode="auto", vcf_sample=None, vcf_pass_only=True) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Count a BAM/CRAM into bins and haplotype tables.

    Parameters
    ----------
    bam : path to a coordinate-sorted, indexed BAM or CRAM.
    reference : FASTA (with .fai); required for CRAM; gives ``gc`` and ``n_valid``.
    vcf : phased VCF (GT with ``|``, optional FORMAT/PS), plain or bgzipped. Used
        for haplotype voting (``tag_mode="vcf"``), for ``n_het`` and to fill missing
        PS tags.
    cfg : :class:`wafel.schema.Config` (``bin_size``, ``min_mapq``,
        ``max_del_as_covered``).
    contigs : contigs to count; default the primary chromosomes in the header.
    threads : worker processes (one contig per task); output does not depend on it.
    tag_mode : "auto" | "tags" | "vcf". "auto" (default) votes over the phased VCF
        when one is given ("vcf"), and otherwise uses the BAM's HP/PS tags if it finds
        them ("tags"); "tags" with a VCF restores the choice of wafel 0.2.0 for a tagged
        BAM.
    vcf_sample : VCF sample column to read (default the first).
    vcf_pass_only : use only VCF records whose FILTER is PASS or missing ('.') for
        haplotype voting, ``n_het`` and PS lookup. Clair3 / ClairS-TO mark reference
        calls (RefCall) and low-quality calls (LowQual) in FILTER; those are not
        trustworthy hets.

    Returns
    -------
    (bins, hap, qc): ``bins`` has ``schema.BINS_COLUMNS``, ``hap`` has
    ``schema.HAP_COLUMNS`` (only rows with tagged molecules) and ``qc`` is a
    JSON-serialisable dict.
    """
    cfg = cfg or Config()
    if tag_mode not in ("auto", "tags", "vcf"):
        raise ValueError(f"tag_mode must be 'auto', 'tags' or 'vcf', not {tag_mode!r}")
    if tag_mode == "vcf" and vcf is None:
        raise ValueError("tag_mode='vcf' needs a phased VCF")
    bam = str(bam)
    reference = str(reference) if reference is not None else None
    vcf = str(vcf) if vcf is not None else None
    if reference is not None and not os.path.exists(reference + ".fai"):
        raise FileNotFoundError(f"{reference}: FASTA index (.fai) missing; "
                                f"run `samtools faidx {reference}`")
    if vcf is not None and not os.path.exists(vcf):
        raise FileNotFoundError(f"VCF not found: {vcf}")

    af = _open_alignments(bam, reference)
    lengths = dict(zip(af.references, af.lengths))
    af.close()
    if contigs is None:
        contigs = default_contigs(list(lengths))
    else:
        contigs = [str(c) for c in contigs]
        if not contigs:
            raise ValueError("contigs is an empty list")
        missing = [c for c in contigs if c not in lengths]
        if missing:
            raise ValueError(f"contigs not in the BAM header: {missing}")

    if tag_mode == "auto":
        # with a phased VCF, wafel's own read vote (on two real cell lines it halved the
        # 100 kb windows of clonal LOH that mix both haplotypes, against the BAM's tags);
        # the BAM's HP/PS tags only when no VCF is given
        if vcf is not None:
            resolved = "vcf"
        elif _detect_tags(bam, reference, contigs):
            resolved = "tags"
        else:
            resolved = "none"
            warnings.warn("no HP tags in the probed alignments and no phased VCF: "
                          "counting without haplotypes (n_h1 = n_h2 = 0, empty hap table)",
                          stacklevel=2)
    else:
        resolved = tag_mode

    preloaded: dict[str, PhasedHets] | None = None
    if vcf is not None:
        for m in _sample_column(vcf, vcf_sample)[1]:
            warnings.warn(m, stacklevel=2)
        if not _vcf_is_indexed(vcf):  # read once here instead of once per worker
            preloaded = _load_hets(vcf, None, vcf_sample, vcf_pass_only)

    tasks = [_Task(bam=bam, reference=reference, vcf=vcf, vcf_sample=vcf_sample,
                   vcf_pass_only=bool(vcf_pass_only),
                   contig=c, length=int(lengths[c]), bin_size=int(cfg.bin_size),
                   min_mapq=int(cfg.min_mapq), max_del=int(cfg.max_del_as_covered),
                   tag_mode=resolved,
                   hets=(preloaded.get(c, PhasedHets.empty()) if preloaded is not None else None))
             for c in contigs]

    if threads > 1 and len(tasks) > 1:
        order = sorted(range(len(tasks)), key=lambda i: -tasks[i].length)  # big first
        with ProcessPoolExecutor(max_workers=min(threads, len(tasks)),
                                 mp_context=get_context("spawn")) as ex:
            futs = {i: ex.submit(_count_contig, tasks[i]) for i in order}
            results = [futs[i].result() for i in range(len(tasks))]
    else:
        results = [_count_contig(t) for t in tasks]

    for r in results:
        for m in r["messages"]:
            warnings.warn(m, stacklevel=2)

    bins = pd.concat([r["bins"] for r in results], ignore_index=True)[BINS_COLUMNS]
    haps = [r["hap"] for r in results if len(r["hap"])]
    if haps:
        hap = pd.concat(haps, ignore_index=True)[HAP_COLUMNS]
    else:
        hap = results[0]["hap"][HAP_COLUMNS].iloc[0:0].reset_index(drop=True)
    bins["chrom"] = bins["chrom"].astype(str)
    hap["chrom"] = hap["chrom"].astype(str)
    qc = _qc(bins, hap, results, resolved, cfg)
    if resolved != "none" and qc["n_molecules"] > 0 and not len(hap):
        warnings.warn(f"tag_mode={resolved!r} but no molecule could be haplotagged", stacklevel=2)
    return bins, hap, qc
