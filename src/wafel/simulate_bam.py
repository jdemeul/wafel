"""Synthetic reference, phased VCF and long-read BAM(s) from a truth copy-number profile.

A small, self-contained generator of real files for testing :mod:`wafel.count`
end to end through both haplotyping paths (HP/PS tags and VCF voting). It is not
meant to be genome-scale: reads carry full sequences and are sorted in memory.

Model
-----
* Reference: random sequence whose GC content varies in 100 kb regions, with one
  short run of N on the first contig.
* Germline: heterozygous SNVs with exponential spacing (mean ``het_spacing``); for
  each, one parental haplotype (A or B) carries ALT. Phase sets are contiguous
  blocks (exponential lengths, mean ``phase_block_mean``) named by the 1-based
  position of their first het (WhatsHap convention); in each block H1 is parental A
  or, with probability 1/2, parental B (``flipped``).
* Tumour: within each truth segment and for each parental haplotype, molecule
  starts form a Poisson process whose depth is ``depth / 2 * ((1 - purity) +
  purity * c)``, where ``c`` is the mixture-average tumour copy number of that
  haplotype (``(1 - frac2) * cn + frac2 * cn2``). ``depth`` is therefore the depth
  of a copy-number-neutral diploid region. Molecules are clipped to their segment,
  with the clipped part written as a hard clip, as a split alignment would be.
* Reads: reference sequence with the haplotype's alleles at het sites,
  substitutions at rate ``seq_error`` and, optionally, 1 bp indels at rate
  ``indel_rate``; MAPQ 60 (0 inside ``lowmapq_regions``); HP/PS tags from the truth
  when ``tag_reads`` and the read covers a het (phase set with most hets on the
  read).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

#: GC regions of this size get their own GC fraction (regional GC variation)
GC_REGION = 100_000
#: range of regional GC fractions (roughly the human 100 kb range)
GC_RANGE = (0.35, 0.60)
#: length of the N run placed on the first contig
N_RUN_LEN = 2_000
#: aligners do not report split pieces shorter than this; shorter clips are dropped
MIN_ALIGNED_LEN = 100
#: MAPQ of ordinary reads and of reads in low-mappability regions
MAPQ_GOOD, MAPQ_LOW = 60, 0
#: margin (in log-SDs above the log-mean) for molecules starting before a segment
_LEN_TAIL_SD = 8.0

_ACGT = np.frombuffer(b"ACGT", np.uint8)


def default_segments(contigs: dict[str, int]) -> pd.DataFrame:
    """A neutral region, a gain, an LOH and a subclonal gain over the given contigs."""
    names = list(contigs)
    rows = []
    c0, l0 = names[0], contigs[names[0]]
    t = [0, l0 // 3, 2 * l0 // 3, l0]
    rows += [(c0, t[0], t[1], 1, 1, np.nan, np.nan, 0.0),
             (c0, t[1], t[2], 2, 1, np.nan, np.nan, 0.0),
             (c0, t[2], t[3], 1, 0, np.nan, np.nan, 0.0)]
    for c in names[1:]:
        h = contigs[c] // 2
        rows += [(c, 0, h, 1, 1, np.nan, np.nan, 0.0),
                 (c, h, contigs[c], 1, 1, 2, 1, 0.5)]  # subclonal gain of A in half the cells
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "cn_a", "cn_b",
                                       "cn_a2", "cn_b2", "frac2"])


def _check_segments(seg: pd.DataFrame, contigs: dict[str, int]) -> pd.DataFrame:
    seg = seg.copy()
    for c in ("chrom", "start", "end", "cn_a", "cn_b"):
        if c not in seg.columns:
            raise ValueError(f"segments: missing column {c!r}")
    if "frac2" not in seg.columns:
        seg["frac2"] = 0.0
    seg["frac2"] = seg["frac2"].fillna(0.0).astype(float)
    for c, base in (("cn_a2", "cn_a"), ("cn_b2", "cn_b")):
        if c not in seg.columns:
            seg[c] = np.nan
        seg[c] = seg[c].astype(float).fillna(seg[base].astype(float))
    if ((seg["frac2"] < 0) | (seg["frac2"] > 1)).any():
        raise ValueError("segments: frac2 must be in [0, 1]")
    seg["chrom"] = seg["chrom"].astype(str)
    for chrom, length in contigs.items():
        s = seg[seg["chrom"] == chrom].sort_values("start")
        if s.empty:
            raise ValueError(f"segments: no segment on contig {chrom}")
        ok = (s["start"].iloc[0] == 0 and s["end"].iloc[-1] == length
              and (s["start"].to_numpy()[1:] == s["end"].to_numpy()[:-1]).all())
        if not ok:
            raise ValueError(f"segments must tile contig {chrom} (0..{length}) without gaps")
    unknown = set(seg["chrom"]) - set(contigs)
    if unknown:
        raise ValueError(f"segments on unknown contigs: {sorted(unknown)}")
    return seg.sort_values(["chrom", "start"], key=lambda x: x.map(list(contigs).index)
                           if x.name == "chrom" else x).reset_index(drop=True)


def _make_reference(rng: np.random.Generator, contigs: dict[str, int]) -> dict[str, np.ndarray]:
    ref = {}
    for i, (name, length) in enumerate(contigs.items()):
        n_reg = math.ceil(length / GC_REGION)
        gc = rng.uniform(*GC_RANGE, n_reg)
        gc_bp = np.repeat(gc, GC_REGION)[:length]
        u = rng.random(length)
        # A, T with prob (1-gc)/2 each; C, G with gc/2 each
        code = np.where(u < (1 - gc_bp) / 2, 0,
                        np.where(u < (1 - gc_bp), 3, np.where(u < 1 - gc_bp / 2, 1, 2)))
        seq = _ACGT[code].copy()
        if i == 0 and length > 10 * N_RUN_LEN:
            s = int(length * 0.4)
            seq[s:s + N_RUN_LEN] = ord("N")
        ref[name] = seq
    return ref


def _write_fasta(path: Path, ref: dict[str, np.ndarray]) -> None:
    with open(path, "w") as fh:
        for name, seq in ref.items():
            fh.write(f">{name}\n")
            s = seq.tobytes().decode("ascii")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    pysam.faidx(str(path))


def _make_hets(rng, ref, het_spacing, phase_block_mean) -> tuple[pd.DataFrame, pd.DataFrame]:
    het_rows = []
    ph_rows = []
    for name, seq in ref.items():
        length = seq.size
        gaps = rng.exponential(het_spacing, int(2 * length / het_spacing) + 10)
        pos = np.unique(np.cumsum(gaps).astype(np.int64))
        pos = pos[(pos > 0) & (pos < length)]
        pos = pos[seq[pos] != ord("N")]
        refb = seq[pos]
        shift = rng.integers(1, 4, pos.size)
        idx = np.searchsorted(_ACGT, refb)  # _ACGT is sorted: A C G T
        altb = _ACGT[(idx + shift) % 4]
        alt_parent = rng.integers(0, 2, pos.size)  # 0 = A carries ALT, 1 = B
        # phase blocks
        bl = rng.exponential(phase_block_mean, int(2 * length / phase_block_mean) + 10)
        edges = np.cumsum(bl).astype(np.int64)
        block = np.searchsorted(edges, pos, side="right")
        _, first = np.unique(block, return_index=True)
        block_id = np.zeros(pos.size, np.int64)
        block_id[first] = 1
        block_id = np.cumsum(block_id) - 1
        nb = first.size
        flipped = rng.random(nb) < 0.5
        ps_of_block = pos[first] + 1
        last = np.r_[first[1:], pos.size] - 1
        for k in range(nb):
            ph_rows.append((name, int(pos[first[k]]), int(pos[last[k]]) + 1,
                            int(ps_of_block[k]), bool(flipped[k])))
        het_rows.append(pd.DataFrame({
            "chrom": name, "pos": pos, "ref": refb, "alt": altb,
            "alt_parent": alt_parent, "ps": ps_of_block[block_id],
            "flipped": flipped[block_id]}))
    hets = pd.concat(het_rows, ignore_index=True)
    phaselets = pd.DataFrame(ph_rows, columns=["chrom", "start", "end", "ps", "flipped"])
    return hets, phaselets


def _write_vcf(path_plain: Path, contigs: dict[str, int], hets: pd.DataFrame) -> Path:
    with open(path_plain, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for c, l in contigs.items():
            fh.write(f"##contig=<ID={c},length={l}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        # GT is H1|H2; H1 is parental A unless the block is flipped
        h1_parent = hets["flipped"].to_numpy().astype(int)  # 0 = A, 1 = B
        a1 = (hets["alt_parent"].to_numpy() == h1_parent).astype(int)
        gts = np.where(a1 == 1, "1|0", "0|1")
        for c, p, r, a, gt, ps in zip(hets["chrom"], hets["pos"], hets["ref"], hets["alt"],
                                      gts, hets["ps"]):
            fh.write(f"{c}\t{p + 1}\t.\t{chr(r)}\t{chr(a)}\t50\tPASS\t.\tGT:PS\t{gt}:{ps}\n")
    out = pysam.tabix_index(str(path_plain), preset="vcf", force=True)
    return Path(out)


def _simulate_reads(rng, ref, contigs, seg, hets, *, purity, depth, read_len_mean,
                    read_len_sigma, tag_reads, seq_error, indel_rate, lowmapq_regions,
                    prefix) -> list[tuple]:
    mu = math.log(read_len_mean) - read_len_sigma ** 2 / 2  # lognormal with mean read_len_mean
    margin = int(math.exp(mu + _LEN_TAIL_SD * read_len_sigma)) + 1
    names = list(contigs)
    het_by = {c: g for c, g in hets.groupby("chrom", sort=False)}
    low = {}
    for (c, s, e) in (lowmapq_regions or []):
        low.setdefault(str(c), []).append((int(s), int(e)))
    records = []
    n = 0
    for _, row in seg.iterrows():
        chrom = row["chrom"]
        tid = names.index(chrom)
        clen = contigs[chrom]
        seq_c = ref[chrom]
        h = het_by.get(chrom)
        hpos = h["pos"].to_numpy() if h is not None else np.zeros(0, np.int64)
        halt = h["alt"].to_numpy() if h is not None else np.zeros(0, np.uint8)
        hpar = h["alt_parent"].to_numpy() if h is not None else np.zeros(0, np.int64)
        hps = h["ps"].to_numpy() if h is not None else np.zeros(0, np.int64)
        hflip = h["flipped"].to_numpy() if h is not None else np.zeros(0, bool)
        s0, e0 = int(row["start"]), int(row["end"])
        for parent, (cn, cn2) in enumerate(((row["cn_a"], row["cn_a2"]),
                                            (row["cn_b"], row["cn_b2"]))):
            c_mix = (1 - row["frac2"]) * cn + row["frac2"] * cn2
            hap_depth = depth / 2.0 * ((1 - purity) + purity * c_mix)
            lam = hap_depth / read_len_mean  # molecule starts per bp
            span = (e0 - s0) + margin
            n_mol = rng.poisson(lam * span)
            starts = rng.integers(s0 - margin, e0, n_mol)
            lens = np.maximum(1, rng.lognormal(mu, read_len_sigma, n_mol).astype(np.int64))
            ends = starts + lens
            keep = ends > s0
            starts, lens, ends = starts[keep], lens[keep], ends[keep]
            order = np.argsort(starts, kind="stable")
            for st, ln, en in zip(starts[order], lens[order], ends[order]):
                a, b = max(int(st), s0, 0), min(int(en), e0, clen)
                if b - a < MIN_ALIGNED_LEN:
                    continue
                left_clip, right_clip = a - int(st), int(en) - b
                rseq = seq_c[a:b].copy()
                lo, hi = np.searchsorted(hpos, a), np.searchsorted(hpos, b)
                on = hpar[lo:hi] == parent
                rseq[hpos[lo:hi][on] - a] = halt[lo:hi][on]
                if seq_error > 0:
                    err = np.flatnonzero(rng.random(rseq.size) < seq_error)
                    err = err[rseq[err] != ord("N")]
                    if err.size:
                        idx = np.searchsorted(_ACGT, rseq[err])
                        rseq[err] = _ACGT[(idx + rng.integers(1, 4, err.size)) % 4]
                cigar, qseq = _apply_indels(rng, rseq, indel_rate)
                if left_clip:
                    cigar.insert(0, (5, left_clip))
                if right_clip:
                    cigar.append((5, right_clip))
                mid = (a + b) // 2
                mapq = MAPQ_GOOD
                for (ls, le) in low.get(chrom, []):
                    if ls <= mid < le:
                        mapq = MAPQ_LOW
                tags = []
                if tag_reads and hi > lo:
                    ps_r = hps[lo:hi]
                    vals, first, counts = np.unique(ps_r, return_index=True, return_counts=True)
                    best = np.lexsort((first, -counts))[0]  # most hets, then leftmost
                    k = lo + first[best]
                    hp = 1 if (parent == 1) == bool(hflip[k]) else 2
                    tags = [("HP", int(hp)), ("PS", int(vals[best]))]
                flag = 16 if rng.random() < 0.5 else 0
                records.append((tid, a, f"{prefix}{n}", flag, mapq, cigar, qseq, tags))
                n += 1
    records.sort(key=lambda r: (r[0], r[1], r[2]))
    return records


def _apply_indels(rng, rseq: np.ndarray, indel_rate: float) -> tuple[list, str]:
    """1 bp insertions/deletions at rate ``indel_rate``; returns (cigar, query)."""
    L = rseq.size
    if indel_rate <= 0 or L < 10:
        return [(0, L)], rseq.tobytes().decode("ascii")
    k = rng.binomial(L, indel_rate)
    if k == 0:
        return [(0, L)], rseq.tobytes().decode("ascii")
    pos = np.unique(rng.integers(1, L - 1, k))
    if pos.size > 1:  # keep events at least 2 bp apart so M blocks are non-empty
        pos = pos[np.r_[True, np.diff(pos) >= 2]]
    is_ins = rng.random(pos.size) < 0.5
    cigar = []
    parts = []
    prev = 0
    for p, ins in zip(pos, is_ins):
        if p > prev:
            cigar.append((0, int(p - prev)))
            parts.append(rseq[prev:p])
        if ins:
            cigar.append((1, 1))
            parts.append(_ACGT[rng.integers(0, 4, 1)])
            prev = p
        else:
            cigar.append((2, 1))
            prev = p + 1
    cigar.append((0, int(L - prev)))
    parts.append(rseq[prev:])
    # merge adjacent M ops (an insertion followed directly by an M is fine)
    merged = []
    for op in cigar:
        if merged and merged[-1][0] == op[0] == 0:
            merged[-1] = (0, merged[-1][1] + op[1])
        else:
            merged.append(op)
    return merged, np.concatenate(parts).tobytes().decode("ascii")


def _write_bam(path: Path, contigs: dict[str, int], records: list[tuple], sample: str) -> None:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": l} for c, l in contigs.items()],
              "RG": [{"ID": sample, "SM": sample}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for tid, start, name, flag, mapq, cigar, qseq, tags in records:
            a = pysam.AlignedSegment(out.header)
            a.query_name = name
            a.flag = flag
            a.reference_id = tid
            a.reference_start = start
            a.mapping_quality = mapq
            a.cigartuples = cigar
            a.query_sequence = qseq
            a.set_tags(tags + [("RG", sample)])
            out.write(a)
    pysam.index(str(path))


def simulate_bam(outdir, *, contigs=None, segments=None, purity=0.7, depth=30.0,
                 read_len_mean=15_000, read_len_sigma=0.25, het_spacing=1_000,
                 phase_block_mean=300_000, tag_reads=True, write_normal=False,
                 normal_depth=30.0, seq_error=0.001, lowmapq_regions=None, seed=1,
                 indel_rate=0.0) -> dict:
    """Write ref.fa, phased.vcf.gz, tumour.bam (and normal.bam) into ``outdir``.

    Returns a dict with the file paths (``ref``, ``vcf``, ``tumour_bam``,
    ``normal_bam`` or None), the truth tables ``truth_segments`` (input segments
    plus ``exp_depth``, ``exp_ratio`` = depth relative to a neutral diploid region,
    and ``exp_frac_a`` = expected fraction of molecules from parental haplotype A),
    ``truth_phaselets`` (chrom, start, end, ps, flipped: True when H1 is parental
    B) and ``truth_hets``, and ``params``. ``indel_rate`` (extra to the brief) adds
    1 bp indels to make CIGARs realistic.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    contigs = dict(contigs) if contigs is not None else {"chr1": 3_000_000, "chr2": 2_000_000}
    if not 0.0 <= purity <= 1.0:
        raise ValueError("purity must be in [0, 1]")
    seg = _check_segments(default_segments(contigs) if segments is None else segments, contigs)
    params = dict(contigs=contigs, purity=purity, depth=depth, read_len_mean=read_len_mean,
                  read_len_sigma=read_len_sigma, het_spacing=het_spacing,
                  phase_block_mean=phase_block_mean, tag_reads=tag_reads,
                  write_normal=write_normal, normal_depth=normal_depth, seq_error=seq_error,
                  indel_rate=indel_rate, lowmapq_regions=lowmapq_regions, seed=seed)

    rng_ref, rng_het, rng_t, rng_n = (np.random.default_rng(s) for s in
                                      np.random.SeedSequence(seed).spawn(4))
    ref = _make_reference(rng_ref, contigs)
    ref_path = outdir / "ref.fa"
    _write_fasta(ref_path, ref)
    hets, phaselets = _make_hets(rng_het, ref, het_spacing, phase_block_mean)
    vcf_path = _write_vcf(outdir / "phased.vcf", contigs, hets)

    common = dict(read_len_mean=read_len_mean, read_len_sigma=read_len_sigma,
                  tag_reads=tag_reads, seq_error=seq_error, indel_rate=indel_rate,
                  lowmapq_regions=lowmapq_regions)
    recs = _simulate_reads(rng_t, ref, contigs, seg, hets, purity=purity, depth=depth,
                           prefix="t", **common)
    tumour_path = outdir / "tumour.bam"
    _write_bam(tumour_path, contigs, recs, "TUMOUR")
    normal_path = None
    if write_normal:
        recs = _simulate_reads(rng_n, ref, contigs, seg, hets, purity=0.0, depth=normal_depth,
                               prefix="n", **common)
        normal_path = outdir / "normal.bam"
        _write_bam(normal_path, contigs, recs, "NORMAL")

    truth = seg.copy()
    rate = {}
    for p, (c1, c2) in (("a", ("cn_a", "cn_a2")), ("b", ("cn_b", "cn_b2"))):
        mix = (1 - truth["frac2"]) * truth[c1] + truth["frac2"] * truth[c2]
        rate[p] = (1 - purity) + purity * mix
    truth["exp_depth"] = depth / 2.0 * (rate["a"] + rate["b"])
    truth["exp_ratio"] = truth["exp_depth"] / depth
    truth["exp_frac_a"] = rate["a"] / (rate["a"] + rate["b"])
    hets_out = hets.assign(ref=hets["ref"].map(chr), alt=hets["alt"].map(chr))
    return dict(ref=ref_path, vcf=vcf_path, tumour_bam=tumour_path, normal_bam=normal_path,
                truth_segments=truth, truth_phaselets=phaselets, truth_hets=hets_out,
                params=params)
