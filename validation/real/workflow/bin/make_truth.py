#!/usr/bin/env python
"""Truth on a 10 kb grid (hg38) for COLO829 and HG008, from public files.

COLO829: BIC-seq ratios in COLO829_somaticSV_copynumber.zip (Zenodo 7515830, GRCh37), lifted with UCSC's
hg38ToHg19.over.chain.gz. The ratios are scaled to the copies that best fit integers at purity 1; segments more
than 0.15 from an integer get no truth. Major and minor copies need two callers' segments (--colo829-ascat,
--colo829-wakhan) and are set where both agree with each other and with the total. chr18 from 9.9 Mb gets no truth:
part of the cells lacks one copy there (Velazquez-Villarreal et al. 2020, doi:10.1038/s42003-020-1044-8).
HG008: GIAB draft benchmark V0.6, CNV PASS BED (chrom, start, end, total, haplotype 1, haplotype 2, id).

Writes {line}.truth.tsv.gz: chrom, pos, total, major, minor.
"""
import argparse
import gzip
import io
import zipfile

import numpy as np
import pandas as pd

AUT = [f"chr{i}" for i in range(1, 23)]
STEP = 10_000
COLO829_SUBCLONAL = [("chr18", 9_900_000, 80_373_285)]  # published subclone, not clonal truth


def look(p, start, end):
    """Index of the interval that holds each position, -1 if none (intervals sorted, not overlapping)."""
    if not len(start):
        return np.full(len(p), -1)
    k = np.searchsorted(start, p, side="right") - 1
    return np.where((k >= 0) & (p < end[np.maximum(k, 0)]), k, -1)


def put(grid, table, cols):
    out = {c: np.full(len(grid), np.nan) for c in cols}
    for chrom, ix in grid.groupby("chrom").indices.items():
        t = table[table.chrom == chrom].sort_values("start")
        k = look(grid.pos.to_numpy()[ix], t.start.to_numpy(), t.end.to_numpy())
        hit = k >= 0
        for c in cols:
            out[c][ix[hit]] = t[c].to_numpy(float)[k[hit]]
    return pd.DataFrame(out, index=grid.index)


def blank(g, regions):
    """No truth in these regions."""
    for c, start, end in regions:
        g.loc[(g.chrom == c) & (g.pos >= start) & (g.pos < end), ["total", "major", "minor"]] = np.nan
    return g


def make_grid(fai, chroms):
    size = {x.split("\t")[0]: int(x.split("\t")[1]) for x in open(fai)}
    return pd.concat([pd.DataFrame({"chrom": c, "pos": np.arange(STEP // 2, size[c], STEP)}) for c in chroms],
                     ignore_index=True)


def read_chains(path):
    """hg38 -> hg19 blocks, same chromosome, plus strand on both, best chain first."""
    chains = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            x = line.split()
            if not x:
                continue
            if x[0] == "chain":
                head, t, q, blocks = x, int(x[5]), int(x[10]), []
                keep = x[2] == x[7] and x[4] == x[9] == "+" and x[2] in AUT
                continue
            n = int(x[0])
            blocks.append((t, q, n))
            if len(x) == 3:
                t, q = t + n + int(x[1]), q + n + int(x[2])
            elif keep:
                chains.setdefault(head[2], []).append((int(head[1]), np.array(blocks, np.int64)))
    return {c: sorted(v, key=lambda z: -z[0]) for c, v in chains.items()}


def lift(chains, pos):
    out = np.full(len(pos), -1, np.int64)
    for _, b in chains:
        k = look(pos, b[:, 0], b[:, 0] + b[:, 2])
        m = (k >= 0) & (out < 0)
        out[m] = b[k[m], 1] + pos[m] - b[k[m], 0]
    return out


def ascat(path):
    d = pd.read_csv(path, sep="\t").rename(columns=dict(chr="chrom", startpos="start", endpos="end",
                                                       nMajor="major", nMinor="minor"))
    d["chrom"] = "chr" + d.chrom.astype(str).str.removeprefix("chr")
    return d


def wakhan(path):
    d = pd.read_csv(path, sep="\t", comment="#", header=None)
    x = d[[4, 7]].apply(pd.to_numeric, errors="coerce")
    return pd.DataFrame(dict(chrom="chr" + d[0].astype(str).str.removeprefix("chr"), start=d[1], end=d[2],
                             major=x.max(axis=1, skipna=False), minor=x.min(axis=1, skipna=False)))


def colo829(a):
    with zipfile.ZipFile(a.colo829_zip) as z:
        b = pd.read_csv(io.BytesIO(z.read("copynumber/COLO829.somatic.bicseq.cna")), sep="\t")
    b = b[b.chrom.isin(AUT) & (b.end - b.start > 1e6)].copy()
    ratio, w = 2 ** b["log2.copyRatio"], (b.end - b.start).to_numpy()
    scales = np.arange(2.5, 3.8, .005)
    scale = scales[int(np.argmin([np.sum(w * (k * ratio - np.round(k * ratio)) ** 2) for k in scales]))]
    b["cn"] = scale * ratio
    print(f"COLO829: scale {scale:.3f}, mean copies {np.average(b.cn, weights=w):.4f}")
    g, chains = make_grid(a.fai, AUT), read_chains(a.chain)
    p19 = np.full(len(g), -1, np.int64)
    for c, ix in g.groupby("chrom").indices.items():
        p19[ix] = lift(chains.get(c, []), g.pos.to_numpy()[ix])
    cn = put(pd.DataFrame({"chrom": g.chrom, "pos": p19}), b, ["cn"]).cn
    g["total"] = np.where(abs(cn - cn.round()) <= .15, cn.round(), np.nan)
    g["major"] = g["minor"] = np.nan
    if a.colo829_ascat and a.colo829_wakhan:
        x, y = (put(g, t, ["major", "minor"]) for t in (ascat(a.colo829_ascat), wakhan(a.colo829_wakhan)))
        ok = (x.major == y.major) & (x.minor == y.minor) & (x.major + x.minor == g.total)
        g["major"], g["minor"] = x.major.where(ok), x.minor.where(ok)
    return blank(g, COLO829_SUBCLONAL)


def hg008(a):
    h = pd.read_csv(a.hg008_bed, sep="\t", header=None, names="chrom start end total h1 h2 id".split())
    x = h[["h1", "h2"]].apply(pd.to_numeric, errors="coerce")
    h["major"], h["minor"] = x.max(axis=1), x.min(axis=1)
    g = make_grid(a.fai, AUT + ["chrX"])
    g = pd.concat([g, put(g, h, ["total", "major", "minor"])], axis=1)
    print(f"HG008: {g.total.notna().sum() * STEP / 1e6:.0f} Mb, mean copies {g.total.mean():.4f}")
    return g


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fai", required=True, help="index of the hg38 FASTA")
    ap.add_argument("--colo829-zip")
    ap.add_argument("--chain")
    ap.add_argument("--colo829-ascat", help="ASCAT segments.txt of the undiluted matched pair")
    ap.add_argument("--colo829-wakhan", help="Wakhan integer_profile.bed of the undiluted matched pair")
    ap.add_argument("--hg008-bed")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    if a.colo829_zip:
        colo829(a).to_csv(f"{a.outdir}/COLO829.truth.tsv.gz", sep="\t", index=False)
    if a.hg008_bed:
        hg008(a).to_csv(f"{a.outdir}/HG008.truth.tsv.gz", sep="\t", index=False)
