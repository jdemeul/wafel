#!/usr/bin/env python
"""pick_windows.py TRUTH_DIR MIXTURES.csv OUT_WINDOWS.tsv OUT_MIXTURES.csv SETNAME CHROMS_COLUMN [NORMAL_BINS_DIR]   windows of E4

Per line three sets of one window each of 20, 10, 5 and 2 Mb, on the planted chromosomes of the round 1 mixtures.
A window lies in one run of a one-step state (2+1, 1+0, 2+0, 2+2; gaps in the truth up to 1 Mb bridged), at least
5 Mb from the ends of the run and 10 Mb from the other windows of its set. Start: uniform over all allowed 10 kb
bins, largest window first, SEED fixed; a set that cannot be completed is drawn again. Nothing but the truth tables
is read, and with NORMAL_BINS_DIR (X2; not used for X) the normal: at least 90% of a window must be usable bins there,
as pick_x2.py defines them. OUT_MIXTURES holds the spliced mixtures with the ploidy that the truth gives.
"""
import sys

import numpy as np
import pandas as pd

SEED, STEP, SIZES, EDGE, APART = 20261224, 10_000, (20, 10, 5, 2), 5_000_000, 10_000_000
truth_dir, mixtures, out_w, out_m, name, column = sys.argv[1:7]
normals = sys.argv[7] if len(sys.argv) > 7 else None
mix = pd.read_csv(mixtures, keep_default_na=False)
rng = np.random.default_rng(SEED)
W, M = [], []


def runs(g, chroms):
    out = []
    for c in chroms:
        cur = None
        for p, a, b in g.loc[(g.chrom == c) & g.major.notna(), ["pos", "major", "minor"]].itertuples(index=False):
            if cur and (a, b) == (cur["a"], cur["b"]) and p - cur["end"] <= 1e6:
                cur["end"] = p
            else:
                cur = dict(chrom=c, start=p, end=p, a=int(a), b=int(b))
                out.append(cur)
    return [{**r, "start": r["start"] - STEP // 2, "end": r["end"] + STEP // 2} for r in out
            if (r["a"], r["b"]) in {(2, 1), (1, 0), (2, 0), (2, 2)}]


def draw(R, usable):
    got = []
    for mb in SIZES:
        L, ok = mb * 1_000_000, []
        for r in R:
            s = np.arange(r["start"] + EDGE, r["end"] - EDGE - L + 1, STEP)
            for q in got:
                if q["chrom"] == r["chrom"]:
                    s = s[(s >= q["end"] + APART) | (s + L <= q["start"] - APART)]
            if usable is not None and len(s):
                u = usable[r["chrom"]]
                s = s[u[(s + L) // STEP] - u[s // STEP] >= .9 * L / STEP]
            ok += [(r, int(x)) for x in s]
        if not ok:
            return None
        r, s = ok[rng.integers(len(ok))]
        got.append(dict(chrom=r["chrom"], start=s, end=s + L, mb=mb, dv_a=r["a"], dv_b=r["b"], state=f"{r['a']}+{r['b']}"))
    return got


for line, depth in (("COLO829", 30), ("HG008", 20)):
    g = pd.read_csv(f"{truth_dir}/{line}.truth.tsv.gz", sep="\t")
    known = int(g.total.notna().sum())
    m = mix[(mix.line == line) & (mix.depth == depth) & (mix.set == name)]
    R = runs(g, m[column].iloc[0].split())
    usable = None
    if normals:
        b = pd.read_csv(f"{normals}/{line}_N.bins.tsv.gz", sep="\t")
        b["ok"] = (b.n_valid >= 9000) & (b.n_reads > 0) & (b.n_lowmapq <= .25 * (b.n_reads + b.n_lowmapq))
        assert b.groupby("chrom").start.apply(lambda x: (x.to_numpy() == np.arange(len(x)) * STEP).all()).all()
        usable = {c: np.r_[0, x.ok.cumsum()] for c, x in b.groupby("chrom")}
    for k in (1, 2, 3):
        w = None
        while w is None:
            w = draw(R, usable)
        W += [dict(line=line, wset=f"{name}w{k}", **x) for x in w]
        for c in (0.4, 0.7):
            base = mix[(mix.line == line) & (mix.depth == depth) & (mix.purity == c) & (mix.set == "control")].iloc[0]
            for f in (0.1, 0.2, 0.3, 0.5):
                src = m[(m.purity == c) & (m.f == f)].id.iloc[0]
                lost = sum((x["dv_a"] + x["dv_b"] - 2) * (1 - f) * x["mb"] * 1e6 / STEP for x in w)
                M.append(dict(id=f"{line}_c{c}_D{depth}_f{f}{name}w{k}", line=line, purity=c, depth=depth, f=f,
                              set=f"{name}w{k}", base=base.id, source=src, ploidy_true=round(base.ploidy_true - lost / known, 4)))
pd.DataFrame(W).to_csv(out_w, sep="\t", index=False)
pd.DataFrame(M).to_csv(out_m, index=False)
print(len(W), "windows,", len(M), "mixtures")
