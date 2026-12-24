#!/usr/bin/env python
"""pick_x2.py TRUTH_DIR NORMAL_BINS_DIR MIXTURES.csv OUT.csv   the second set of planted chromosomes (E3, X2) and its mixtures

Fixed rule, no choice by hand. Candidates: autosomes not in X; at least 3/4 of the bases with a known allele state in
2+1, 1+0, 2+0 or 2+2; at least 85% usable bins in the normal (n_valid >= 9000, reads, at most 25% low mapping quality).
Sets of one to three candidates with 5 to 15% of the known genome. Taken: the set with most one-step states (runs of
5 Mb or more, as score.py makes them); then the largest megabases of its rarest state; then fewest chromosomes; then
the order of the chromosomes. Reads the truth tables and the normal's bins, no fit.
OUT holds the rows of X of the round 1 mixtures with the chromosomes, id, set and ploidy of X2.
"""
import itertools
import sys

import pandas as pd

ONE = {(2, 1), (1, 0), (2, 0), (2, 2)}
# wafel's ploidy counts chrX and chrY, the truth tables do not have them for COLO829 (as in round 1)
ALL, AUTO = {"COLO829": 3.0484, "HG008": 1.5041}, {"COLO829": 0.9418, "HG008": 1.0}
truth_dir, normals, mixtures, out = sys.argv[1:]
mix = pd.read_csv(mixtures, keep_default_na=False, dtype=str)
rows = []


def ploidy(line, g, chroms, f):
    k = g.total.notna()
    return ALL[line] - AUTO[line] * (1 - f) * (g.total[k & g.chrom.isin(chroms)] - 2).sum() / k.sum()


for line, m in mix[mix.set == "X"].groupby("line", sort=False):
    g = pd.read_csv(f"{truth_dir}/{line}.truth.tsv.gz", sep="\t")
    b = pd.read_csv(f"{normals}/{line}_N.bins.tsv.gz", sep="\t")
    b["ok"] = (b.n_valid >= 9000) & (b.n_reads > 0) & (b.n_lowmapq <= .25 * (b.n_reads + b.n_lowmapq))
    use, known, X = b.groupby("chrom").ok.mean(), int(g.total.notna().sum()), m.x_chroms.iloc[0].split()
    for r in m.itertuples():
        assert abs(ploidy(line, g, X, float(r.f)) - float(r.ploidy_true)) < 1e-3, (r.id, ploidy(line, g, X, float(r.f)))
    cand = {}
    for n in range(1, 23):
        c = f"chr{n}"
        d = g[(g.chrom == c) & g.major.notna() & g.minor.notna()]
        one = [(a, y) in ONE for a, y in zip(d.major, d.minor)]
        if c in X or not len(d) or sum(one) < .75 * len(d) or use[c] < .85:
            continue
        cur, runs = None, []
        for p, a, y in zip(d.pos, d.major, d.minor):
            if cur and (a, y) == cur[2] and p - cur[1] <= 1e6:
                cur[1] = p
            else:
                cur = [p, p, (a, y)]
                runs.append(cur)
        mb = {}
        for s, e, k in runs:
            if k in ONE and e - s + 10_000 >= 5e6:
                mb[k] = mb.get(k, 0) + (e - s + 10_000) / 1e6
        cand[c] = (len(d) / known, mb)
    best = None
    for k in (1, 2, 3):
        for s in itertools.combinations(cand, k):
            share, mb = sum(cand[c][0] for c in s), {}
            for c in s:
                for a, v in cand[c][1].items():
                    mb[a] = mb.get(a, 0) + v
            if .05 <= share <= .15 and mb:
                key = (len(mb), round(min(mb.values()), 2), -k)
                if best is None or key > best[0]:
                    best = (key, s, share, mb)
    _, s, share, mb = best
    print(line, "candidates", " ".join(cand), "| X2", " ".join(s), f"| {share:.1%} |", {f"{a:.0f}+{y:.0f}": round(v, 1) for (a, y), v in mb.items()})
    for r in m.to_dict("records"):
        rows.append({**r, "id": r["id"] + "2", "set": "X2", "x_chroms": " ".join(s), "score_chroms": " ".join(s),
                     "ploidy_true": round(ploidy(line, g, s, float(r["f"])), 4)})
pd.DataFrame(rows).to_csv(out, index=False)
