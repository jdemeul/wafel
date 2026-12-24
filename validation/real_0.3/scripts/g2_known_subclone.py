#!/usr/bin/env python
"""g2_known_subclone.py RUNS TRUTH OUT   G2 with and without COLO829 chr18, which holds a published subclone

A reading beside the gate, not in its place. RUNS holds E0, E1 and E3; TRUTH is COLO829.truth.tsv.gz (10 kb bins).
Counts the truth-known bins of chr18 inside subclonal calls and takes them off `sub_mb_outside_x` of score.py
(tables in RUNS/R). Stage 3 mixtures, BAM tags, fits right in both versions. X2 already leaves chr18 out.
"""
import glob
import sys

import numpy as np
import pandas as pd

RUNS, TRUTH, OUT = sys.argv[1:]
t = pd.read_csv(TRUTH, sep="\t").dropna()
pos = np.sort(t[t.chrom == "chr18"].pos.to_numpy())
MIX = ["line", "purity_true", "depth", "f", "set"]
SETS = [("seed1", "E0/new", "e0", "v020"), ("seed1", "E1/fits", "e1", "default"), *[(p, f"E3/{q}/tags/fits", f"e3/{q}_tags", v) for p, q in (("seed2", "s2"), ("seed3", "s3"), ("X2", "x2")) for v in ("v020", "default")]]


def chr18(d, r, v):
    if r.line != "COLO829" or r["set"] == "X2":
        return 0.
    f = f"{r.f:g}"
    name = f"COLO829_c{r.purity_true:g}_D{r.depth:g}_f{f}" + ("" if r["set"] == "control" else r["set"])
    g = glob.glob(f"{RUNS}/{d}/{name}_{v}/*.segments.tsv")
    assert len(g) == 1, (name, v, g)
    s = pd.read_csv(g[0], sep="\t")
    s = s[(s.chrom == "chr18") & (s.call == "subclonal")]
    return sum(((pos >= a) & (pos < b)).sum() for a, b in zip(s.start, s.end)) * .01


o = []
for part, d, tab, v in SETS:
    x = pd.read_csv(f"{RUNS}/R/{tab}/fits.tsv", sep="\t")
    x = x[x.set.isin(["X", "Z", "control", "X2"]) & (x.variant.eq(v) | (tab == "e0"))].copy()
    x["chr18"] = [chr18(d, r, v) for _, r in x.iterrows()]
    o.append(x.assign(part=part, arm="default" if v == "default" else "v020"))
F = pd.concat(o)
m = F[F.arm == "default"].merge(F[F.arm == "v020"], on=MIX + ["part"], suffixes=("_d", "_v"))
m = m[m.fit_ok_d & m.fit_ok_v]
rows = []
for lab, q in [("seed1", m.part == "seed1"), ("seeds 1-3", m.part != "X2"), ("all", m.part != ""), ("COLO829, seeds 1-3", (m.part != "X2") & (m.line == "COLO829")), ("COLO829, all", m.line == "COLO829")]:
    k = m[q]
    a, b = k.sub_mb_outside_x_d, k.sub_mb_outside_x_v
    c, e = a - k.chr18_d, b - k.chr18_v
    rows.append({"part": lab, "n": len(k), "default": a.mean(), "v020": b.mean(), "ratio": a.mean() / b.mean(), "default, no chr18": c.mean(), "v020, no chr18": e.mean(), "ratio, no chr18": c.mean() / e.mean()})
r = pd.DataFrame(rows).round(3)
r.to_csv(OUT, sep="\t", index=False)
print(r.to_string(index=False))
