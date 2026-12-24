#!/usr/bin/env python
"""undiluted_classes.py FITS TARGETS OUT   megabases of the 0.2.0 calls on clonal truth of the undiluted lines, by class of
benchmarks/realcounts/d1_targets.tsv, that each variant still calls subclonal (overlap, as in d1_check.py)"""
import glob
import sys

import pandas as pd

fits, targets, out = sys.argv[1:]
t = pd.read_csv(targets, sep="\t")
rows = []
for p in sorted(glob.glob(f"{fits}/*_undiluted_*/*.segments.tsv")):
    name = p.split("/")[-1][:-len(".segments.tsv")]
    line, v = name.split("_undiluted_")
    s = pd.read_csv(p, sep="\t")
    s = s[s.call == "subclonal"]
    r = {"line": line, "variant": v}
    for c, d in t[t.line == line].groupby("cls"):
        ov = [sum(max(0, min(x.end, e) - max(x.start, b)) for b, e in s.loc[s.chrom == x.chrom, ["start", "end"]].itertuples(index=False))
              for x in d.itertuples()]
        r[c] = f"{sum(ov) / 1e6:.1f} of {(d.end - d.start).sum() / 1e6:.1f}"
    rows.append(r)
d = pd.DataFrame(rows)
d.to_csv(out, sep="\t", index=False)
print(d.to_string())
