#!/usr/bin/env python
"""g0.py TABLES.csv OLD NEW OLD_FITS.tsv NEW_FITS.tsv OUT.tsv   gate G0

OLD and NEW hold {id}_{variant}/{id}_{variant}.* of the stored 0.2.0 fits (variant default) and of the 0.3.0rc1 fits
(variant v020); the FITS tables are those of score.py on the two folders, rows in the same order of mixtures.
Same means: purity and ploidy to 0.001, subclonal megabases to 1 Mb, both in the segment table (all subclonal
segments) and in score.py (on known truth outside the planted chromosomes). A fit whose two solutions tie to six
significant digits may differ; such fits are listed as tie, not as pass.
"""
import json
import sys

import pandas as pd

tables, old, new, fo, fn, out = sys.argv[1:]
ids = pd.read_csv(tables, keep_default_na=False).id.tolist()
fo, fn = pd.read_csv(fo, sep="\t"), pd.read_csv(fn, sep="\t")
assert len(fo) == len(fn) == len(ids)
rows = []
for i, k in enumerate(ids):
    r = {"id": k}
    seg, sol = {}, {}
    for t, d, v in (("old", old, "default"), ("new", new, "v020")):
        p = f"{d}/{k}_{v}/{k}_{v}"
        run = json.load(open(p + ".run.json"))
        seg[t] = pd.read_csv(p + ".segments.tsv", sep="\t")
        sol[t] = pd.read_csv(p + ".solutions.tsv", sep="\t")
        s = seg[t][seg[t].call == "subclonal"]
        r |= {f"purity_{t}": run["purity"], f"ploidy_{t}": run["ploidy"], f"n_seg_{t}": len(seg[t]),
              f"sub_mb_{t}": (s.end - s.start).sum() / 1e6}
    r["truth_mb_old"], r["truth_mb_new"] = fo.sub_mb_outside_x[i], fn.sub_mb_outside_x[i]
    r["same"] = all(abs(r[f"{a}_old"] - r[f"{a}_new"]) <= tol for a, tol in
                    (("purity", .001), ("ploidy", .001), ("sub_mb", 1), ("truth_mb", 1)))
    c = [x for x in seg["old"].columns if x in seg["new"].columns]
    r["segments_identical"] = len(seg["old"]) == len(seg["new"]) and seg["old"][c].equals(seg["new"][c])
    d = sol["old"].distance if "distance" in sol["old"] else pd.Series(dtype=float)
    r["tie_at_top"] = len(d) > 1 and sum(f"{x:.5e}" == f"{d.iloc[0]:.5e}" for x in d) > 1
    r["verdict"] = "pass" if r["same"] else "tie" if r["tie_at_top"] else "FAIL"
    rows.append(r)
t = pd.DataFrame(rows).round(6)
t.to_csv(out, sep="\t", index=False)
print(t.verdict.value_counts().to_string(), "\nsegment tables identical:", t.segments_identical.sum(), "of", len(t))
print(t[t.verdict != "pass"].to_string() if (t.verdict != "pass").any() else "no fit differs")
