#!/usr/bin/env python
"""check_splice.py BASE X SPLICED REGION...   rows outside the windows equal BASE, rows inside equal X, same number of bins"""
import sys

import pandas as pd

base, x, new, *regions = sys.argv[1:]
for kind in ("bins", "hap"):
    b, y, n = (pd.read_csv(f"{p}.{kind}.tsv.gz", sep="\t", dtype=str, keep_default_na=False) for p in (base, x, new))
    ins = []
    for t in (b, y, n):
        s, m = t.start.astype(int), pd.Series(False, index=t.index)
        for r in regions:
            c, _, w = r.partition(":")
            lo, hi = map(int, w.split("-"))
            m |= (t.chrom == c) & (s >= lo) & (s < hi)
        ins.append(m)
    assert kind == "hap" or len(b) == len(n), "number of bins"
    assert b[~ins[0]].reset_index(drop=True).equals(n[~ins[2]].reset_index(drop=True)), f"{kind} outside"
    cols = ["chrom", "start"] + (["ps"] if kind == "hap" else [])
    p, q = (t.sort_values(cols, kind="stable").reset_index(drop=True) for t in (y[ins[1]], n[ins[2]]))
    assert len(p) and p.equals(q), f"{kind} inside"
