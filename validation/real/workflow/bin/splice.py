#!/usr/bin/env python
"""splice.py BASE X OUT CHROM...   put the rows of CHROM from the X counts into the BASE counts"""
import shutil
import sys

import pandas as pd

base, x, out, *chroms = sys.argv[1:]
for kind in ("bins", "hap"):
    b, y = (pd.read_csv(f"{p}.{kind}.tsv.gz", sep="\t", dtype=str, keep_default_na=False) for p in (base, x))
    y = y[y.chrom.isin(chroms)]
    if list(b.columns) != list(y.columns) or set(y.chrom) != set(chroms):
        sys.exit(f"{kind}: columns or chromosomes do not match")
    new = pd.concat([y[y.chrom == c] if c in chroms else b[b.chrom == c] for c in dict.fromkeys(b.chrom)])
    if kind == "bins" and len(new) != len(b):
        sys.exit("bins: number of rows changed")
    new.to_csv(f"{out}.{kind}.tsv.gz", sep="\t", index=False)
shutil.copy(f"{base}.count_qc.json", f"{out}.count_qc.json")
