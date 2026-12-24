#!/usr/bin/env python
"""splice.py BASE X OUT REGION...   put the rows of the regions from the X counts into the BASE counts

REGION is a chromosome (chr10) or a window CHROM:START-END, 0-based half-open, on bin edges. A bin belongs to a
window when it starts in it. bins has one row per bin, hap one per bin and phase set.
"""
import shutil
import sys

import pandas as pd

base, x, out, *regions = sys.argv[1:]
want = {}
for r in regions:
    c, _, span = r.partition(":")
    want.setdefault(c, []).append(tuple(int(v) for v in span.split("-")) if span else None)
if any(None in w and len(w) > 1 for w in want.values()):
    sys.exit("a chromosome is given both whole and as windows")


def replace(b, y, windows, name):
    """rows of one chromosome with those of the windows taken from y, in the order of the tables"""
    if windows == [None]:
        return y
    sb, sy = b.start.astype(int), y.start.astype(int)
    if not (sb.is_monotonic_increasing and sy.is_monotonic_increasing):
        sys.exit(f"{name}: rows not sorted by start")
    parts, at = [], -1
    for lo, hi in sorted(windows):
        if lo < at or hi <= lo:
            sys.exit("windows overlap or are empty")
        parts += [b[(sb >= at) & (sb < lo)], y[(sy >= lo) & (sy < hi)]]
        at = hi
    return pd.concat(parts + [b[sb >= at]])


for kind in ("bins", "hap"):
    b, y = (pd.read_csv(f"{p}.{kind}.tsv.gz", sep="\t", dtype=str, keep_default_na=False) for p in (base, x))
    y = y[y.chrom.isin(want)]
    if list(b.columns) != list(y.columns) or set(y.chrom) != set(want):
        sys.exit(f"{kind}: columns or chromosomes do not match")
    new = pd.concat([replace(b[b.chrom == c], y[y.chrom == c], want[c], f"{kind} {c}") if c in want else b[b.chrom == c]
                     for c in dict.fromkeys(b.chrom)])
    if kind == "bins" and len(new) != len(b):
        sys.exit("bins: number of rows changed")
    new.to_csv(f"{out}.{kind}.tsv.gz", sep="\t", index=False)
shutil.copy(f"{base}.count_qc.json", f"{out}.count_qc.json")
