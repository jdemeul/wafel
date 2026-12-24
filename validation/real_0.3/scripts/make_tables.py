#!/usr/bin/env python
"""make_tables.py MIXTURES.csv OUT.csv   the 66 stored matched tables of round 1 in the format score.py reads

MIXTURES.csv is validation/real/workflow/assets/mixtures.csv (stage 3 and the dilutions). Adds the undiluted lines
(set undiluted), and each dilution twice: TNu, unused normal reads, and TNf, fixed normal (sets dilution_TNu and
dilution_TNf; with the 30x subsample of the undiluted tumour, purity 1.0, in TNf only).
"""
import sys

import pandas as pd

m = pd.read_csv(sys.argv[1], keep_default_na=False, dtype=str)
s3, dil = m[m.set != "dilution"], m[m.set == "dilution"]
rows = []
for line, d in dil.groupby("line"):
    base = d.iloc[0].to_dict()
    rows.append({**base, "id": f"{line}_undiluted", "purity": "1.0", "depth": "0", "set": "undiluted"})
    for mode in ("TNu", "TNf"):
        for r in d.to_dict("records") + ([{**base, "purity": "1.0"}] if mode == "TNf" else []):
            rows.append({**r, "id": f"{line}_c{r['purity']}_{mode}", "set": f"dilution_{mode}"})
out = pd.concat([pd.DataFrame(rows), s3])[m.columns]
assert len(out) == 66 and out.id.is_unique, len(out)
out.to_csv(sys.argv[2], index=False)
