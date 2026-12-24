#!/usr/bin/env python
"""Standard benchmark V1 to V8: wafel 0.2.0 (benchmarks/results) against 0.3.0
(benchmarks/results_0.3), genome by genome, matched on the design columns.

    python benchmarks/compare_versions.py

A fit is right when purity is within 0.05 and ploidy within 0.2 (column fit_ok).
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OLD, NEW = HERE / "results", HERE / "results_0.3"
FILES = {"V1": "v1.tsv", "V2": "v2.tsv", "V3": "v3_genomes.tsv", "V4": "v4_genomes.tsv", "V5": "v5_genomes.tsv",
         "V6": "v6_genomes.tsv", "V7": "v7_genomes.tsv", "V8": "v8_genomes.tsv"}


def design_columns(t):
    cols = list(t.columns)
    last = "variant" if "variant" in cols else "seed"
    d = cols[cols.index("error") + 1: cols.index(last) + 1]
    return d + [c for c in ("seg_penalty",) if c in cols and c not in d]


def main():
    rows = []
    for exp, f in FILES.items():
        o, n = pd.read_csv(OLD / f, sep="\t"), pd.read_csv(NEW / f, sep="\t")
        d = design_columns(o)
        m = o.merge(n, on=d, suffixes=("_o", "_n"))
        assert len(m) == len(o) == len(n), (exp, len(m), len(o), len(n))
        ro, rn = m.fit_ok_o.astype(bool), m.fit_ok_n.astype(bool)
        row = {"experiment": exp, "genomes": len(m), "right 0.2.0": int(ro.sum()), "right 0.3.0": int(rn.sum()),
               "lost": int((ro & ~rn).sum()), "won": int((~ro & rn).sum())}
        if "mb_subclonal_fp_o" in m:
            row["false Mb 0.2.0"] = round(m.mb_subclonal_fp_o.sum(), 1)
            row["false Mb 0.3.0"] = round(m.mb_subclonal_fp_n.sum(), 1)
            row["false Mb, right in both, 0.2.0"] = round(m[ro & rn].mb_subclonal_fp_o.sum(), 1)
            row["false Mb, right in both, 0.3.0"] = round(m[ro & rn].mb_subclonal_fp_n.sum(), 1)
        rows.append(row)
    with pd.option_context("display.width", 250):
        print(pd.DataFrame(rows).to_string(index=False))
    for lab, d in (("0.2.0", OLD), ("0.3.0", NEW)):
        e = pd.read_csv(d / "v3_events.tsv", sep="\t")
        g = pd.read_csv(d / "v3_genomes.tsv", sep="\t")
        k = e[(e.ccf >= 0.2) & (e.length_mb >= 5)]
        dd = e[e.fit_ok.astype(bool) & e.detected.astype(bool) & e.frac_hat.notna()]
        print(f"V3 {lab}: true purity, CCF >= 0.2 and >= 5 Mb found {int(k.or_detected.sum())} of {len(k)}; CCF 0.1 found "
              f"{int(e[e.ccf < 0.15].or_detected.sum())} of {int((e.ccf < 0.15).sum())}; false Mb with the true purity "
              f"{g.or_mb_subclonal_fp.sum():.0f}; own right fits: interval covers {int(dd.covered.sum())} of {len(dd)} "
              f"({100 * dd.covered.mean():.0f}%), mean error {dd.frac_err.mean():+.4f}")
    for lab, d in (("0.2.0", OLD), ("0.3.0", NEW)):
        h = pd.read_csv(d / "v8_homdels.tsv", sep="\t")
        s = pd.read_csv(d / "v8_subclonal.tsv", sep="\t")
        h, s = h[h.variant == "default"], s[s.variant == "default"]
        print(f"V8 {lab}, default variant: clonal homozygous deletions called zero {int((h.outcome == 'zero').sum())} of {len(h)}; "
              f"subclonal ones found {int(s.detected.sum())} of {len(s)} (true purity: {int(s.or_detected.sum())})")


if __name__ == "__main__":
    main()
