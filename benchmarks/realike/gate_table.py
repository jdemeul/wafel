#!/usr/bin/env python
"""Gates of docs/dev/PLAN_0.3.md on the real-like simulated genomes, from the committed tables.

    python benchmarks/realike/gate_table.py [--out benchmarks/realike/gates_dev_holdout.tsv]

Compares two fits of the same cached genomes (wafel 0.2.0 and 0.3.0), for the dev set and
for the holdout set, which each version fitted once. A fit is right when purity is within
0.05 and ploidy within 0.2 (column fit_ok). Readings of the gates as fixed in the plan
before the holdout fit (amendment of 24 December, 02:10):

  F1  V9a: megabases of clonal truth called subclonal at most half of 0.2.0
  F2  V9b: number of planted events at f >= 0.2 found in right fits at least 95% of the
      number 0.2.0 finds in its right fits; two other readings are printed beside it
  F3  right fits in V9a and in V9b at most one fewer than 0.2.0
  F4  V9b, right fits: the interval covers the planted fraction in at least 85%
"""
import argparse
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SETS = {"dev": (HERE / "baseline_0.2.0", HERE / "dev_0.3.0"),
        "holdout": (HERE / "holdout_0.2.0", HERE / "holdout_0.3.0")}


def gates(old: Path, new: Path) -> dict:
    out = {}
    a0, a1 = pd.read_csv(old / "v9a_genomes.tsv", sep="\t"), pd.read_csv(new / "v9a_genomes.tsv", sep="\t")
    m = a0.merge(a1, on="key", suffixes=("_o", "_n"))
    assert len(m) == len(a0) == len(a1)
    out["V9a right fits"] = f"{int(m.fit_ok_o.sum())} -> {int(m.fit_ok_n.sum())} of {len(m)}"
    out["F1 V9a clonal truth called subclonal, Mb"] = f"{m.mb_subclonal_fp_o.sum():.0f} -> {m.mb_subclonal_fp_n.sum():.1f}"
    out["F1 met"] = bool(m.mb_subclonal_fp_n.sum() <= 0.5 * m.mb_subclonal_fp_o.sum())
    out["V9a of which on depth alone, Mb"] = f"{m.mb_fp_depth_o.sum():.0f} -> {m.mb_fp_depth_n.sum():.1f}"
    out["V9a of which haplotype fraction towards 0.5, Mb"] = f"{m.mb_fp_towards_half_o.sum():.0f} -> {m.mb_fp_towards_half_n.sum():.1f}"
    g0, g1 = pd.read_csv(old / "v9b_genomes.tsv", sep="\t"), pd.read_csv(new / "v9b_genomes.tsv", sep="\t")
    mg = g0.merge(g1, on="key", suffixes=("_o", "_n"))
    assert len(mg) == len(g0) == len(g1)
    lost = mg[mg.fit_ok_o.astype(bool) & ~mg.fit_ok_n.astype(bool)]
    won = mg[~mg.fit_ok_o.astype(bool) & mg.fit_ok_n.astype(bool)]
    out["V9b right fits"] = f"{int(mg.fit_ok_o.sum())} -> {int(mg.fit_ok_n.sum())} of {len(mg)} (lost {len(lost)}, won {len(won)})"
    out["F3 met"] = bool(m.fit_ok_n.sum() >= m.fit_ok_o.sum() - 1 and mg.fit_ok_n.sum() >= mg.fit_ok_o.sum() - 1)
    out["V9b clonal truth called subclonal, Mb"] = f"{mg.mb_subclonal_fp_o.sum():.0f} -> {mg.mb_subclonal_fp_n.sum():.1f}"
    e0, e1 = pd.read_csv(old / "v9b_events.tsv", sep="\t"), pd.read_csv(new / "v9b_events.tsv", sep="\t")
    me = e0.merge(e1, on=["key", "chrom", "start", "end"], suffixes=("_o", "_n"))
    assert len(me) == len(e0) == len(e1)
    ro, rn, hi = me.fit_ok_o.astype(bool), me.fit_ok_n.astype(bool), me.f_o >= 0.2
    n_o, n_n = int(me[ro & hi].detected_o.sum()), int(me[rn & hi].detected_n.sum())
    out["F2 events at f >= 0.2 found in right fits"] = f"{n_o} of {int((ro & hi).sum())} -> {n_n} of {int((rn & hi).sum())} ({100 * n_n / n_o:.1f}%)"
    out["F2 met"] = bool(n_n >= 0.95 * n_o)
    fo = me[ro & hi & me.detected_o.astype(bool)]
    fb = fo[fo.fit_ok_n.astype(bool)]
    out["F2, within fits right in both"] = f"{int(fb.detected_n.sum())} of {len(fb)} ({100 * fb.detected_n.mean():.1f}%)"
    strict = (fo.detected_n.astype(bool) & fo.fit_ok_n.astype(bool))
    out["F2, events of lost fits counted as missed"] = f"{int(strict.sum())} of {len(fo)} ({100 * strict.mean():.1f}%)"
    out["events at f = 0.1 found in right fits"] = f"{int(me[ro & ~hi].detected_o.sum())} of {int((ro & ~hi).sum())} -> {int(me[rn & ~hi].detected_n.sum())} of {int((rn & ~hi).sum())}"
    do = me[ro & me.detected_o.astype(bool) & me.frac_hat_o.notna()]
    dn = me[rn & me.detected_n.astype(bool) & me.frac_hat_n.notna()]
    out["F4 interval covers the planted fraction"] = f"{int(do.covered_o.sum())} of {len(do)} ({100 * do.covered_o.mean():.0f}%) -> {int(dn.covered_n.sum())} of {len(dn)} ({100 * dn.covered_n.mean():.1f}%)"
    out["F4 met"] = bool(dn.covered_n.mean() >= 0.85)
    out["mean error of the fraction, right fits"] = f"{do.frac_err_o.mean():+.4f} -> {dn.frac_err_n.mean():+.4f}"
    out["median width of the interval"] = f"{do.frac_width_o.median():.3f} -> {dn.frac_width_n.median():.3f}"
    oo = me[me.or_detected_o.astype(bool) & me.or_frac_err_o.notna()]
    on = me[me.or_detected_n.astype(bool) & me.or_frac_err_n.notna()]
    out["purity and ploidy given: events found"] = f"{len(oo)} -> {len(on)} of {len(me)}"
    out["purity and ploidy given: mean error"] = f"{oo.or_frac_err_o.mean():+.4f} -> {on.or_frac_err_n.mean():+.4f}"
    out["purity and ploidy given: coverage"] = f"{100 * oo.or_covered_o.mean():.0f}% -> {100 * on.or_covered_n.mean():.0f}%"
    t0, t1 = pd.read_csv(old / "v10_genomes.tsv", sep="\t"), pd.read_csv(new / "v10_genomes.tsv", sep="\t")
    mt = t0.merge(t1, on="key", suffixes=("_o", "_n"))
    for grp, d in mt.groupby("group_o"):
        out[f"V10 {grp} right fits"] = f"{int(d.fit_ok_o.sum())} -> {int(d.fit_ok_n.sum())} of {len(d)}"
    detail = {
        "fits lost": [f"{r.archetype_o} purity {r.purity_o} {r.depth_o}x f {r.f_o}: {r.purity_hat_n:.2f} / {r.ploidy_hat_n:.2f}" for r in lost.itertuples()],
        "fits won": [f"{r.archetype_o} purity {r.purity_o} {r.depth_o}x f {r.f_o}" for r in won.itertuples()],
        "events lost in fits right in both": {" ".join(map(str, k)): int(v) for k, v in
                                              me[ro & rn & me.detected_o.astype(bool) & ~me.detected_n.astype(bool)]
                                              .groupby(["archetype_o", "purity_o", "depth_o", "f_o"]).size().items()},
    }
    return out, detail


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(HERE / "gates_dev_holdout.tsv"))
    a = ap.parse_args()
    rows, details = {}, {}
    for name, (old, new) in SETS.items():
        rows[name], details[name] = gates(old, new)
    tab = pd.DataFrame(rows)
    tab.index.name = "0.2.0 -> 0.3.0"
    tab.to_csv(a.out, sep="\t")
    with pd.option_context("display.width", 250, "display.max_colwidth", 80):
        print(tab.to_string())
    for name, d in details.items():
        print(f"\n{name}:")
        for k, v in d.items():
            print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
