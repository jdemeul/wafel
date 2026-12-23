"""Summary tables of V9a, V9b and V10 and the simulator's acceptance targets T1 to T4
(docs/dev/PLAN_0.3.md, section 2), computed from the per-genome and per-event tables that
run_benchmarks.py (or benchmarks/realike/fit_cached.py) writes.

    python -m wbench.realike_summary RESULTS_DIR      (from benchmarks/)

Definitions of the targets, fixed here:

- T1 (amended 23 December, late night): V9a genomes at purity 1 with ``real_tags``, Mb
  of clonal truth called subclonal as a share of the clonal genome, per genome:
  resting on depth alone (mb_fp_depth) 0.5 to 3% at timing_sd 0.008 and 4 to 9% at
  0.027; on a haplotype fraction pulled towards 0.5 on an imbalanced truth state
  (mb_fp_towards_half) 1 to 8%. Met when every genome meets both.
- T2: V9b with purity and ploidy given (oracle), events whose state pair is exact: the
  mean error of the fraction lies in -0.06 to -0.02 for the derived states 2+0 and 2+1
  (each pooled over all V9b genomes in which it occurs).
- T3: V9b, fits right by the usual tolerance (purity within 0.05, ploidy within 0.2),
  events with an exact state pair: the 95% interval covers the planted fraction in 55
  to 80% of them.
- T4: every matched genome of V9a and V9b: ``kappa`` in 1.05 to 1.3 and ``phi_b`` in 1.0
  to 1.4; met when at least 90% of the genomes have both in range.

Two further targets (plan amendment of 23 December, night):

- P1, phasing: V9a genomes at purity 1 with ``real_tags``: share of tagged molecules on
  the minority side of their piece in clonal LOH (phasing_stats.minority_by_cut) for
  uncut pieces in 3 to 6.5% and for 50 kb pieces in 1.2 to 2.8%; pooled over the
  genomes as the mean weighted by the LOH segment Mb.
- G1, GC: V9a ``hypo`` genomes at purity 1 with timing_sd 0.027: r between the log
  depth ratio of 1 Mb windows and their GC, centred within segments of 5 Mb or more
  (depth_stats.gc_wave_corr), in 0.38 to 0.58 in each.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

T1_DEPTH = {0.008: (0.5, 3.0), 0.027: (4.0, 9.0)}
T1_HALF = (1.0, 8.0)
T2_RANGE = (-0.06, -0.02)
T3_RANGE = (0.55, 0.80)
T4_KAPPA = (1.05, 1.3)
T4_PHI = (1.0, 1.4)
T4_SHARE = 0.9
P1_UNCUT = (3.0, 6.5)
P1_50KB = (1.2, 2.8)
P1_10KB = (0.7, 1.8)
G1_RANGE = (0.38, 0.58)


def _bool(s) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1", "1.0"])


def load(results: Path) -> dict[str, pd.DataFrame]:
    out = {}
    for name in ("v9a_genomes", "v9b_genomes", "v9b_events", "v10_genomes"):
        p = Path(results) / f"{name}.tsv"
        if p.exists():
            df = pd.read_csv(p, sep="\t")
            for c in ("fit_ok", "detected", "or_detected", "covered", "or_covered"):
                if c in df:
                    df[c] = _bool(df[c].where(df[c].notna(), "nan")) & df[c].notna()
            out[name] = df
    return out


def _fp_cols(df, pre=""):
    d = df.copy()
    d[f"{pre}mb_fp_hap"] = d[f"{pre}mb_fp_baf_near"] + d[f"{pre}mb_fp_baf_far"]
    return d


def v9a_tables(d) -> dict[str, pd.DataFrame]:
    g = _fp_cols(d["v9a_genomes"])
    g["pct_fp"] = 100.0 * g["mb_subclonal_fp"] / g["mb_clonal_truth"]
    cols = ["archetype", "purity", "tags", "timing_sd", "fit_ok", "purity_hat", "ploidy_hat", "true_ploidy",
            "mb_clonal_truth", "mb_subclonal_fp", "pct_fp", "mb_fp_depth", "mb_fp_baf_near", "mb_fp_baf_far",
            "mb_fp_towards_half",
            "or_mb_subclonal_fp", "kappa", "phi_b", "timing_sd_realised", "n_segments"]
    per = g[[c for c in cols if c in g]].sort_values(["archetype", "purity", "tags", "timing_sd"],
                                                    ascending=[True, False, True, True])
    marg = []
    for f in ("archetype", "purity", "tags", "timing_sd"):
        for v, x in g.groupby(f):
            marg.append(dict(factor=f, level=v, genomes=len(x), right_fits=int(x["fit_ok"].sum()),
                             mean_mb_fp=x["mb_subclonal_fp"].mean(), mean_pct_fp=x["pct_fp"].mean(),
                             mean_mb_fp_depth=x["mb_fp_depth"].mean(), mean_mb_fp_hap=x["mb_fp_hap"].mean(),
                             mean_or_mb_fp=x["or_mb_subclonal_fp"].mean()))
    return {"v9a_per_genome": per, "v9a_by_factor": pd.DataFrame(marg)}


def v9b_tables(d) -> dict[str, pd.DataFrame]:
    g, e = d["v9b_genomes"], d["v9b_events"]
    out = {}
    fits = []
    for keys, x in g.groupby(["archetype", "purity", "depth"]):
        fits.append(dict(zip(["archetype", "purity", "depth"], keys), genomes=len(x), right_fits=int(x["fit_ok"].sum()),
                         wrong=";".join(f"f={r.f}:{r.purity_hat:.2f}/{r.ploidy_hat:.2f}" for r in x[~x["fit_ok"]].itertuples())))
    out["v9b_fits"] = pd.DataFrame(fits)
    rows = []
    for f, x in e.groupby("ccf"):
        rf = x[x["fit_ok"]]
        ex = rf[rf["state_class"] == "exact"]
        orx = x[x["or_state_class"] == "exact"]
        rows.append(dict(f=f, events=len(x), events_in_right_fits=len(rf), found_right_fits=int(rf["detected"].sum()),
                         exact_right_fits=len(ex), covered_right_fits=int(ex["covered"].sum()),
                         mean_err_right_fits=ex["frac_err"].mean(), or_found=int(x["or_detected"].sum()),
                         or_exact=len(orx), or_covered=int(orx["or_covered"].sum()), or_mean_err=orx["or_frac_err"].mean()))
    out["v9b_by_f"] = pd.DataFrame(rows)
    rows = []
    for st, x in e.groupby("type"):
        orx = x[x["or_state_class"] == "exact"]
        rf = x[x["fit_ok"] & (x["state_class"] == "exact")]
        rows.append(dict(state=st, events=len(x), or_exact=len(orx), or_mean_err=orx["or_frac_err"].mean(),
                         or_covered=int(orx["or_covered"].sum()), exact_right_fits=len(rf),
                         mean_err_right_fits=rf["frac_err"].mean(), covered_right_fits=int(rf["covered"].sum())))
    out["v9b_by_state"] = pd.DataFrame(rows)
    gg = _fp_cols(g)
    gg["pct_fp"] = 100.0 * gg["mb_subclonal_fp"] / gg["mb_clonal_truth"]
    out["v9b_false_subclonal"] = (gg.groupby(["archetype", "purity", "depth"])
                                  .agg(genomes=("pct_fp", "size"), mean_mb_fp=("mb_subclonal_fp", "mean"),
                                       mean_pct_fp=("pct_fp", "mean"), mean_mb_fp_depth=("mb_fp_depth", "mean"),
                                       mean_mb_fp_hap=("mb_fp_hap", "mean")).reset_index())
    return out


def v10_tables(d) -> dict[str, pd.DataFrame]:
    g = d["v10_genomes"]
    rows = []
    for keys, x in g.groupby(["group", "cover", "noise", "purity"]):
        rows.append(dict(zip(["group", "cover", "noise", "purity"], keys), genomes=len(x),
                         right_fits=int(x["fit_ok"].sum()),
                         classes=";".join(f"{k}:{v}" for k, v in x["fit_class"].value_counts().items()),
                         truth_rank=";".join(str(v) for v in x["truth_rank"])))
    by = pd.DataFrame(rows)
    grp = (g.groupby(["group", "noise"]).agg(genomes=("fit_ok", "size"), right_fits=("fit_ok", "sum")).reset_index())
    return {"v10_by_cell": by, "v10_by_group": grp}


def targets(d) -> pd.DataFrame:
    rows = []
    if "v9a_genomes" in d:
        g = d["v9a_genomes"]
        x = g[(g["purity"] == 1.0) & (g["tags"] == "real_tags")]
        parts, ok = [], len(x) > 0
        for r in x.itertuples():
            dep = 100.0 * r.mb_fp_depth / r.mb_clonal_truth
            half = 100.0 * r.mb_fp_towards_half / r.mb_clonal_truth
            lo, hi = T1_DEPTH[r.timing_sd]
            m = (lo <= dep <= hi) and (T1_HALF[0] <= half <= T1_HALF[1])
            ok &= m
            parts.append(f"{r.archetype}/{r.timing_sd}: depth alone {dep:.2f}% ({r.mb_fp_depth:.1f} Mb), "
                         f"towards 0.5 {half:.2f}% ({r.mb_fp_towards_half:.1f} Mb), all {r.mb_subclonal_fp:.1f} "
                         f"of {r.mb_clonal_truth:.0f} Mb{'' if m else ' (missed)'}")
        rows.append(dict(target="T1", condition="V9a, purity 1, real_tags, per genome: depth alone 0.5 to 3% "
                         "(timing 0.008) or 4 to 9% (0.027); haplotype fraction towards 0.5 on an imbalanced "
                         "state 1 to 8%", achieved="; ".join(parts), value=np.nan, met=bool(ok)))
    if "v9b_events" in d:
        e = d["v9b_events"]
        orx = e[e["or_state_class"] == "exact"]
        parts, ok = [], True
        for st in ("2+0", "2+1"):
            y = orx[orx["type"] == st]
            m = y["or_frac_err"].mean()
            parts.append(f"{st}: {m:+.4f} over {len(y)} events")
            ok &= bool(len(y) and T2_RANGE[0] <= m <= T2_RANGE[1])
        rows.append(dict(target="T2", condition="V9b, purity and ploidy given: mean error of the fraction in -0.06 "
                         "to -0.02 for 2+0 and 2+1", achieved="; ".join(parts), value=np.nan, met=ok))
        rf = e[e["fit_ok"] & (e["state_class"] == "exact")]
        k, n = int(rf["covered"].sum()), len(rf)
        p = k / n if n else np.nan
        rows.append(dict(target="T3", condition="V9b, right fits: intervals cover the planted fraction in 55 to 80%",
                         achieved=f"{k} of {n} ({100 * p:.0f}%)", value=p,
                         met=bool(n and T3_RANGE[0] <= p <= T3_RANGE[1])))
    if "v9a_genomes" in d and "minority_uncut_pct" in d["v9a_genomes"]:
        g = d["v9a_genomes"]
        x = g[(g["purity"] == 1.0) & (g["tags"] == "real_tags")]
        w = x["mb_segments"]
        vals = {}
        for key, rng in (("minority_uncut_pct", P1_UNCUT), ("minority_50kb_pct", P1_50KB),
                         ("minority_10kb_pct", P1_10KB)):
            vals[key] = (float(np.average(x[key], weights=w)), rng)
        per = "; ".join(f"{a}/{t}: uncut {u:.2f}%, 500 kb {f5:.2f}%, 50 kb {f:.2f}%, 10 kb {k:.2f}% ({m:.0f} Mb)" for a, t, u, f5, f, k, m in
                        zip(x["archetype"], x["timing_sd"], x["minority_uncut_pct"], x["minority_500kb_pct"],
                            x["minority_50kb_pct"], x["minority_10kb_pct"], w))
        rows.append(dict(target="P1", condition="V9a, purity 1, real_tags: minority share in clonal LOH, uncut pieces "
                         "3 to 6.5%, 50 kb 1.2 to 2.8%, 10 kb 0.7 to 1.8% (mean weighted by LOH segment Mb)",
                         achieved=f"uncut {vals['minority_uncut_pct'][0]:.2f}%, 50 kb {vals['minority_50kb_pct'][0]:.2f}%, "
                         f"10 kb {vals['minority_10kb_pct'][0]:.2f}%; " + per,
                         value=np.nan, met=all(r[0] <= v <= r[1] for v, r in vals.values())))
        if "ph_mixed_pct" in x:
            mixed = float(np.average(x["ph_mixed_pct"], weights=x["ph_n_windows"]))
            over = float(np.average(x["st_pieces_over10_pct"], weights=x["st_n_pieces_500"]))
            rows.append(dict(target="P2", condition="V9a, purity 1, real_tags: mixed 100 kb windows 5 to 7%; pieces "
                             "(500 molecules or more) above 10% minority 6 to 14% (pooled over genomes)",
                             achieved=f"mixed {mixed:.2f}%, pieces above 10% {over:.2f}%; per genome " + "; ".join(
                                 f"{a}/{t}: mixed {m:.2f}%, over 10% {o:.2f}%, stretches {s_:.2f} per Mb holding "
                                 f"{sm:.2f}% of molecules, {ed:.0f}% at a piece edge, bin minority {bm:.2f}%"
                                 for a, t, m, o, s_, sm, ed, bm in zip(x["archetype"], x["timing_sd"], x["ph_mixed_pct"],
                                                                     x["st_pieces_over10_pct"], x["st_stretches_per_mb"],
                                                                     x["st_stretch_mol_pct"], x["st_edge_pct"],
                                                                     x["st_bin_minority_pct"])),
                             value=np.nan, met=bool(5.0 <= mixed <= 7.0 and 6.0 <= over <= 14.0)))
            v = g[(g["purity"] == 1.0) & (g["tags"] == "real_vote")]
            mv = float(np.average(v["ph_mixed_pct"], weights=v["ph_n_windows"])) if len(v) else np.nan
            rows.append(dict(target="P3", condition="V9a, purity 1, real_vote: mixed 100 kb windows 2 to 3% (pooled)",
                             achieved=f"{mv:.2f}%; per genome " + "; ".join(
                                 f"{a}/{t}: {m:.2f}%" for a, t, m in zip(v["archetype"], v["timing_sd"], v["ph_mixed_pct"])),
                             value=mv, met=bool(2.0 <= mv <= 3.0)))
        y = g[(g["purity"] == 1.0) & (g["archetype"] == "hypo") & (g["timing_sd"] == 0.027)]
        rows.append(dict(target="G1", condition="V9a, hypo, purity 1, timing 0.027: r of 1 Mb log depth ratio with "
                         "1 Mb GC within segments of 5 Mb or more in 0.38 to 0.58",
                         achieved="; ".join(f"{t}: r {r:.3f}, slope {sl:.2f} over {n} windows" for t, r, sl, n in
                                            zip(y["tags"], y["gc_r"], y["gc_slope"], y["n_windows"])),
                         value=float(y["gc_r"].mean()), met=bool(len(y) and y["gc_r"].between(*G1_RANGE).all())))
    gs = [d[k] for k in ("v9a_genomes", "v9b_genomes") if k in d]
    if gs:
        g = pd.concat(gs, ignore_index=True)
        ink = g["kappa"].between(*T4_KAPPA)
        inp = g["phi_b"].between(*T4_PHI)
        both = int((ink & inp).sum())
        rows.append(dict(target="T4", condition="kappa 1.05 to 1.3 and phi_b 1.0 to 1.4 in matched genomes (V9a, V9b); "
                         "met when 90% or more have both",
                         achieved=f"both in range in {both} of {len(g)}; kappa in range {int(ink.sum())}, median "
                         f"{g['kappa'].median():.3f} ({g['kappa'].min():.3f} to {g['kappa'].max():.3f}); phi_b in range "
                         f"{int(inp.sum())}, median {g['phi_b'].median():.3f} ({g['phi_b'].min():.3f} to "
                         f"{g['phi_b'].max():.3f})", value=both / len(g), met=bool(both >= T4_SHARE * len(g))))
    return pd.DataFrame(rows)


def write(results: Path) -> list[Path]:
    d = load(results)
    tabs = {}
    if "v9a_genomes" in d:
        tabs.update(v9a_tables(d))
    if "v9b_events" in d:
        tabs.update(v9b_tables(d))
    if "v10_genomes" in d:
        tabs.update(v10_tables(d))
    tabs["targets"] = targets(d)
    made = []
    outdir = Path(results) / "summary"
    outdir.mkdir(exist_ok=True)
    for k, v in tabs.items():
        p = outdir / f"{k}.tsv"
        v.to_csv(p, sep="\t", index=False, float_format="%.6g")
        made.append(p)
    return made


if __name__ == "__main__":
    for p in write(Path(sys.argv[1])):
        print(p)
