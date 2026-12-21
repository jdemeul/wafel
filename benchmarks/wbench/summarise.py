"""Summary tables and headline values computed from the per-experiment TSVs.

Used by run_benchmarks.py (summary.json) and make_report.py (tables in
docs/VALIDATION.md), so that every number in the report comes from the TSVs.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

Z95 = float(norm.isf(0.025))


def wilson(k: int, n: int, z: float = Z95) -> tuple[float, float]:
    """Wilson score 95% interval for a binomial proportion k/n."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def rate(k, n) -> dict:
    k, n = int(k), int(n)
    lo, hi = wilson(k, n)
    return dict(k=k, n=n, p=(k / n if n else np.nan), lo=lo, hi=hi)


def fmt_rate(r: dict, pct: bool = True) -> str:
    if r["n"] == 0:
        return "0/0"
    if pct:
        return f"{r['k']}/{r['n']} ({100 * r['p']:.0f}%, {100 * r['lo']:.0f}-{100 * r['hi']:.0f})"
    return f"{r['k']}/{r['n']}"


def _k(s) -> int:
    return int(np.nansum(np.asarray(s, float)))


def load(results: Path) -> dict[str, pd.DataFrame]:
    out = {}
    for p in sorted(Path(results).glob("*.tsv")):
        out[p.stem] = pd.read_csv(p, sep="\t", keep_default_na=True, na_values=[""])
    for df in out.values():
        for c in ("flags", "fit_flags", "rank1_flags", "call_flags", "mid_flags", "error", "or_call_flags",
                  "or_mid_flags", "state_class", "or_state_class", "status"):
            if c in df.columns:
                df[c] = df[c].fillna("").astype(str)
    return out


def _bool(s) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1", "1.0"])


def _med(x, fmt="{:.3g}") -> str:
    x = pd.to_numeric(pd.Series(x), errors="coerce").dropna()
    return fmt.format(float(x.median())) if len(x) else "NA"


def _status_counts(df) -> str:
    s = df["status"].value_counts()
    return ", ".join(f"{k} {v}" for k, v in s.items())


# --------------------------------------------------------------------------- #
# V1
# --------------------------------------------------------------------------- #
def v1_tables(d):
    df = d["v1"].copy()
    rows = []
    for (prof, mode, p, dep), g in df.groupby(["profile", "mode", "purity", "depth"]):
        ok = g[g.status != "error"]
        rows.append({
            "profile": prof, "mode": mode, "purity": p, "depth": dep, "genomes": len(g),
            "errors": int((g.status == "error").sum()),
            "nonaberrant": fmt_rate(rate(_bool(g.nonaberrant).sum() if "nonaberrant" in g else 0, len(g)), False),
            "genomes with any subclonal call": fmt_rate(rate((ok.n_subclonal > 0).sum(), len(g)), False),
            "subclonal segments (Mb)": f"{_k(ok.n_subclonal)} ({ok.mb_subclonal.sum():.1f})",
            "false / called breakpoints": f"{_k(ok.n_false_bp)}/{_k(ok.n_called_bp)}",
            "het-desert edges without a true boundary": _k(ok.get("n_desert_bp", pd.Series(dtype=float))),
            "true breakpoints found": f"{_k(ok.n_true_bp_found)}/{_k(ok.n_true_bp)}",
            "correct clonal state, median (min)": (f"{ok.frac_correct_as.median():.3f} ({ok.frac_correct_as.min():.3f})"
                                                   if prof == "aberrant" else "NA"),
            "fit ok": fmt_rate(rate(_bool(ok.fit_ok).sum(), len(g)), False) if prof == "aberrant" else "NA",
            "truth homdel > 2%": int(_bool(g.get("truth_violates_homdel", pd.Series(False, index=g.index))).sum()),
            "median abs purity / ploidy error": (f"{ok.d_purity.abs().median():.3f} / {ok.d_ploidy.abs().median():.3f}"
                                                 if prof == "aberrant" else "NA"),
        })
    t = pd.DataFrame(rows).sort_values(["profile", "mode", "purity", "depth"])
    ab = df[df.profile == "aberrant"]
    fl = df[df.profile == "flat"]
    vals = dict(
        n_aberrant=len(ab), n_flat=len(fl), errors=int((df.status == "error").sum()),
        any_sub=rate((ab.n_subclonal > 0).sum(), len(ab)),
        sub_segments=_k(ab.n_subclonal), sub_mb=float(ab.mb_subclonal.sum()),
        genome_mb=float(ab.genome_mb.sum()),
        false_bp=_k(ab.n_false_bp), called_bp=_k(ab.n_called_bp),
        desert_bp=_k(ab.get("n_desert_bp", pd.Series(dtype=float))),
        fit_ok=rate(_bool(ab.fit_ok).sum(), len(ab)),
        correct_as_median=float(ab.frac_correct_as.median()), correct_as_min=float(ab.frac_correct_as.min()),
        flat_nonaberrant=rate(_bool(fl.nonaberrant).sum(), len(fl)),
        flat_any_sub=rate((fl.n_subclonal > 0).sum(), len(fl)),
        aberrant_nonaberrant=rate(_bool(ab.nonaberrant).sum(), len(ab)),
        errors_by_profile=df[df.status == "error"].profile.value_counts().to_dict(),
    )
    if "truth_violates_homdel" in ab:
        acc = ab[~_bool(ab.truth_violates_homdel)]
        vals["truth_homdel_genomes"] = int(_bool(ab.truth_violates_homdel).sum())
        vals["fit_ok_truth_acceptable"] = rate(_bool(acc.fit_ok).sum(), len(acc))
        vals["fit_ok_truth_homdel"] = rate(_bool(ab[_bool(ab.truth_violates_homdel)].fit_ok).sum(),
                                           int(_bool(ab.truth_violates_homdel).sum()))
    worst = ab.sort_values("frac_correct_as").head(3)
    vals["worst"] = worst[["purity", "depth", "mode", "seed", "frac_correct_as", "fit_class",
                           "d_purity", "d_ploidy", "n_subclonal"]].to_dict("records")
    return dict(v1_table=t), vals


# --------------------------------------------------------------------------- #
# V2
# --------------------------------------------------------------------------- #
def v2_tables(d):
    df = d["v2"].copy()
    df["fit_ok"] = _bool(df.fit_ok)
    df["rank_le2"] = pd.to_numeric(df.truth_rank, errors="coerce") <= 2
    df["wgd"] = _bool(df.wgd)

    def summ(g):
        return {"runs": len(g), "errors": int((g.status == "error").sum()),
                "rank 1 correct": fmt_rate(rate(g.fit_ok.sum(), len(g))),
                "truth at rank <= 2": fmt_rate(rate(g.rank_le2.sum(), len(g))),
                "median abs purity error": _med(g.d_purity.abs()),
                "median abs ploidy error": _med(g.d_ploidy.abs())}

    tabs = {}
    for fac in ("purity", "depth", "wgd", "burden"):
        rows = [dict({fac: k}, **summ(g)) for k, g in df.groupby(fac)]
        tabs[f"v2_by_{fac}"] = pd.DataFrame(rows)
    # outcome classes by truth WGD x subclonal burden
    has_truth = "true_frac_odd" in df
    if has_truth:
        df["truth_homdel"] = _bool(df.truth_violates_homdel)
        unid = (df.fit_class == "halved") & (df.true_frac_odd < 0.05)
        df.loc[unid, "fit_class"] = "halved_unidentifiable"
    cls = ["ok", "ploidy_ok_purity_off", "doubled", "halved", "halved_unidentifiable", "tripled", "x1.5",
           "other", "nonaberrant"]
    rows = []
    for (w, b), g in df.groupby(["wgd", "burden"]):
        r = {"true WGD": "yes" if w else "no", "subclonal burden": b, "runs": len(g)}
        for c in cls:
            r[c] = int((g.fit_class == c).sum())
        r["error"] = int((g.status == "error").sum())
        if has_truth:
            r["truth homdel > 2%"] = int(g.truth_homdel.sum())
            r["truth < 5% odd"] = int((g.true_frac_odd < 0.05).sum())
        rows.append(r)
    tabs["v2_classes"] = pd.DataFrame(rows)
    # flags
    fl = df.fit_flags.str.split(";").explode()
    fl = fl[fl != ""]
    ft = fl.value_counts().rename_axis("flag on chosen solution").reset_index(name="runs")
    ft["of"] = len(df)
    # flag usefulness: among runs with wrong fit, how often a flag fired
    wrong = df[~df.fit_ok]
    ft["runs with wrong fit carrying it"] = [int(wrong.fit_flags.str.contains(f, regex=False).sum()) for f in ft.iloc[:, 0]]
    ft["wrong fits"] = len(wrong)
    tabs["v2_flags"] = ft
    vals = dict(n=len(df), errors=int((df.status == "error").sum()),
                ok=rate(df.fit_ok.sum(), len(df)), rank_le2=rate(df.rank_le2.sum(), len(df)),
                classes=df.fit_class.value_counts().to_dict(),
                ok_by_purity={str(k): rate(g.fit_ok.sum(), len(g)) for k, g in df.groupby("purity")},
                ok_by_wgd={str(k): rate(g.fit_ok.sum(), len(g)) for k, g in df.groupby("wgd")},
                ok_by_burden={str(k): rate(g.fit_ok.sum(), len(g)) for k, g in df.groupby("burden")},
                wrong_flagged=rate((wrong.fit_flags != "").sum(), len(wrong)))
    if has_truth:
        ident = df[~df.truth_homdel & ~(df.wgd & (df.true_frac_odd < 0.05))]
        vals["ok_identifiable"] = rate(ident.fit_ok.sum(), len(ident))
        vals["n_truth_homdel"] = int(df.truth_homdel.sum())
        vals["n_wgd_no_odd"] = int((df.wgd & (df.true_frac_odd < 0.05)).sum())
        vals["ok_by_depth_identifiable"] = {str(k): rate(g.fit_ok.sum(), len(g)) for k, g in ident.groupby("depth")}
        vals["ok_by_purity_identifiable"] = {str(k): rate(g.fit_ok.sum(), len(g)) for k, g in ident.groupby("purity")}
    vals["n_restarted"] = int(df.fit_flags.fillna("").astype(str).str.contains("purity_restart").sum())
    vals["t_fit_median"] = round(float(df.t_fit.median()), 1)
    vals["t_fit_max"] = round(float(df.t_fit.max()), 1)
    okd = df[df.fit_ok]
    if "n_subclonal_fp" in okd:
        vals["fp_segments_correct_fits"] = f"{int(okd.n_subclonal_fp.sum())} segments in {int((okd.n_subclonal_fp > 0).sum())}/{len(okd)} correct fits"
        vals["fp_mb_gt5_correct_fits"] = rate(int((okd.mb_subclonal_fp > 5).sum()), len(okd))
    fails = df[~df.fit_ok].sort_values(["purity", "depth"])
    cols = ["purity", "depth", "wgd", "burden", "seed", "true_ploidy", "purity_hat", "ploidy_hat", "fit_class",
            "truth_rank", "fit_flags"] + (["true_frac_homdel", "true_frac_odd"] if has_truth else [])
    vals["failures"] = fails[cols].to_dict("records")
    return tabs, vals


# --------------------------------------------------------------------------- #
# V3 and other designed-event experiments
# --------------------------------------------------------------------------- #
def event_summary(g: pd.DataFrame, pre: str = "") -> dict:
    """Detection, state, fraction and boundary metrics of a set of event rows."""
    n = len(g)
    det = _bool(g[pre + "detected"]) if pre + "detected" in g else pd.Series(False, index=g.index)
    sc = g[pre + "state_class"] if pre + "state_class" in g else pd.Series("error", index=g.index)
    d = det
    exact = (sc == "exact") & d
    equiv = (sc == "equivalent") & d
    fe = pd.to_numeric(g.get(pre + "frac_err"), errors="coerce")[exact]
    cov = g.get(pre + "covered")
    cov = _bool(cov[exact]) if cov is not None else pd.Series(dtype=bool)
    return dict(
        n=n, detected=rate(d.sum(), n), exact=rate(exact.sum(), int(d.sum())),
        equivalent=rate(equiv.sum(), int(d.sum())), wrong=rate(((sc == "wrong") | (sc == "total_only")).__and__(d).sum(), int(d.sum())),
        frac_err_median=float(fe.median()) if len(fe) else np.nan,
        frac_abs_err_median=float(fe.abs().median()) if len(fe) else np.nan,
        coverage=rate(cov.sum(), len(cov)),
        width_median=float(pd.to_numeric(g.get(pre + "frac_width"), errors="coerce")[exact].median()) if exact.any() else np.nan,
        se_median=float(pd.to_numeric(g.get(pre + "frac_se"), errors="coerce")[exact].median()) if exact.any() else np.nan,
        bnd_median_kb=float(pd.to_numeric(g.get(pre + "bnd_err_kb"), errors="coerce")[d].median()) if d.any() else np.nan,
    )


def _ev_row(s: dict) -> dict:
    return {"events": s["n"], "detected": fmt_rate(s["detected"]),
            "pair exact (of detected)": fmt_rate(s["exact"], False),
            "equivalent pair": fmt_rate(s["equivalent"], False),
            "wrong pair": fmt_rate(s["wrong"], False),
            "median fraction error": "NA" if np.isnan(s["frac_err_median"]) else f"{s['frac_err_median']:+.3f}",
            "95% interval coverage": fmt_rate(s["coverage"]),
            "median boundary error (kb)": "NA" if np.isnan(s["bnd_median_kb"]) else f"{s['bnd_median_kb']:.0f}"}


def v3_tables(d):
    ev = d["v3_events"].copy()
    gen = d["v3_genomes"].copy()
    tabs, vals = {}, {}
    # detection grid: type x CCF rows, length columns, pooled over depth and purity
    rows = []
    for (t, c), g in ev.groupby(["type", "ccf"]):
        r = {"event": t, "CCF": c}
        for L, gl in g.groupby("length_mb"):
            r[f"{L:g} Mb"] = fmt_rate(rate(_bool(gl.detected).sum(), len(gl)), False)
        rows.append(r)
    tabs["v3_detect_grid"] = pd.DataFrame(rows)
    rows = []
    for (t, c), g in ev.groupby(["type", "ccf"]):
        r = {"event": t, "CCF": c}
        for L, gl in g.groupby("length_mb"):
            r[f"{L:g} Mb"] = fmt_rate(rate(_bool(gl.or_detected).sum(), len(gl)), False)
        rows.append(r)
    tabs["v3_detect_grid_oracle"] = pd.DataFrame(rows)
    # per type x depth x purity, auto and oracle
    rows = []
    for (t, dep, p), g in ev.groupby(["type", "depth", "purity"]):
        for lab, pre in (("fitted", ""), ("true purity/ploidy", "or_")):
            rows.append(dict({"event": t, "depth": dep, "purity": p, "purity/ploidy": lab}, **_ev_row(event_summary(g, pre))))
    tabs["v3_by_type_depth_purity"] = pd.DataFrame(rows)
    # fraction accuracy by CCF (events >= 10 Mb, exact pairs, fitted)
    rows = []
    for (t, c), g in ev[ev.length_mb >= 10].groupby(["type", "ccf"]):
        s = event_summary(g)
        so = event_summary(g, "or_")
        rows.append({"event": t, "CCF": c, "events (>= 10 Mb)": s["n"], "detected": fmt_rate(s["detected"], False),
                     "median fraction error": "NA" if np.isnan(s["frac_err_median"]) else f"{s['frac_err_median']:+.3f}",
                     "median abs error": "NA" if np.isnan(s["frac_abs_err_median"]) else f"{s['frac_abs_err_median']:.3f}",
                     "median 95% width": "NA" if np.isnan(s["width_median"]) else f"{s['width_median']:.3f}",
                     "coverage": fmt_rate(s["coverage"]),
                     "coverage (true purity/ploidy)": fmt_rate(so["coverage"]),
                     "equivalent pair": fmt_rate(s["equivalent"], False)})
    tabs["v3_fraction"] = pd.DataFrame(rows)
    # genomes: fit and false positives
    rows = []
    gen["fit_ok"] = _bool(gen.fit_ok)
    for (t, dep, p), g in gen.groupby(["type", "depth", "purity"]):
        rows.append({"event": t, "depth": dep, "purity": p, "genomes": len(g),
                     "errors": int((g.status == "error").sum()),
                     "fit ok": fmt_rate(rate(g.fit_ok.sum(), len(g)), False),
                     "fit classes": ", ".join(f"{k} {v}" for k, v in g.fit_class.value_counts().items()),
                     "false subclonal Mb (fitted)": f"{g.mb_subclonal_fp.sum():.1f}",
                     "false subclonal Mb (true p/p)": f"{g.or_mb_subclonal_fp.sum():.1f}",
                     "genome Mb": f"{g.genome_mb.sum():.0f}"})
    tabs["v3_genomes"] = pd.DataFrame(rows)
    rows = []
    for (t, c), g in gen.groupby(["type", "ccf"]):
        rows.append({"event": t, "CCF": c, "genomes": len(g), "errors": int((g.status == "error").sum()),
                     "fit ok": fmt_rate(rate(g.fit_ok.sum(), len(g)), False),
                     "fit classes": ", ".join(f"{k} {v}" for k, v in g.fit_class.value_counts().items() if k),
                     "median fitted ploidy (true)": f"{g.ploidy_hat.median():.2f} ({g.true_ploidy.median():.2f})"})
    tabs["v3_fit_by_ccf"] = pd.DataFrame(rows)
    s_all, so_all = event_summary(ev), event_summary(ev, "or_")
    vals.update(n_events=len(ev), n_genomes=len(gen), errors=int((gen.status == "error").sum()),
                detected=s_all["detected"], detected_oracle=so_all["detected"],
                exact=s_all["exact"], exact_oracle=so_all["exact"], equivalent=s_all["equivalent"],
                coverage=s_all["coverage"], coverage_oracle=so_all["coverage"],
                fit_ok=rate(gen.fit_ok.sum(), len(gen)),
                fit_classes=gen.fit_class.value_counts().to_dict(),
                fp_mb=float(gen.mb_subclonal_fp.sum()), fp_mb_oracle=float(gen.or_mb_subclonal_fp.sum()),
                genome_mb=float(gen.genome_mb.sum()))
    # detection at the "easy" corner: >= 10 Mb and CCF >= 0.3
    easy = ev[(ev.length_mb >= 10) & (ev.ccf >= 0.3)]
    vals["easy"] = {t: rate(_bool(g.detected).sum(), len(g)) for t, g in easy.groupby("type")}
    vals["easy_oracle"] = {t: rate(_bool(g.or_detected).sum(), len(g)) for t, g in easy.groupby("type")}
    rs = gen.fit_flags.fillna("").astype(str).str.contains("purity_restart")
    vals["n_restarted"] = rate(int(rs.sum()), len(gen))
    vals["restarted_correct"] = rate(int((rs & gen.fit_ok).sum()), int(rs.sum()))
    perr = (gen.purity_hat - gen.true_purity).abs()
    vals["purity_err_gt05"] = rate(int((perr > 0.05).sum()), len(gen))
    vals["purity_err_median"] = float(perr.median())
    wrong = gen[~gen.fit_ok]
    vals["wrong_truth_rank"] = {("missing" if pd.isna(k) else str(int(k))): int(v)
                                for k, v in pd.to_numeric(wrong.truth_rank, errors="coerce").value_counts(dropna=False).sort_index().items()}
    vals["wrong_at_ccf05"] = rate(int((wrong.ccf == 0.5).sum()), len(wrong))
    vals["wrong_flags"] = {k: int(v) for k, v in wrong.fit_flags.fillna("(none)").astype(str).value_counts().items()}
    vals["fp_mb_fitted"] = round(float(gen.mb_subclonal_fp.sum()), 1)
    vals["fp_mb_oracle"] = round(float(gen.or_mb_subclonal_fp.sum()), 1)
    okids = set(gen.loc[gen.fit_ok, "task_id"])
    eo = ev[ev.task_id.isin(okids)]
    vals["detected_in_correct_fits"] = rate(_bool(eo.detected).sum(), len(eo))
    vals["detected_oracle_in_correct_fits"] = rate(_bool(eo.or_detected).sum(), len(eo))
    c05 = ev[ev.ccf == 0.5]
    vals["ccf05_fitted_by_type"] = {t: rate(_bool(g.detected).sum(), len(g)) for t, g in c05.groupby("type")}
    c01 = ev[ev.ccf == 0.1]
    vals["ccf01_all"] = rate(_bool(c01.detected).sum(), len(c01))
    vals["ccf01_all_oracle"] = rate(_bool(c01.or_detected).sum(), len(c01))
    hard = ev[(ev.ccf <= 0.1)]
    vals["ccf01"] = {t: rate(_bool(g.detected).sum(), len(g)) for t, g in hard.groupby("type")}
    vals["ccf01_oracle"] = {t: rate(_bool(g.or_detected).sum(), len(g)) for t, g in hard.groupby("type")}
    h40 = hard[hard.length_mb == 40]
    vals["ccf01_oracle_40mb"] = {t: rate(_bool(g.or_detected).sum(), len(g)) for t, g in h40.groupby("type")}
    # genomes whose fit failed
    bad = gen[~gen.fit_ok]
    vals["fit_failures"] = bad[["type", "ccf", "depth", "purity", "rep", "seed", "purity_hat", "ploidy_hat",
                                "true_ploidy", "fit_class", "fit_flags", "mb_subclonal_fp"]].to_dict("records")
    # fits counted ok whose calls are still poor (fp Mb > 10% of the clonal genome)
    poor = gen[gen.fit_ok & (gen.mb_subclonal_fp > 0.1 * gen.genome_mb)]
    vals["ok_fit_poor_calls"] = poor[["type", "ccf", "depth", "purity", "rep", "seed", "purity_hat", "psi_hat",
                                      "true_psi", "ploidy_hat", "true_ploidy", "mb_subclonal_fp",
                                      "or_mb_subclonal_fp"]].to_dict("records")
    vals["ok_fit_poor_calls_n"] = rate(len(poor), int(gen.fit_ok.sum()))
    return tabs, vals


def v4_tables(d):
    ev = d["v4_events"].copy()
    rows = []
    for (n50, t), g in ev.groupby(["n50", "type"]):
        for c, gc in g.groupby("ccf"):
            s, so = event_summary(gc), event_summary(gc, "or_")
            rows.append({"phaselet N50 (kb)": int(n50 / 1000), "event": t, "CCF": c,
                         "observed N50 (kb)": f"{gc.phaselet_n50_obs.median() / 1e3:.0f}",
                         "detected (fitted)": fmt_rate(s["detected"]),
                         "detected (true p/p)": fmt_rate(so["detected"]),
                         "pair exact (true p/p)": fmt_rate(so["exact"], False),
                         "median SE": "NA" if np.isnan(so["se_median"]) else f"{so['se_median']:.3f}",
                         "median 95% width": "NA" if np.isnan(so["width_median"]) else f"{so['width_median']:.3f}",
                         "median fraction error": "NA" if np.isnan(so["frac_err_median"]) else f"{so['frac_err_median']:+.3f}"})
    t = pd.DataFrame(rows)
    gen = d["v4_genomes"]
    gt = pd.DataFrame([{"phaselet N50 (kb)": int(n / 1000), "genomes": len(g),
                        "fit ok": fmt_rate(rate(_bool(g.fit_ok).sum(), len(g)), False),
                        "false subclonal Mb": f"{g.mb_subclonal_fp.sum():.1f}",
                        "errors": int((g.status == "error").sum())} for n, g in gen.groupby("n50")])
    gen["fit_ok"] = _bool(gen.fit_ok)
    cn = gen[gen.type == "cnloh"]
    vals0 = {"fit_ok": rate(gen.fit_ok.sum(), len(gen)),
             "n_restarted": rate(int(gen.fit_flags.fillna("").astype(str).str.contains("purity_restart").sum()), len(gen)),
             "fp_mb_fitted": round(float(gen.mb_subclonal_fp.sum()), 0),
             "detected_fitted": rate(_bool(ev.detected).sum(), len(ev)),
             "fit_ok_gain": rate(gen[gen.type == "gain"].fit_ok.sum(), int((gen.type == "gain").sum())),
             "fit_ok_cnloh": rate(cn.fit_ok.sum(), len(cn)),
             "cnloh_purity_hat_range": f"{cn.purity_hat.min():.2f}-{cn.purity_hat.max():.2f}",
             "cnloh_mostly_subclonal": rate(cn.fit_flags.str.contains("mostly_subclonal").sum(), len(cn))}
    vals = {"detected_by_n50": {str(int(n)): rate(_bool(g.detected).sum(), len(g)) for n, g in ev.groupby("n50")},
            "detected_oracle_by_n50": {str(int(n)): rate(_bool(g.or_detected).sum(), len(g)) for n, g in ev.groupby("n50")}}
    for typ in ("gain", "cnloh"):
        for c in sorted(ev.ccf.unique()):
            e2 = ev[(ev.type == typ) & (ev.ccf == c)]
            vals[f"oracle_{typ}_ccf{int(round(c * 100)):02d}_by_n50"] = {str(int(n)): rate(_bool(g.or_detected).sum(), len(g))
                                                 for n, g in e2.groupby("n50")}
    vals.update(vals0)
    return dict(v4_table=t, v4_genomes=gt), vals


def v5_tables(d):
    r = d["v5_regions"].copy()
    g = d["v5_genomes"].copy()
    rows = []
    for (p, m), gg in g.groupby(["purity", "mode"]):
        rr = r[(r.purity == p) & (r["mode"] == m)]
        L = rr.length_mb
        rows.append({"purity": p, "mode": m, "genomes": len(gg), "errors": int((gg.status == "error").sum()),
                     "fit ok": fmt_rate(rate(_bool(gg.fit_ok).sum(), len(gg)), False),
                     "median abs purity / ploidy error": f"{gg.d_purity.abs().median():.3f} / {gg.d_ploidy.abs().median():.3f}",
                     "LOH regions": len(rr),
                     "LOH Mb flagged het_desert": f"{(rr.f_het_desert * L).sum():.0f}/{L.sum():.0f}",
                     "LOH Mb total CN correct": f"{(rr.f_total_correct * L).sum():.0f}/{L.sum():.0f}",
                     "LOH Mb exact (n, 0)": f"{(rr.f_exact * L).sum():.0f}/{L.sum():.0f}",
                     "LOH Mb called subclonal": f"{(rr.f_subclonal * L).sum():.0f}/{L.sum():.0f}",
                     "non-LOH Mb flagged het_desert (of which n_min = 0)": f"{gg.mb_desert_flag_nonloh.sum():.1f} ({gg.get('mb_desert_minor0_nonloh', pd.Series(dtype=float)).sum():.1f}) / {gg.mb_nonloh.sum():.0f}",
                     "non-LOH Mb flagged roh": f"{gg.get('mb_roh_flag_nonloh', pd.Series(dtype=float)).sum():.1f}"})
    t = pd.DataFrame(rows)
    rows = []
    for (p, m, st), rr in r.groupby(["purity", "mode", "true_state"]):
        L = rr.length_mb
        rows.append({"purity": p, "mode": m, "true state": st, "regions": len(rr),
                     "Mb het_desert": f"{(rr.f_het_desert * L).sum():.0f}/{L.sum():.0f}",
                     "Mb roh (total only)": f"{(rr.get('f_roh', rr.f_het_desert * 0) * L).sum():.0f}/{L.sum():.0f}",
                     "Mb total correct": f"{(rr.f_total_correct * L).sum():.0f}/{L.sum():.0f}",
                     "Mb exact": f"{(rr.f_exact * L).sum():.0f}/{L.sum():.0f}"})
    t2 = pd.DataFrame(rows)
    vals = {}
    for (p, m), gg in g.groupby(["purity", "mode"]):
        rr = r[(r.purity == p) & (r["mode"] == m)]
        vals[f"{m}_{p}"] = dict(fit_ok=rate(_bool(gg.fit_ok).sum(), len(gg)),
                                desert_frac=float((rr.f_het_desert * rr.length_mb).sum() / max(rr.length_mb.sum(), 1e-9)),
                                total_frac=float((rr.f_total_correct * rr.length_mb).sum() / max(rr.length_mb.sum(), 1e-9)),
                                exact_frac=float((rr.f_exact * rr.length_mb).sum() / max(rr.length_mb.sum(), 1e-9)))
    for (p, m, st), rr in r.groupby(["purity", "mode", "true_state"]):
        L = rr.length_mb
        key = f"exact_mb_{m}_p{int(round(p * 100))}_s{st.replace('+', '_')}"
        vals[key] = f"{(rr.f_exact * L).sum():.0f}/{L.sum():.0f} Mb"
        vals[key.replace("exact_mb", "desert_mb")] = f"{(rr.f_het_desert * L).sum():.0f}/{L.sum():.0f} Mb"
    to = g[g["mode"] == "tumour_only"]
    if "mb_desert_minor0_nonloh" in to:
        vals["to_roh_minor0_mb_per_genome"] = float(to.mb_desert_minor0_nonloh.mean())
        vals["to_roh_flag_mb_per_genome"] = float(to.mb_desert_flag_nonloh.mean())
        vals["to_roh_minor0_mb_per_genome_by_purity"] = {str(k): float(x.mb_desert_minor0_nonloh.mean())
                                                          for k, x in to.groupby("purity")}
    return dict(v5_table=t, v5_by_state=t2), vals


def v6_tables(d):
    gen = d["v6_genomes"].copy()
    ev = d["v6_events"].copy()
    from .experiments import V6_CONDITIONS
    rows = []
    for cond in V6_CONDITIONS:
        gc = gen[(gen.condition == cond) & (gen.design == "clonal")]
        ge = gen[(gen.condition == cond) & (gen.design == "events")]
        e = ev[ev.condition == cond]
        s, so = event_summary(e), event_summary(e, "or_")
        rows.append({"condition": V6_CONDITIONS[cond][1],
                     "clonal genomes: any subclonal call": fmt_rate(rate((gc.n_subclonal > 0).sum(), len(gc)), False),
                     "subclonal segments (Mb)": f"{_k(gc.n_subclonal)} ({gc.mb_subclonal.sum():.1f})",
                     "false / called bp (+ desert edges)": f"{_k(gc.n_false_bp)}/{_k(gc.n_called_bp)} (+{_k(gc.get('n_desert_bp', pd.Series(dtype=float)))})",
                     "fit ok (all genomes)": fmt_rate(rate(_bool(pd.concat([gc.fit_ok, ge.fit_ok])).sum(), len(gc) + len(ge)), False),
                     "event genomes: false subclonal Mb": f"{ge.mb_subclonal_fp.sum():.1f}",
                     "events detected (fitted)": fmt_rate(s["detected"]),
                     "events detected (true p/p)": fmt_rate(so["detected"]),
                     "pair exact (true p/p)": fmt_rate(so["exact"], False),
                     "kappa / rho_bb (median)": f"{gen[gen.condition == cond].kappa.median():.2f} / {gen[gen.condition == cond].rho_bb.median():.4f}",
                     "errors": int((gen[gen.condition == cond].status == "error").sum())})
    t = pd.DataFrame(rows)
    vals = {c: dict(detected=event_summary(ev[ev.condition == c])["detected"],
                    detected_oracle=event_summary(ev[ev.condition == c], "or_")["detected"],
                    event_fp_mb=round(float(gen[(gen.condition == c) & (gen.design == "events")].mb_subclonal_fp.sum()), 1),
                    clonal_any_sub=rate((gen[(gen.condition == c) & (gen.design == "clonal")].n_subclonal > 0).sum(),
                                        len(gen[(gen.condition == c) & (gen.design == "clonal")])))
            for c in V6_CONDITIONS}
    gcl = gen[gen.design == "clonal"]
    vals["fit_ok_all"] = rate(_bool(gen.fit_ok).sum(), len(gen))
    vals["clonal_fp_segments"] = f"{_k(gcl.n_subclonal)} segments in {int((gcl.n_subclonal > 0).sum())}/{len(gcl)} clonal genomes"
    return dict(v6_table=t), vals


def v7_tables(d):
    gen = d["v7_genomes"].copy()
    ev = d["v7_events"].copy() if "v7_events" in d else pd.DataFrame()
    rows = []
    for pen, g in gen.groupby("seg_penalty"):
        gc = g[g.design == "clonal"]
        ge = g[g.design == "events"]
        r = {"seg_penalty": pen,
             "clonal genomes: false / called bp": f"{_k(gc.n_false_bp)}/{_k(gc.n_called_bp)}",
             "clonal genomes: desert edges without a true boundary": _k(gc.get("n_desert_bp", pd.Series(dtype=float))),
             "clonal genomes: subclonal segments (Mb)": f"{_k(gc.n_subclonal)} ({gc.mb_subclonal.sum():.1f})",
             "event genomes: false bp": f"{_k(ge.n_false_bp)}/{_k(ge.n_called_bp)}",
             "event genomes: false subclonal Mb": f"{ge.mb_subclonal_fp.sum():.1f}"}
        e = ev[ev.seg_penalty == pen]
        for (t, c), gg in e.groupby(["type", "ccf"]):
            r[f"{t} CCF {c:g}: detected (true p/p)"] = fmt_rate(rate(_bool(gg.or_detected).sum(), len(gg)), False)
            r[f"{t} CCF {c:g}: edges found"] = f"{_k(gg.n_edges_found)}/{2 * len(gg)}"
        rows.append(r)
    t = pd.DataFrame(rows).set_index("seg_penalty").T.reset_index().rename(columns={"index": "metric"})
    t.columns = [str(c) if c == "metric" else f"seg_penalty {c:g}" for c in t.columns]
    return dict(v7_table=t), {}


def v8_tables(d):
    h = d["v8_homdels"].copy()
    g = d["v8_genomes"].copy()
    sb = d["v8_subclonal"].copy() if "v8_subclonal" in d else pd.DataFrame()
    from .experiments import V8_VARIANTS
    tabs, vals = {}, {}
    sizes = sorted(h.size_kb.dropna().unique())

    def cell(x, pre=""):
        return fmt_rate(rate((x[pre + "outcome"] == "zero").sum(), len(x)), False)

    rows = []
    for var in V8_VARIANTS:
        for bg in ("1+1", "1+0"):
            hh = h[(h.variant == var) & (h.background == bg)]
            r = {"segmentation": var, "background": bg}
            for kb in sizes:
                r[f"{kb:g} kb"] = cell(hh[hh.size_kb == kb])
            rows.append(r)
    tabs["v8_zero_by_size"] = pd.DataFrame(rows)
    rows = []
    hd = h[h.variant == "default"]
    for (bg, p, m), x in hd.groupby(["background", "purity", "mode"]):
        r = {"background": bg, "purity": p, "mode": m}
        for kb in sizes:
            r[f"{kb:g} kb"] = cell(x[x.size_kb == kb])
        rows.append(r)
    tabs["v8_default_by_condition"] = pd.DataFrame(rows)
    rows = []
    for var in V8_VARIANTS:
        hh = h[h.variant == var]
        gg = g[g.variant == var]
        r = {"segmentation": V8_VARIANTS[var], "deletions": len(hh)}
        for lab, pre in (("fitted", ""), ("true p/p", "or_")):
            r[f"found as 0 copies ({lab})"] = fmt_rate(rate((hh[pre + "outcome"] == "zero").sum(), len(hh)))
        r["found as a loss, not 0"] = fmt_rate(rate((hh.outcome == "loss").sum(), len(hh)), False)
        r["missed"] = fmt_rate(rate((hh.outcome == "missed").sum(), len(hh)), False)
        z = pd.to_numeric(hh.loc[hh.outcome == "zero", "edge_err_kb"], errors="coerce")
        r["median (max) edge error, kb"] = f"{z.median():.0f} ({z.max():.0f})" if len(z) else "NA"
        r["fit ok"] = fmt_rate(rate(_bool(gg.fit_ok).sum(), len(gg)), False)
        r["0-copy Mb outside true deletions (genomes with any)"] = f"{gg.false_homdel_mb.sum():.2f} ({int((gg.false_homdel_mb > 0).sum())}/{len(gg)})"
        if "n_isolated_false_homdel" in gg:
            r["isolated false 0-copy calls (Mb)"] = f"{_k(gg.n_isolated_false_homdel)} ({gg.mb_isolated_false_homdel.sum():.2f})"
        r["false / called bp"] = f"{_k(gg.n_false_bp)}/{_k(gg.n_called_bp)}"
        r["errors"] = int((gg.status == "error").sum())
        rows.append(r)
    tabs["v8_variants"] = pd.DataFrame(rows)
    if len(sb):
        rows = []
        for (var, kb, c), x in sb.groupby(["variant", "size_kb", "ccf"]):
            r = {"segmentation": var, "size (Mb)": kb / 1000, "CCF": c}
            for lab, pre in (("fitted", ""), ("true p/p", "or_")):
                r[f"detected ({lab})"] = fmt_rate(rate(_bool(x[pre + "detected"]).sum(), len(x)), False)
            ex = x[(x["or_state_class"] == "exact") & _bool(x["or_detected"])]
            r["exact pair (true p/p)"] = f"{len(ex)}/{int(_bool(x['or_detected']).sum())}"
            fe = pd.to_numeric(ex.get("or_frac_err"), errors="coerce")
            r["median fraction error"] = f"{fe.median():+.3f}" if len(ex) else "NA"
            r["interval coverage"] = fmt_rate(rate(_bool(ex["or_covered"]).sum(), len(ex)), False)
            rows.append(r)
        tabs["v8_subclonal"] = pd.DataFrame(rows)
    for var in V8_VARIANTS:
        for bg in ("1+1", "1+0"):
            hh = h[(h.variant == var) & (h.background == bg)]
            vals[f"zero_{var}_{bg.replace('+', '_')}"] = rate((hh.outcome == "zero").sum(), len(hh))
        hh = h[h.variant == var]
        vals[f"zero_{var}"] = rate((hh.outcome == "zero").sum(), len(hh))
    vals["n_genomes"] = int(g[g.variant == "default"].shape[0])
    gd = g[g.variant == "default"]
    vals["false_homdel_mb_default"] = float(gd.false_homdel_mb.sum())
    if "n_isolated_false_homdel" in gd:
        vals["isolated_false_homdel_default"] = _k(gd.n_isolated_false_homdel)
    vals["fit_ok_default"] = rate(_bool(g[g.variant == "default"].fit_ok).sum(), int((g.variant == "default").sum()))
    vals["true_frac_homdel_max"] = float(g.true_frac_homdel.max()) if "true_frac_homdel" in g else np.nan
    return tabs, vals


TABLES = dict(v1=v1_tables, v2=v2_tables, v3=v3_tables, v4=v4_tables, v5=v5_tables, v6=v6_tables, v7=v7_tables, v8=v8_tables)
NEEDS = dict(v1=["v1"], v2=["v2"], v3=["v3_events", "v3_genomes"], v4=["v4_events", "v4_genomes"],
             v5=["v5_regions", "v5_genomes"], v6=["v6_genomes", "v6_events"], v7=["v7_genomes"],
             v8=["v8_homdels", "v8_genomes"])


def crash_summary(d) -> tuple[pd.DataFrame, dict]:
    """Simulated genomes whose chain raised an exception, per experiment (by task)."""
    rows, tot_k, tot_n = [], 0, 0
    msgs = {}
    for exp in ("v1", "v2", "v3", "v4", "v5", "v6", "v7", "v8"):
        tabs = [d[k] for k in d if k == exp or k.startswith(exp + "_")]
        if not tabs:
            continue
        allr = pd.concat([t[["task_id", "status", "error"]] for t in tabs])
        per = allr.groupby("task_id").status.agg(lambda s: (s == "error").any())
        k, n = int(per.sum()), len(per)
        tot_k, tot_n = tot_k + k, tot_n + n
        for m in allr.loc[allr.status == "error", "error"].unique():
            msgs[m] = msgs.get(m, 0)
        for m, g in allr[allr.status == "error"].groupby("error"):
            msgs[m] += g.task_id.nunique()
        rows.append({"experiment": exp, "simulated genomes (tasks)": n, "crashed": fmt_rate(rate(k, n))})
    return pd.DataFrame(rows), dict(crashed=rate(tot_k, tot_n), messages=msgs)


def run_table(results: Path) -> pd.DataFrame:
    import json
    p = Path(results) / "run_info.json"
    if not p.exists():
        return pd.DataFrame()
    info = json.loads(p.read_text())
    rows = [{"experiment": e, "finished": v["finished"], "simulated genomes": v["n_tasks"],
             "CPU seconds (sum over tasks)": v["cpu_seconds"], "workers": v["jobs"], "quick": v["quick"]}
            for e, v in sorted(info.get("by_experiment", {}).items())]
    return pd.DataFrame(rows)


def all_tables(results: Path) -> tuple[dict, dict]:
    d = load(results)
    tabs, vals = {}, {}
    tabs["run_info"] = run_table(results)
    try:
        t, v = crash_summary(d)
        tabs["crashes"] = t
        vals["all"] = v
    except Exception as ex:  # noqa: BLE001
        vals["all"] = {"summary_error": repr(ex)}
    for e, fn in TABLES.items():
        if all(k in d for k in NEEDS[e]):
            try:
                t, v = fn(d)
            except Exception as ex:  # noqa: BLE001 - a broken summary must not hide the others
                t, v = {}, {"summary_error": repr(ex)}
            tabs.update(t)
            vals[e] = v
    return tabs, vals


def summarise(results: Path) -> dict:
    tabs, vals = all_tables(results)
    info = Path(results) / "run_info.json"
    out = {"values": vals, "tables": {k: v.to_dict("records") for k, v in tabs.items()}}
    if info.exists():
        import json
        out["run_info"] = json.loads(info.read_text())
    return out
