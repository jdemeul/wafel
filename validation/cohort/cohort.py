#!/usr/bin/env python
"""Tools for running wafel on a patient cohort without sample-level data leaving the lab.

    cohort.py manifest  --samples samples.csv --out-manifest manifest.tsv --out-key key.tsv --seed N
    cohort.py collect   --manifest manifest.tsv --fits FITS --out-samples per_sample.tsv --out-pairs per_pair.tsv
    cohort.py aggregate --samples per_sample.tsv --pairs per_pair.tsv --outdir aggregate [--set main]
    cohort.py check     --aggregate aggregate --manifest manifest.tsv --key key.tsv

manifest, per_sample.tsv, per_pair.tsv and the key are sample-level and stay where the data
are. Only the folder written by `aggregate` may leave, after `check` has passed and a lab
member has read it. See docs/HANDOFF_COHORT.md.

Fits are expected as FITS/{run}/{variant}/{run}_{variant}.run.json (+ .segments.tsv), with
run the code that `manifest` assigns. Variants: default, v020, no_refit, no_allowance,
timing (optional), tumour_only (default settings on tumour-only counts).
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import re
import sys

import numpy as np
import pandas as pd

MIN_N = 5            # no cell describes fewer samples than this
N_QUARTILES = 10     # quartiles from this many samples
N_TAILS = 20         # 5th and 95th percentile from this many samples
VARIANTS = ["default", "v020", "no_refit", "no_allowance", "timing", "tumour_only"]
WARN_FLAGS = ["ambiguous", "mostly_subclonal", "alt_lower_ploidy_subclonal",
              "alt_lower_ploidy_subclonal_x3", "alt_higher_ploidy_explains_subclonal"]
OTHER_FLAGS = ["purity_restart", "preferred_over_x2", "preferred_over_x3", "relaxed_gof", "not_accepted"]
#: the "look again" limits of the first-look table (docs/HANDOFF_REAL_DATA.md, stage 0)
LIMITS = {"tagged_fraction": ("<", 0.8), "piece_n50": ("<", 150e3), "kappa": (">", 1.5),
          "phi_b": (">", 1.2), "sigma_wave": (">", 0.03)}
#: the two undiluted matched cell lines, wafel 0.3.0rc1 (docs/REAL_DATA_VALIDATION.md)
REFERENCE = {"tagged_fraction": (0.826, 0.871), "piece_n50": (600e3, 550e3), "kappa": (1.142, 1.145),
             "phi_b": (1.191, 1.0), "sigma_wave": (0.0193, 0.0245), "flip_frac_est": (0.0382, 0.0420),
             "gc_slope": (-0.303, 0.956), "gc_var": (0.065, 0.331)}
NOISE = ["mean_depth", "tagged_fraction", "piece_n50", "kappa", "phi_b", "sigma_wave", "flip_frac_est",
         "gc_slope", "gc_var"]
FLIP_ASSUMED = 0.06
TOL_PURITY, TOL_PLOIDY = 0.05, 0.2
SAMPLE_COLUMNS = ["sample", "patient", "group", "tumour_bam", "normal_bam", "phased_vcf", "breakpoints", "sex",
                  "to_bam", "to_vcf", "ortho_caller", "ortho_format", "ortho_purity", "ortho_ploidy",
                  "ortho_segments", "path_purity"]
EXPECTED_FILES = ["REPORT.md"] + [f"T{i}_{n}.tsv" for i, n in enumerate(
    ["cohort", "noise", "limits", "flags", "variants", "subclonal", "orthogonal", "tumour_only", "repeats",
     "cost", "signals"])]


# ---------------------------------------------------------------------------- manifest
def cmd_manifest(a):
    s = pd.read_csv(a.samples, dtype=str, keep_default_na=False)
    missing = [c for c in ("sample", "tumour_bam", "phased_vcf") if c not in s.columns]
    if missing:
        sys.exit(f"samples file lacks the columns {missing}")
    for c in SAMPLE_COLUMNS:
        if c not in s.columns:
            s[c] = ""
    if s["sample"].duplicated().any() or (s["sample"] == "").any():
        sys.exit("sample ids must be unique and not empty")
    s.loc[s.patient == "", "patient"] = s.loc[s.patient == "", "sample"]
    rng = np.random.default_rng(a.seed)
    s = s.iloc[rng.permutation(len(s))].reset_index(drop=True)
    s["run"] = [f"S{i + 1:03d}" for i in range(len(s))]
    patients = list(dict.fromkeys(s.patient))
    code = {p: f"P{i + 1:03d}" for i, p in enumerate(rng.permutation(patients))}
    held = set(rng.permutation(patients)[:int(round(a.holdback * len(patients)))])
    s["patient_code"] = s.patient.map(code)
    s["set"] = np.where(s.patient.isin(held), "holdback", "main")
    s[["run", "sample", "patient", "patient_code"]].to_csv(a.out_key, sep="\t", index=False)
    s.drop(columns=["sample", "patient"])[["run", "patient_code", "set"] + SAMPLE_COLUMNS[2:]] \
        .to_csv(a.out_manifest, sep="\t", index=False)
    print(f"{len(s)} runs, {len(patients)} patients, {int((s.set == 'holdback').sum())} runs held back")


# ---------------------------------------------------------------------------- profiles
def wafel_profile(seg: pd.DataFrame) -> pd.DataFrame:
    """Main state per segment: the state of the larger fraction where the call is subclonal."""
    seg = seg[seg["n_tot1"].notna()].copy()
    sub = (seg["call"] == "subclonal").to_numpy()
    second = sub & (seg["frac2"].fillna(0).to_numpy() > seg["frac1"].fillna(1).to_numpy())
    out = pd.DataFrame({"chrom": seg["chrom"].astype(str).to_numpy(), "start": seg["start"].to_numpy(),
                        "end": seg["end"].to_numpy(), "sub": sub})
    for col, c1, c2 in (("tot", "n_tot1", "n_tot2"), ("maj", "n_maj1", "n_maj2"), ("min", "n_min1", "n_min2")):
        out[col] = np.where(second, seg[c2].to_numpy(float), seg[c1].to_numpy(float))
    return out


def ortho_profile(path: str, fmt: str) -> pd.DataFrame:
    """Profile of another caller as chrom, start, end, tot, maj, min, sub.

    tsv: columns chrom start end total [major minor subclonal]; battenberg: *_subclones.txt;
    ascat: *.segments.txt (nMajor, nMinor)."""
    t = pd.read_csv(path, sep=None, engine="python")
    fmt = (fmt or "tsv").lower()
    if fmt == "battenberg":
        f1 = t["frac1_A"].to_numpy(float)
        second = (f1 < 0.5) & t["nMaj2_A"].notna().to_numpy()
        maj = np.where(second, t["nMaj2_A"], t["nMaj1_A"]).astype(float)
        mnr = np.where(second, t["nMin2_A"], t["nMin1_A"]).astype(float)
        out = pd.DataFrame({"chrom": t["chr"], "start": t["startpos"], "end": t["endpos"], "tot": maj + mnr,
                            "maj": maj, "min": mnr, "sub": f1 < 1})
    elif fmt == "ascat":
        out = pd.DataFrame({"chrom": t["chr"], "start": t["startpos"], "end": t["endpos"],
                            "tot": t["nMajor"] + t["nMinor"], "maj": t["nMajor"], "min": t["nMinor"], "sub": False})
    else:
        out = pd.DataFrame({"chrom": t["chrom"], "start": t["start"], "end": t["end"], "tot": t["total"],
                            "maj": t["major"] if "major" in t else np.nan, "min": t["minor"] if "minor" in t else np.nan,
                            "sub": t["subclonal"].astype(bool) if "subclonal" in t else False})
    out["chrom"] = out["chrom"].astype(str).map(lambda c: c if c.startswith("chr") else "chr" + c)
    return out.astype({"tot": float, "maj": float, "min": float, "sub": bool})


def compare_profiles(a: pd.DataFrame, b: pd.DataFrame) -> dict:
    """Shares of the genome that both profiles cover, weighted by length."""
    tot = dict.fromkeys(("bp", "same_total", "bp_alleles", "same_alleles", "sub_a", "sub_b", "sub_both"), 0.0)
    for chrom, x in a.groupby("chrom"):
        y = b[b.chrom == chrom]
        if y.empty:
            continue
        cuts = np.unique(np.concatenate([x.start, x.end, y.start, y.end]))
        mid = (cuts[:-1] + cuts[1:]) / 2
        length = np.diff(cuts).astype(float)

        def at(p):
            p = p.sort_values("start")
            i = np.searchsorted(p.start.to_numpy(), mid, side="right") - 1
            ok = (i >= 0) & (mid < p.end.to_numpy()[np.clip(i, 0, None)])
            return p.iloc[np.clip(i, 0, None)].reset_index(drop=True), ok
        pa, oka = at(x)
        pb, okb = at(y)
        ok = oka & okb & pa.tot.notna().to_numpy() & pb.tot.notna().to_numpy()
        al = ok & pa.maj.notna().to_numpy() & pb.maj.notna().to_numpy() & pa["min"].notna().to_numpy() \
            & pb["min"].notna().to_numpy()
        tot["bp"] += length[ok].sum()
        tot["same_total"] += length[ok & (np.round(pa.tot) == np.round(pb.tot)).to_numpy()].sum()
        tot["bp_alleles"] += length[al].sum()
        tot["same_alleles"] += length[al & (np.round(pa.maj) == np.round(pb.maj)).to_numpy()
                                      & (np.round(pa["min"]) == np.round(pb["min"])).to_numpy()].sum()
        sa, sb = pa["sub"].to_numpy(bool), pb["sub"].to_numpy(bool)
        tot["sub_a"] += length[ok & sa].sum()
        tot["sub_b"] += length[ok & sb].sum()
        tot["sub_both"] += length[ok & sa & sb].sum()
    return {"mb": tot["bp"] / 1e6,
            "same_total": tot["same_total"] / tot["bp"] if tot["bp"] else np.nan,
            "same_alleles": tot["same_alleles"] / tot["bp_alleles"] if tot["bp_alleles"] else np.nan,
            "sub_a_mb": tot["sub_a"] / 1e6, "sub_b_mb": tot["sub_b"] / 1e6, "sub_both_mb": tot["sub_both"] / 1e6}


def ploidy_class(pa: float, pb: float) -> str:
    if not (np.isfinite(pa) and np.isfinite(pb)) or pa <= 0 or pb <= 0:
        return "missing"
    if abs(pa - pb) <= TOL_PLOIDY:
        return "same"
    r = np.log2(pa / pb)
    return "a_double" if abs(r - 1) <= 0.15 else "a_half" if abs(r + 1) <= 0.15 else "other"


# ---------------------------------------------------------------------------- collect
def _get(d, *keys):
    for k in keys:
        d = d.get(k) if isinstance(d, dict) else None
    return np.nan if d is None else d


def read_fit(fits: str, run: str, variant: str):
    stem = os.path.join(fits, run, variant, f"{run}_{variant}")
    if not os.path.exists(stem + ".run.json"):
        return None, None
    r = json.load(open(stem + ".run.json"))
    seg = pd.read_csv(stem + ".segments.tsv", sep="\t")
    fl = seg["flags"].fillna("").astype(str)
    mb = (seg["end"] - seg["start"]) / 1e6
    cov = _get(r, "normalisation", "covariates")
    row = {"run": run, "variant": variant, "version": r.get("wafel_version"), "mode": r.get("mode"),
           "mean_depth": _get(r, "qc", "tumour", "mean_depth"), "tag_mode": _get(r, "qc", "tumour", "tag_mode"),
           "tagged_fraction": _get(r, "qc", "tumour", "tagged_fraction"), "piece_n50": _get(r, "phasing", "piece_n50"),
           "kappa": _get(r, "noise", "kappa"), "phi_b": _get(r, "noise", "phi_b"),
           "sigma_wave": _get(r, "noise", "sigma_wave"), "flip_frac_est": _get(r, "noise", "flip_frac_est"),
           "gc_slope": _get(cov, "slopes", "gc_1mb") if isinstance(cov, dict) else np.nan,
           "gc_var": _get(cov, "variance_explained") if isinstance(cov, dict) else np.nan,
           "purity": r.get("purity"), "ploidy": r.get("ploidy"), "flags": ";".join(r.get("fit_flags") or []),
           "n_warnings": len(r.get("warnings") or []), "frac_subclonal": r.get("frac_subclonal"),
           "frac_loh": _get(r, "solution", "frac_loh"), "n_segments": len(seg),
           "n_subclonal": int((seg["call"] == "subclonal").sum()),
           "subclonal_mb": float(mb[seg["call"] == "subclonal"].sum()),
           "fit_s": _get(r, "timings", "total")}
    for f in ("one_phase_set", "complex", "het_desert"):
        row[f"seg_{f}"] = int(fl.str.contains(rf"(?:^|;){f}(?:;|$)").sum())
    return row, wafel_profile(seg)


def pair_row(run, kind, a, b, ra, rb, pa, pb, **extra):
    row = {"run": run, "kind": kind, "a": a, "b": b, "purity_a": ra["purity"], "purity_b": rb["purity"],
           "ploidy_a": ra["ploidy"], "ploidy_b": rb["ploidy"]}
    row["d_purity"] = row["purity_a"] - row["purity_b"]
    row["ploidy_class"] = ploidy_class(row["ploidy_a"], row["ploidy_b"])
    row["agree"] = bool(abs(row["d_purity"]) <= TOL_PURITY and row["ploidy_class"] == "same")
    row.update(compare_profiles(pa, pb) if pa is not None and pb is not None else {})
    row.update(extra)
    return row


def cmd_collect(a):
    man = pd.read_csv(a.manifest, sep="\t", dtype=str, keep_default_na=False)
    costs = pd.read_csv(a.costs, sep="\t") if a.costs else None
    rows, pairs, prof = [], [], {}
    for m in man.itertuples():
        fit = {}
        for v in VARIANTS:
            row, p = read_fit(a.fits, m.run, v)
            if row is None:
                continue
            row.update(set=m.set, patient_code=m.patient_code, group=m.group, has_normal=bool(m.normal_bam))
            rows.append(row)
            fit[v] = (row, p)
        if "default" not in fit:
            rows.append({"run": m.run, "variant": "default", "set": m.set, "patient_code": m.patient_code,
                         "group": m.group, "has_normal": bool(m.normal_bam), "version": "", "failed": True})
            continue
        prof[m.run] = fit["default"]
        d_row, d_prof = fit["default"]
        for v in ("v020", "no_refit", "no_allowance", "timing"):
            if v in fit:
                pairs.append(pair_row(m.run, "variant", "default", v, d_row, fit[v][0], d_prof, fit[v][1], set=m.set))
        if "tumour_only" in fit and m.normal_bam:
            t_row, t_prof = fit["tumour_only"]
            pairs.append(pair_row(m.run, "tumour_only", "tumour_only", "default", t_row, d_row, t_prof, d_prof,
                                  set=m.set, phi_b_a=t_row["phi_b"]))
        if m.ortho_caller:
            o_row = {"purity": float(m.ortho_purity) if m.ortho_purity else np.nan,
                     "ploidy": float(m.ortho_ploidy) if m.ortho_ploidy else np.nan}
            o_prof = ortho_profile(m.ortho_segments, m.ortho_format) if m.ortho_segments else None
            for v in ("default", "v020"):
                if v in fit:
                    pairs.append(pair_row(m.run, "orthogonal", v, m.ortho_caller, fit[v][0], o_row, fit[v][1], o_prof,
                                          set=m.set))
        if m.path_purity:
            pairs.append({"run": m.run, "kind": "pathology", "a": "default", "b": "pathology", "set": m.set,
                          "purity_a": d_row["purity"], "purity_b": float(m.path_purity),
                          "d_purity": d_row["purity"] - float(m.path_purity)})
    for _, g in man[man.run.isin(prof)].groupby(["patient_code", "set"]):
        for r1, r2 in itertools.combinations(g.run, 2):
            pairs.append(pair_row(f"{r1}+{r2}", "repeat", "default", "default", prof[r1][0], prof[r2][0],
                                  prof[r1][1], prof[r2][1], set=g["set"].iloc[0], patient_code=g.patient_code.iloc[0]))
    samples = pd.DataFrame(rows)
    samples["failed"] = samples["failed"].eq(True) if "failed" in samples else False
    if costs is not None:
        samples = samples.merge(costs.pivot_table(index="run", columns="step", values=["wall_s", "peak_gb"])
                                .pipe(lambda c: c.set_axis([f"{s}_{v}" for v, s in c.columns], axis=1)).reset_index(),
                                on="run", how="left")
    samples.to_csv(a.out_samples, sep="\t", index=False)
    pd.DataFrame(pairs).to_csv(a.out_pairs, sep="\t", index=False)
    print(f"{samples.run.nunique()} runs, {len(samples)} fits, {len(pairs)} comparisons; "
          f"{int(samples.failed.sum())} without a default fit")


# ---------------------------------------------------------------------------- aggregate
def count(k: int, n: int | None = None) -> str:
    """A count that does not single out fewer than MIN_N samples, on either side."""
    k = int(k)
    if 0 < k < MIN_N:
        s = f"<{MIN_N}"
    elif n is not None and 0 < n - k < MIN_N:
        s = f">{n - MIN_N}"
    else:
        s = str(k)
    return s if n is None else f"{s} of {n}"


def sig(x: float) -> str:
    """Three significant digits, without an exponent for large values."""
    if not np.isfinite(x):
        return ""
    return str(round(float(f"{x:.3g}"))) if abs(x) >= 1e4 else f"{x:.3g}"


def quantiles(x) -> dict:
    x = pd.to_numeric(pd.Series(x), errors="coerce").dropna().to_numpy(float)
    out = {"n": count(len(x)), "q05": "", "q25": "", "median": "", "q75": "", "q95": ""}
    if len(x) >= MIN_N:
        out["median"] = sig(np.median(x))
    if len(x) >= N_QUARTILES:
        out["q25"], out["q75"] = sig(np.quantile(x, 0.25)), sig(np.quantile(x, 0.75))
    if len(x) >= N_TAILS:
        out["q05"], out["q95"] = sig(np.quantile(x, 0.05)), sig(np.quantile(x, 0.95))
    return out


def depth_band(d):
    return pd.cut(pd.to_numeric(d, errors="coerce"), [-np.inf, 20, 30, np.inf], right=False,
                  labels=["under 20x", "20x to 30x", "30x or more"]).astype(object).fillna("unknown")


def has_flag(flags: pd.Series, f: str) -> pd.Series:
    return flags.fillna("").astype(str).str.split(";").map(lambda x: f in x)


def classes(p: pd.DataFrame) -> dict:
    n = len(p)
    out = {"n": count(n), "agree": count(p.agree.eq(True).sum(), n) if n >= MIN_N else ""}
    for c in ("same", "a_double", "a_half", "other"):
        out[f"ploidy_{c}"] = count((p.ploidy_class == c).sum(), n) if n >= MIN_N else ""
    return out


def cmd_aggregate(a):
    S = pd.read_csv(a.samples, sep="\t")
    P = pd.read_csv(a.pairs, sep="\t") if os.path.getsize(a.pairs) > 1 else pd.DataFrame(columns=["kind", "set"])
    S, P = S[S["set"] == a.set].copy(), P[P["set"] == a.set].copy()
    S["failed"] = S["failed"].eq(True)
    S["has_normal"] = S["has_normal"].eq(True)
    if "agree" in P:
        P["agree"] = P["agree"].eq(True)
    ok = S[~S.failed]
    D = ok[ok.variant == "default"]
    n = len(D)
    os.makedirs(a.outdir, exist_ok=True)
    T = {}

    # T0 cohort
    rows = [("runs in this set", count(S.run.nunique())), ("patients", count(S.patient_code.nunique())),
            ("default fit present", count(n)), ("no default fit", count(S[S.variant == "default"].failed.sum())),
            ("with a normal", count(D.has_normal.sum(), n)), ("without a normal", count((~D.has_normal).sum(), n))]
    rows += [(f"depth {b}", count(k)) for b, k in depth_band(D.mean_depth).value_counts().sort_index().items()]
    g = D.group.fillna("").replace("", "not given").value_counts()
    small = g[g < MIN_N]
    rows += [(f"group {k}", count(v)) for k, v in g[g >= MIN_N].items()]
    if len(small):
        rows.append(("group other (groups under 5 merged)", count(small.sum())))
    rows += [(f"fits of variant {v}", count((ok.variant == v).sum())) for v in VARIANTS]
    for kind in ("orthogonal", "pathology", "tumour_only", "repeat"):
        rows.append((f"comparisons of kind {kind}", count(P[(P.kind == kind) & (P.a.isin(["default", "tumour_only"]))]
                                                          .shape[0] if len(P) else 0)))
    rows.append(("wafel versions", ", ".join(sorted(set(ok.version.dropna().astype(str))))))
    T["T0_cohort"] = pd.DataFrame(rows, columns=["item", "n"])

    # T1 noise, T2 limits
    M = D[D.has_normal]
    T["T1_noise"] = pd.DataFrame([{"quantity": q, "samples": label, **quantiles(x[q]),
                                   "COLO829": sig(REFERENCE[q][0]) if q in REFERENCE and label == "with a normal" else "",
                                   "HG008": sig(REFERENCE[q][1]) if q in REFERENCE and label == "with a normal" else ""}
                                  for label, x in (("with a normal", M), ("without a normal", D[~D.has_normal]))
                                  if len(x) >= MIN_N for q in NOISE])
    lim, beyond = [], pd.Series(False, index=M.index)
    for q, (op, v) in LIMITS.items():
        x = pd.to_numeric(M[q], errors="coerce")
        b = (x < v) if op == "<" else (x > v)
        beyond |= b.fillna(False)
        lim.append({"limit": f"{q} {op} {v:g}", "samples": count(b.sum(), int(x.notna().sum()))})
    lim.append({"limit": "any of the above", "samples": count(beyond.sum(), len(M))})
    ff = pd.to_numeric(M.flip_frac_est, errors="coerce")
    lim.append({"limit": f"flip_frac_est > {FLIP_ASSUMED:g} (assumed value)", "samples": count((ff > FLIP_ASSUMED).sum(), int(ff.notna().sum()))})
    lim.append({"limit": f"flip_frac_est < {FLIP_ASSUMED / 2:g}", "samples": count((ff < FLIP_ASSUMED / 2).sum(), int(ff.notna().sum()))})
    T["T2_limits"] = pd.DataFrame(lim)

    # T3 flags
    fl = []
    for v in VARIANTS:
        x = ok[ok.variant == v]
        if len(x) < MIN_N:
            continue
        row = {"variant": v, "fits": count(len(x)),
               "any ambiguity flag": count(sum(has_flag(x["flags"], f) for f in WARN_FLAGS).astype(bool).sum(), len(x))}
        row.update({f: count(has_flag(x["flags"], f).sum(), len(x)) for f in WARN_FLAGS + OTHER_FLAGS})
        row.update({f"segments {f} in sample": count((x[f"seg_{f}"] > 0).sum(), len(x))
                    for f in ("one_phase_set", "complex", "het_desert")})
        fl.append(row)
    T["T3_flags"] = pd.DataFrame(fl)

    # T4 variants against default
    va = []
    for v in ("v020", "no_refit", "no_allowance", "timing"):
        p = P[(P.kind == "variant") & (P.b == v)] if len(P) else P
        if len(p) < MIN_N:
            continue
        va.append({"default against": v, **classes(p),
                   "same total copy number, median share": quantiles(p.same_total)["median"],
                   "subclonal Mb with default, median": quantiles(p.sub_a_mb)["median"],
                   "subclonal Mb with the variant, median": quantiles(p.sub_b_mb)["median"]})
    T["T4_variants"] = pd.DataFrame(va)

    # T5 subclonal share
    T["T5_subclonal"] = pd.DataFrame([{"variant": v, **quantiles(x.frac_subclonal),
                                       "over 20% of the genome": count((x.frac_subclonal > 0.2).sum(), len(x)),
                                       "subclonal segments, median": quantiles(x.n_subclonal)["median"]}
                                      for v in VARIANTS for x in [ok[ok.variant == v]] if len(x) >= MIN_N])

    # T6 orthogonal callers and pathology
    og = []
    if len(P):
        for (caller, v), p in P[P.kind == "orthogonal"].groupby(["b", "a"]):
            if len(p) < MIN_N:
                continue
            dp = p.d_purity.abs()
            sb = p.sub_b_mb.sum() if "sub_b_mb" in p else 0
            og.append({"other caller": caller, "wafel": v, **classes(p),
                       "purity within 0.05": count((dp <= 0.05).sum(), int(dp.notna().sum())),
                       "purity within 0.10": count((dp <= 0.10).sum(), int(dp.notna().sum())),
                       "same total copy number": quantiles(p.same_total)["median"],
                       "same major and minor": quantiles(p.same_alleles)["median"],
                       "share of the other caller's subclonal Mb that wafel also calls": sig(p.sub_both_mb.sum() / sb) if sb else "",
                       "share of wafel's subclonal Mb that the other caller also calls":
                           sig(p.sub_both_mb.sum() / p.sub_a_mb.sum()) if p.sub_a_mb.sum() else ""})
        pp = P[P.kind == "pathology"]
        if len(pp) >= MIN_N:
            og.append({"other caller": "pathology estimate", "wafel": "default", "n": count(len(pp)),
                       "purity within 0.10": count((pp.d_purity.abs() <= 0.10).sum(), len(pp)),
                       "purity within 0.05": count((pp.d_purity.abs() <= 0.05).sum(), len(pp))})
    T["T6_orthogonal"] = pd.DataFrame(og)

    # T7 tumour-only against matched
    to = []
    p = P[P.kind == "tumour_only"] if len(P) else P
    if len(p):
        p = p.assign(band=pd.cut(p.purity_b, [-np.inf, 0.4, 0.7, np.inf], right=False,
                                 labels=["matched purity under 0.4", "0.4 to 0.7", "0.7 or more"]).astype(object))
        for band, x in [("all", p)] + [(b, x) for b, x in p.groupby("band")]:
            if len(x) >= MIN_N:
                to.append({"samples": band, **classes(x), "same total copy number, median": quantiles(x.same_total)["median"],
                           "phi_b tumour-only, median": quantiles(x.phi_b_a)["median"]})
    T["T7_tumour_only"] = pd.DataFrame(to)

    # T8 repeats, T9 cost
    p = P[P.kind == "repeat"] if len(P) else P
    T["T8_repeats"] = pd.DataFrame([{"pairs of samples from one patient": count(len(p)), **{k: v for k, v in classes(p).items() if k != "n"},
                                     "same total copy number, median": quantiles(p.same_total)["median"]}]) if len(p) >= MIN_N else pd.DataFrame()
    co = []
    for band, x in D.assign(band=depth_band(D.mean_depth)).groupby("band"):
        if len(x) < MIN_N:
            continue
        row = {"depth": band, "n": count(len(x)), "fit seconds, median": quantiles(x.fit_s)["median"]}
        row.update({c.replace("_", " ") + ", median": quantiles(x[c])["median"] for c in x.columns
                    if c.endswith(("_wall_s", "_peak_gb"))})
        co.append(row)
    T["T9_cost"] = pd.DataFrame(co)

    # T10 signals: reasons to look and ask, not pass marks
    def share(k, m):
        """(share, n, text); the text hides a count under MIN_N on either side, as the tables do."""
        k, m = int(k), int(m)
        if m < N_QUARTILES:
            return np.nan, m, ""
        text = (f"<{100 * MIN_N / m:.0f}%" if 0 < k < MIN_N else f">{100 * (m - MIN_N) / m:.0f}%" if 0 < m - k < MIN_N
                else f"{100 * k / m:.0f}%")
        return k / m, m, text

    def signal(name, value_n, raised_if, text):
        v, m, shown = value_n
        return {"signal": name, "value": shown, "n": count(m),
                "raised": "too few samples" if not np.isfinite(v) else "yes" if raised_if(v) else "no", "meaning": text}
    v020 = P[(P.kind == "variant") & (P.b == "v020")] if len(P) else P
    hi = P[(P.kind == "tumour_only") & (P.purity_b >= 0.7)] if len(P) else P
    od = P[(P.kind == "orthogonal") & (P.a == "default")] if len(P) else P
    ov = P[(P.kind == "orthogonal") & (P.a == "v020")] if len(P) else P
    both = sorted(set(od.run) & set(ov.run)) if len(P) else []
    gap = (np.nan, len(both), "")
    if len(both) >= N_QUARTILES:      # a difference of two shares, shown to the nearest 5 points
        g = od[od.run.isin(both)].agree.mean() - ov[ov.run.isin(both)].agree.mean()
        gap = (g, len(both), f"{5 * round(20 * g):+d} points")
    T["T10_signals"] = pd.DataFrame([
        signal("S1", share(beyond.sum(), len(M)), lambda v: v > 0.25, "matched samples beyond a first-look limit; over 25%: the two cell lines were not typical"),
        signal("S2a", share((ff > FLIP_ASSUMED).sum(), int(ff.notna().sum())), lambda v: v > 0.25, "label errors above the assumed 6%; over 25%: the allowance is too small for typical tumours"),
        signal("S2b", share((ff < FLIP_ASSUMED / 2).sum(), int(ff.notna().sum())), lambda v: v > 0.25, "label errors under half the assumed value; over 25%: the allowance is too generous, fractions run high"),
        signal("S3", share((~v020.agree).sum() if len(v020) else 0, len(v020)), lambda v: v > 0.10, "default and 0.2.0 settings disagree on purity or ploidy; over 10%: look at which"),
        signal("S4", share(hi.agree.sum() if len(hi) else 0, len(hi)), lambda v: v < 0.80, "tumour-only agrees with matched at matched purity of 0.7 or more; under 80%: tumour-only is not usable even at high purity"),
        signal("S5", gap, lambda v: v < -0.10, "agreement with the other caller, default minus 0.2.0 settings; under -10 points: the changes of 0.3.0 harm"),
    ])

    names = dict(zip([f.split(".")[0] for f in EXPECTED_FILES[1:]], EXPECTED_FILES[1:]))
    titles = {"T0_cohort": "The cohort", "T1_noise": "Noise record, default settings",
              "T2_limits": "Samples beyond a first-look limit (with a normal)", "T3_flags": "Flags",
              "T4_variants": "Default against the named variants, same sample",
              "T5_subclonal": "Share of the genome called subclonal", "T6_orthogonal": "Against other callers and pathology",
              "T7_tumour_only": "Tumour-only against matched, same sample (a = tumour-only)",
              "T8_repeats": "Samples of one patient against each other", "T9_cost": "Cost",
              "T10_signals": "Signals: reasons to look and ask, not pass marks"}
    md = [f"# wafel on a cohort: aggregate report ({a.set} set)", "",
          f"Made by `validation/cohort/cohort.py aggregate`. No cell describes fewer than {MIN_N} samples; "
          f"a count under {MIN_N} is given as `<{MIN_N}`, and one within {MIN_N} of its total as `>`. Where parts add "
          f"up to a total that is shown, a hidden count can be worked out; no result is given for such a part. Quartiles need {N_QUARTILES} samples, the 5th and 95th "
          f"percentile {N_TAILS}. A fit agrees with another when purity is within {TOL_PURITY} and ploidy within "
          f"{TOL_PLOIDY}; `a_double` and `a_half` mean that the first of the two has twice or half the ploidy.", ""]
    for key, file in names.items():
        t = T.get(key, pd.DataFrame())
        t.to_csv(os.path.join(a.outdir, file), sep="\t", index=False)
        md += [f"## {titles[key]}", ""]
        if t.empty:
            md += [f"Not shown: fewer than {MIN_N} samples, or not run.", ""]
            continue
        t = t.fillna("").astype(str)
        md += ["| " + " | ".join(t.columns) + " |", "|" + " --- |" * len(t.columns)]
        md += ["| " + " | ".join(r) + " |" for r in t.to_numpy()] + [""]
    open(os.path.join(a.outdir, "REPORT.md"), "w").write("\n".join(md))
    print(f"wrote {len(names) + 1} files to {a.outdir}; run `cohort.py check` before anything leaves")


# ---------------------------------------------------------------------------- check
def cmd_check(a):
    key = pd.read_csv(a.key, sep="\t", dtype=str, keep_default_na=False)
    man = pd.read_csv(a.manifest, sep="\t", dtype=str, keep_default_na=False)
    secret = {s for s in set(key["sample"]) | set(key["patient"]) if len(s) >= 3}
    for c in ("tumour_bam", "normal_bam", "phased_vcf", "breakpoints", "to_bam", "to_vcf", "ortho_segments"):
        secret |= {p for p in man[c] if p}
    patterns = {"a run or patient code": re.compile(r"\b[SP]\d{3}\b"),
                "a path": re.compile(r"(?<![\w.])/[\w.-]+/[\w.-]+"),
                "a genomic position": re.compile(r"\bchr[0-9XYM]{1,2}\b|\b\d{1,2}:\d{4,}")}
    problems = []
    for f in sorted(os.listdir(a.aggregate)):
        if f not in EXPECTED_FILES:
            problems.append((f, "a file that the template does not have"))
            continue
        text = open(os.path.join(a.aggregate, f), errors="replace").read()
        if any(s in text for s in secret):
            problems.append((f, "a sample id, patient id or path of the manifest"))
        problems += [(f, what) for what, rx in patterns.items() if rx.search(text)]
    for f, what in problems:      # the offending string itself is not printed
        print(f"FAIL {f}: holds {what}")
    if problems:
        sys.exit(1)
    print(f"check passed: {len(os.listdir(a.aggregate))} files, none holds an id, a code, a path or a position. "
          "A lab member reads the folder before it leaves.")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("manifest")
    p.add_argument("--samples", required=True)
    p.add_argument("--out-manifest", required=True)
    p.add_argument("--out-key", required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--holdback", type=float, default=1 / 3, help="share of patients held back (default a third)")
    p = sub.add_parser("collect")
    p.add_argument("--manifest", required=True)
    p.add_argument("--fits", required=True)
    p.add_argument("--out-samples", required=True)
    p.add_argument("--out-pairs", required=True)
    p.add_argument("--costs", help="optional TSV: run, step, wall_s, peak_gb")
    p = sub.add_parser("aggregate")
    p.add_argument("--samples", required=True)
    p.add_argument("--pairs", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--set", default="main", choices=["main", "holdback"])
    p = sub.add_parser("check")
    p.add_argument("--aggregate", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--key", required=True)
    a = ap.parse_args(argv)
    {"manifest": cmd_manifest, "collect": cmd_collect, "aggregate": cmd_aggregate, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
