#!/usr/bin/env python
"""readings.py R COUNTS_DIR WINDOWS.tsv   readings beside the gates: callable share of the E4 windows, G8 on them, G5 on the
same events, f = 0.1 by state, verdicts of the hard mixtures by variant. COUNTS_DIR holds {line}_N.bins.tsv.gz (fixed normals)."""
import sys

import pandas as pd

pd.set_option("display.width", 230)
R, C, WIN = sys.argv[1:]
KEY = ["line", "purity_true", "depth", "f", "set"]
rd = lambda e, t: pd.read_csv(f"{R}/{e}/{t}.tsv", sep="\t")  # noqa: E731
n_of = lambda x: f"{int(x.sum())} of {len(x)}"  # noqa: E731
w = pd.read_csv(WIN, sep="\t")
share = []
for line, d in w.groupby("line", sort=False):
    b = pd.read_csv(f"{C}/{line}_N.bins.tsv.gz", sep="\t")
    ok = (b.n_valid >= 9000) & (b.n_reads > 0) & (b.n_lowmapq <= .25 * (b.n_reads + b.n_lowmapq))
    for x in d.itertuples():
        i = (b.chrom == x.chrom) & (b.start >= x.start) & (b.start < x.end)
        share.append(ok[i].mean())
w["callable"] = [round(s, 3) for s in share]
w.to_csv(f"{R}/windows_callable.tsv", sep="\t", index=False)
print(w[["line", "wset", "chrom", "start", "mb", "state", "callable"]][w.callable < .9].to_string(), "\nwindows under 50% callable:", (w.callable < .5).sum(), "of", len(w), "\n")
f4, e4 = rd("e4", "fits"), rd("e4", "events").merge(w.rename(columns={"wset": "set"})[["line", "set", "chrom", "start", "callable"]], on=["line", "set", "chrom", "start"])
p = f4[f4.variant == "default"].merge(f4[f4.variant == "v020"], on=KEY)
okb = p[p.fit_ok_x & p.fit_ok_y][KEY]
for lab, q in (("all windows", e4), ("callable half or more", e4[e4.callable >= .5])):
    g = q[(q.mb >= 5) & (q.f >= .2)]
    print("G8", lab, "| right in both:", {v: n_of(g[g.variant == v].merge(okb, on=KEY).detected) for v in ("default", "v020", "no_allowance", "no_refit")},
          "| purity given:", n_of(g[g.variant == "fixed"].detected))
    print("   by size, default/v020/fixed", {mb: tuple(n_of((q[(q.variant == v) & (q.mb == mb) & (q.f >= .2)] if v == "fixed" else q[(q.variant == v) & (q.mb == mb) & (q.f >= .2)].merge(okb, on=KEY)).detected)
          for v in ("default", "v020", "fixed")) for mb in (2, 5, 10, 20)})
K = KEY + ["chrom", "start", "mb", "state"]
a = e4[(e4.variant == "default") & (e4.mb >= 5) & (e4.f >= .2)].merge(okb, on=KEY).merge(e4[e4.variant == "v020"], on=K, suffixes=("", "_o"))
print("\nG8, found by one version only\n", a[a.detected != a.detected_o][K + ["detected", "detected_o", "cov_subclonal", "cov_subclonal_o", "mid_call", "mid_state", "mid_flags", "frac_hat_o", "call_flags_o"]].to_string())
f1, e1, e0, f0, f2 = rd("e1", "fits"), rd("e1", "events"), rd("e0", "events"), rd("e0", "fits"), rd("e2", "fits")
KE = KEY + ["chrom", "start", "state"]
o = pd.read_csv(f"{R}/stage3_events.tsv", sep="\t").query("variant=='fixed' and set=='X' and frac_err==frac_err")
for v in ("fixed", "switch_fixed"):
    for lab, ev in (("tags", e1), ("vote", rd("e2", "events"))):
        n = ev[(ev.variant == v) & (ev.set == "X") & ev.frac_err.notna()]
        m = n.merge(o, on=KE, suffixes=("", "_o"))
        if len(m):
            print(f"\nG5 on events with an estimate in both, {v}, {lab}:", {s: (len(x), round(x.frac_err_o.mean(), 4), round(x.frac_err.mean(), 4)) for s, x in m.groupby("state")})
print("\nf = 0.1 on X, found by state, own purity, right fits")
t = {v: (e0 if v == "v020" else e1[e1.variant == v]) for v in ("v020", "default", "no_allowance")}
print(pd.DataFrame({v: d[(d.set == "X") & (d.f == .1) & d.two_state.eq(True) & d.fit_ok].groupby(["purity_true", "line", "state"]).detected.agg(n_of) for v, d in t.items()}).to_string())
allv = pd.concat([f0.assign(variant="v020"), f1, f2.assign(variant="vote_" + f2.variant)])
allv = allv[~allv.variant.str.contains("fixed")]
t = allv.assign(s=allv.purity.round(2).astype(str) + "/" + allv.ploidy.round(2).astype(str) + allv.fit_ok.map({True: " ok", False: ""})).pivot(index=KEY, columns="variant", values="s")
print("\nmixtures wrong in any variant\n", t[(~t.apply(lambda c: c.str.endswith("ok") | c.isna())).any(axis=1)][["v020", "default", "no_refit", "no_allowance", "switch", "tiebreak_any", "no_breakpoints", "vote_default", "vote_no_refit", "vote_switch"]].to_string())
d = f1[f1.variant == "default"]
fl = d["flags"].fillna("").str.contains("ambiguous|mostly_subclonal|alt_")
print("\nwarning flags, default, 66 fits: wrong flagged", n_of(fl[~d.fit_ok]), "; right flagged", n_of(fl[d.fit_ok]))
u = pd.concat([f0.assign(variant="v020"), f1])
print(u[u.set == "undiluted"][["line", "variant", "purity", "ploidy", "sub_mb_outside_x", "flags"]].to_string())
n = pd.read_csv(f"{R}/noise.tsv", sep="\t")
for v in ("default", "timing"):
    x = n[(n.variant == v) & n.exp.isin(["e1", "e5"])]
    print(v, x.assign(line=x.id.str.split("_").str[0]).groupby("line")[["sigma_wave", "flip_frac_est", "slope_gc_1mb", "slope_timing", "se_timing", "var_expl"]].median().round(5).to_string(), "\n zero sigma_wave:", (x.sigma_wave == 0).sum(), "of", len(x))
