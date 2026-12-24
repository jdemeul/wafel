#!/usr/bin/env python
"""gates_e3.py R OUTDIR   gates G1 to G6 and rules DR1 to DR3 with the replicates and X2 (E3), and fits that flip between seeds

R holds the score.py tables: e0 (0.2.0 settings, seed 1, tags), e1 (seed 1, tags), e2 (seed 1, vote) and
e3/{s2,s3,x2}_{tags,vote}. Only stage 3 sets are read (X, Z, control; X2). Read as follows, fixed before any fit:
- gates: default against v020, tags, per part (seed 1, 2, 3, X2) and pooled. G1 here is the stage 3 part: right fits of
  default at least those of v020. G2 at most half; G3 count at least 95% of v020; G4 85%; G6 none.
- G5: `fixed` against the round 1 figures of 0.2.0 (at most half of -0.0357 and -0.0384), as v020 has no fixed fits here.
- megabases: mean over fits right in both arms. As mixtures with one base share all reads outside the planted
  chromosomes, also the mean of the means per base (line, purity, depth, seed), and in how many bases the first arm has less.
- flips: of the mixtures drawn with seeds 1, 2 and 3, those whose verdict is not the same in all three.
"""
import os
import sys

import pandas as pd

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
R, OUT = sys.argv[1:]
MIX = ["line", "purity_true", "depth", "f", "set"]
KEY = MIX + ["part"]
BASE = ["line", "purity_true", "depth", "seed"]
SETS = ["X", "Z", "control", "X2"]
n_of = lambda x: f"{int(x.sum())} of {len(x)}"  # noqa: E731


def load(t):
    out = []
    for part, src, d in [("seed1", "tags", "e0"), ("seed1", "tags", "e1"), ("seed1", "vote", "e2")] + [
            (p, s, f"e3/{q}_{s}") for p, q in (("seed2", "s2"), ("seed3", "s3"), ("X2", "x2")) for s in ("tags", "vote")]:
        x = pd.read_csv(f"{R}/{d}/{t}.tsv", sep="\t")
        x = x[x.set.isin(SETS)]
        if d == "e0":
            x = x.assign(variant="v020")
        out.append(x[x.variant.isin(["default", "v020", "no_refit", "switch", "fixed"])].assign(part=part, src=src))
    x = pd.concat(out, ignore_index=True)
    return x.assign(seed=x.part.map({"seed1": 1, "seed2": 2, "seed3": 3, "X2": 1}))


F, E = load("fits"), load("events")
assert not F.duplicated(KEY + ["src", "variant"]).any()
PARTS = ["seed1", "seed2", "seed3", "X2"]
arm = lambda d, v, s="tags": d[(d.variant == v) & (d.src == s)]  # noqa: E731


def pair(a, b):
    m = a.merge(b, on=KEY, suffixes=("_a", "_b"))
    assert len(m) == len(a) == len(b) > 0, (len(m), len(a), len(b))
    k = m[m.fit_ok_a & m.fit_ok_b]
    k = k.assign(seed=k.seed_a)
    g = k.groupby(BASE)[["sub_mb_outside_x_a", "sub_mb_outside_x_b"]].mean()
    return {"n": len(m), "right_a": int(m.fit_ok_a.sum()), "right_b": int(m.fit_ok_b.sum()), "right_both": len(k),
            "mb_a": round(k.sub_mb_outside_x_a.mean(), 1), "mb_b": round(k.sub_mb_outside_x_b.mean(), 1),
            "mb_a_bases": round(g.iloc[:, 0].mean(), 1), "mb_b_bases": round(g.iloc[:, 1].mean(), 1),
            "bases_a_less": f"{int((g.iloc[:, 0] < g.iloc[:, 1]).sum())} of {len(g)}"}


def gates(fa, fb, ea, eb, fx, name):
    p = pair(fa, fb)
    pl = [e[e.set.isin(["X", "X2"]) & e.two_state.eq(True) & e.fit_ok] for e in (ea, eb)]
    hi, lo = [[e[(e.f >= .2) if h else (e.f == .1)].detected.eq(True) for e in pl] for h in (True, False)]
    cov = [e[e.covered.notna()].covered.eq(True) for e in pl]
    x = fx[fx.set.isin(["X", "X2"]) & fx.frac_err.notna()]
    er = {s: x[x.state == s].frac_err for s in ("2+0", "2+1", "2+2", "1+0")}
    c = ea[(ea.set == "control") & ea.two_state.eq(True)].detected.eq(True)
    r = {"part": name, "G1 default": f"{p['right_a']} of {p['n']}", "G1 v020": f"{p['right_b']} of {p['n']}", "G1": p["right_a"] >= p["right_b"],
         "G2 Mb default": p["mb_a"], "G2 Mb v020": p["mb_b"], "G2 n": p["right_both"], "G2": p["mb_a"] <= .5 * p["mb_b"],
         "G3 default": n_of(hi[0]), "G3 v020": n_of(hi[1]), "G3": hi[0].sum() >= .95 * hi[1].sum(),
         "f0.1 default": n_of(lo[0]), "f0.1 v020": n_of(lo[1]),
         "G4 default": n_of(cov[0]), "G4 v020": n_of(cov[1]), "G4": cov[0].mean() >= .85}
    r |= {f"G5 {s}": f"{e.mean():+.4f} (n={len(e)})" for s, e in er.items()}
    r["G5"] = abs(er["2+0"].mean()) <= .0357 / 2 and abs(er["2+1"].mean()) <= .0384 / 2
    r |= {"G6 default": n_of(c) if len(c) else "", "G6": (c.sum() == 0) if len(c) else ""}
    return r


rows = []
for lab, parts, line in [(p, [p], None) for p in PARTS] + [("seeds 1-3", PARTS[:3], None), ("all", PARTS, None), ("all COLO829", PARTS, "COLO829"), ("all HG008", PARTS, "HG008")]:
    f, e = (d[d.part.isin(parts) & (d.line.eq(line) if line else True)] for d in (F, E))
    rows.append(gates(arm(f, "default"), arm(f, "v020"), arm(e, "default"), arm(e, "v020"), arm(e, "fixed"), lab))
    if "all" in lab:  # the same with the read vote
        rows.append(gates(arm(f, "default", "vote"), arm(f, "v020"), arm(e, "default", "vote"), arm(e, "v020"), arm(e, "fixed", "vote"), lab + ", vote"))
g = pd.DataFrame(rows)
os.makedirs(OUT, exist_ok=True)
g.to_csv(f"{OUT}/e3_gates.tsv", sep="\t", index=False)
print(g.set_index("part").T.to_string(), "\n")

rows = []
for rule, (va, sa), (vb, sb) in [("DR1 default | no_refit, tags", ("default", "tags"), ("no_refit", "tags")), ("DR1 default | no_refit, vote", ("default", "vote"), ("no_refit", "vote")),
                                 ("DR2 default | switch, tags", ("default", "tags"), ("switch", "tags")), ("DR2 default | switch, vote", ("default", "vote"), ("switch", "vote")),
                                 ("DR3 tags | vote, default", ("default", "tags"), ("default", "vote"))]:
    for lab, q in [(p, F.part == p) for p in PARTS] + [("COLO829", F.line == "COLO829"), ("HG008", F.line == "HG008"), ("all", F.line.notna())]:
        rows.append({"rule": rule, "part": lab, **pair(arm(F[q], va, sa), arm(F[q], vb, sb))})
d = pd.DataFrame(rows)
d.to_csv(f"{OUT}/e3_rules.tsv", sep="\t", index=False)
print(d.to_string(), "\n")

rows, det = [], []
for (s, v), x in F[(F.part != "X2") & (F.variant != "fixed")].groupby(["src", "variant"]):
    t = x.pivot(index=MIX, columns="seed", values="fit_ok").astype(int)
    assert t.shape[1] == 3 and t.notna().all().all()
    k = t.sum(axis=1)
    rows.append({"src": s, "variant": v, "mixtures": len(t), "right seed 1": t[1].sum(), "right seed 2": t[2].sum(), "right seed 3": t[3].sum(),
                 "always right": (k == 3).sum(), "always wrong": (k == 0).sum(), "flip": k.isin([1, 2]).sum()})
    det.append(t[k.isin([1, 2])].reset_index().assign(src=s, variant=v))
fl = pd.DataFrame(rows)
fl.to_csv(f"{OUT}/e3_flips.tsv", sep="\t", index=False)
print(fl.to_string(), "\n")
det = pd.concat(det)
det.to_csv(f"{OUT}/e3_flips_mixtures.tsv", sep="\t", index=False)
print(det.to_string())
w = F[~F.fit_ok & F.variant.isin(["default", "v020"])]
fg = F.assign(warn=F["flags"].fillna("").str.contains("ambiguous|mostly_subclonal|alt_"))
print("\nwarnings\n", fg[fg.variant.isin(["default", "v020"])].groupby(["src", "variant", "fit_ok"]).warn.agg(n_of).to_string())
print("\nwrong fits\n", w[KEY + ["src", "variant", "purity", "ploidy", "ploidy_true", "rank_true", "flags"]].to_string())
