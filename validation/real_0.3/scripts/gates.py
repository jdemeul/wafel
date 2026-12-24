#!/usr/bin/env python
"""gates.py R OLD_RESULTS   gates G1 to G9 and rules DR1 to DR3 on the round 1 material (docs/HANDOFF_REAL_DATA_0.3.md, 8 to 10)

R holds e1, e2, e5, e6 (score.py) and e4 (score_windows.py), each with fits.tsv and events.tsv, and e0 with the
0.2.0 settings on the 66 tables. OLD_RESULTS is validation/real/results (stored 0.2.0 fits with purity given).
noise.tsv in R: id parts, variant, sigma_wave of every fit of e1 and e5.
"""
import sys

import numpy as np
import pandas as pd

R, OLD = sys.argv[1:3]
KEY = ["line", "purity_true", "depth", "f", "set"]
rd = lambda e, t: pd.read_csv(f"{R}/{e}/{t}.tsv", sep="\t", keep_default_na=True)  # noqa: E731
S3 = lambda d: d[d.set.isin(["X", "Z", "control"])]  # noqa: E731
n_of = lambda x: f"{int(x.sum())} of {len(x)}"  # noqa: E731


def both(a, b, col="sub_mb_outside_x"):
    """fits right in both, their mean megabases on clonal truth outside the planted events"""
    m = a.merge(b, on=KEY, suffixes=("_a", "_b"))
    assert len(m) == len(a) == len(b), (len(m), len(a), len(b))
    m = m[m.fit_ok_a & m.fit_ok_b]
    return len(m), m[col + "_a"].mean(), m[col + "_b"].mean()


def planted(e):
    return e[(e.set == "X") & e.two_state.eq(True) & e.fit_ok]


def g35(ev, fixed):
    p = planted(ev)
    hi, lo = p[p.f >= .2], p[p.f == .1]
    c = p[p.covered.notna()].covered.eq(True)
    x = fixed[(fixed.set == "X") & fixed.frac_err.notna()]
    out = {"found f>=0.2": n_of(hi.detected.eq(True)), "found f=0.1": n_of(lo.detected.eq(True)), "interval covers f": n_of(c),
           "cover share": round(c.mean(), 3), "mean fraction error": round(p.frac_err.mean(), 4)}
    for s in ("2+0", "2+1", "2+2", "1+0"):
        y = x[x.state == s].frac_err
        out[f"fixed: error {s}"] = f"{y.mean():+.4f} (n={len(y)})"
    return out


def main():
    f0, e0, f1, e1 = rd("e0", "fits"), rd("e0", "events"), rd("e1", "fits"), rd("e1", "events")
    ofx = pd.read_csv(f"{OLD}/stage3_events.tsv", sep="\t").query("variant == 'fixed'")
    rows = []
    for v in ["v020 (0.2.0)", "default", "no_refit", "no_allowance", "switch", "tiebreak_any", "no_breakpoints"]:
        f, e = (f0, e0) if v.startswith("v020") else (f1[f1.variant == v], e1[e1.variant == v])
        fx = ofx if v.startswith("v020") else e1[e1.variant == {"switch": "switch_fixed"}.get(v, "fixed")]
        r = {"variant": v}
        for s in ("undiluted", "dilution_TNu", "dilution_TNf"):
            r[f"right {s}"] = n_of(f[f.set == s].fit_ok)
        r["right stage 3"] = n_of(S3(f).fit_ok)
        k, a, b = both(S3(f0), S3(f))
        r |= {"right in both": k, "Mb 0.2.0": round(a, 1), "Mb": round(b, 1)}
        g = g35(e, fx)
        if v not in ("v020 (0.2.0)", "default", "switch"):
            g = {q: ("" if q.startswith("fixed") else z) for q, z in g.items()}
        c = e[(e.set == "control") & e.two_state.eq(True)]
        r |= g | {"control events called": n_of(c.detected.eq(True)), "control: any overlap": n_of(c.cov_subclonal > 0)}
        rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(f"{R}/gates_e1.tsv", sep="\t", index=False)
    print(t.set_index("variant").T.to_string(), "\n")
    if len(sys.argv) > 3:
        return
    # fits whose verdict changed
    m = f0.merge(f1[f1.variant == "default"], on=KEY, suffixes=("_020", "_030"))
    ch = m[m.fit_ok_020 != m.fit_ok_030]
    print("verdict changed 0.2.0 -> default:", len(ch), "\n", ch[KEY + ["purity_020", "ploidy_020", "purity_030", "ploidy_030",
          "ploidy_true_030", "rank_true_030", "flags_030"]].to_string() if len(ch) else "")
    # DR1, DR2 on E1, E2, E4; DR3 on E2 against E1
    f2, e2, f4, e4 = rd("e2", "fits"), rd("e2", "events"), rd("e4", "fits"), rd("e4", "events")
    f4 = f4.rename(columns={"sub_mb_outside": "sub_mb_outside_x"})
    f4w = f4[f4.variant.isin(["default", "no_refit"])]
    out = []
    for lab, sets in (("DR1 no_refit", [("e1", f1), ("e2", f2), ("e4", f4w)]), ("DR2 switch", [("e1", f1), ("e2", f2)])):
        alt = lab.split()[1]
        for line in ("COLO829", "HG008", "both"):
            D, A = (pd.concat([d[(d.variant == v)].assign(exp=k) for k, d in sets]) for v in ("default", alt))
            if line != "both":
                D, A = D[D.line == line], A[A.line == line]
            q = D.merge(A, on=KEY + ["exp"], suffixes=("_d", "_a"))
            assert len(q) == len(D) == len(A)
            z = q[q.fit_ok_d & q.fit_ok_a]
            out.append({"rule": lab, "line": line, "right default": n_of(q.fit_ok_d), "right other": n_of(q.fit_ok_a),
                        "Mb default": round(z.sub_mb_outside_x_d.mean(), 1), "Mb other": round(z.sub_mb_outside_x_a.mean(), 1), "right in both": len(z)})
    t3 = S3(f1[f1.variant == "default"])
    v3 = f2[f2.variant == "default"]
    for line in ("COLO829", "HG008", "both"):
        a, b = (t3, v3) if line == "both" else (t3[t3.line == line], v3[v3.line == line])
        k, x, y = both(a, b)
        out.append({"rule": "DR3 tags against vote", "line": line, "right default": n_of(a.fit_ok), "right other": n_of(b.fit_ok),
                    "Mb default": round(x, 1), "Mb other": round(y, 1), "right in both": k})
    d = pd.DataFrame(out)
    d.to_csv(f"{R}/rules.tsv", sep="\t", index=False)
    print(d.to_string(), "\n")
    rows = []
    for k, ev in (("e1", e1), ("e2", e2)):
        for v, fxv in (("default", "fixed"), ("switch", "switch_fixed"), ("no_refit", "fixed")):
            for line in ("COLO829", "HG008", "both"):
                e, x = ev[ev.variant == v], ev[ev.variant == fxv]
                if line != "both":
                    e, x = e[e.line == line], x[x.line == line]
                rows.append({"exp": k, "variant": v, "line": line, **g35(e, x)})
    d = pd.DataFrame(rows)
    d.to_csv(f"{R}/events_summary.tsv", sep="\t", index=False)
    print(d.to_string(), "\n")
    # G7
    n = rd(".", "noise")
    q = n[(n.exp == "e5")].merge(n[(n.exp == "e1") & (n.variant == "default")], on="id", suffixes=("_t", "_d"))
    q["ratio"] = q.sigma_wave_t / q.sigma_wave_d
    f5 = rd("e5", "fits").merge(f1[f1.variant == "default"], on=KEY, suffixes=("_t", "_d"))
    for line in ("COLO829", "HG008"):
        x, y = q[q.id.str.startswith(line)], f5[f5.line == line]
        print(f"G7 {line}: median sigma_wave ratio {x.ratio.median():.3f} over {len(x)} fits; right default {n_of(y.fit_ok_d)}, timing "
              f"{n_of(y.fit_ok_t)}, lost {int((y.fit_ok_d & ~y.fit_ok_t).sum())}")
    # G8
    p = f4[f4.variant == "default"].merge(f4[f4.variant == "v020"], on=KEY, suffixes=("_d", "_o"))
    okb = p[p.fit_ok_d & p.fit_ok_o][KEY]
    rows = []
    for v in ("default", "v020", "no_allowance", "no_refit", "fixed"):
        e = e4[e4.variant == v]
        e = e if v == "fixed" else e.merge(okb, on=KEY)
        g = e[(e.mb >= 5) & (e.f >= .2)]
        r = {"variant": v, "right": n_of(f4[f4.variant == v].fit_ok), "G8 found": n_of(g.detected.eq(True)),
             "Mb outside (right in both)": round(f4[f4.variant == v].merge(okb, on=KEY).sub_mb_outside_x.mean(), 1)}
        for mb in (2, 5, 10, 20):
            r[f"{mb} Mb f>=0.2"] = n_of(e[(e.mb == mb) & (e.f >= .2)].detected.eq(True))
            r[f"{mb} Mb f=0.1"] = n_of(e[(e.mb == mb) & (e.f == .1)].detected.eq(True))
        c = e[e.covered.notna()].covered.eq(True)
        r |= {"exact states": n_of(e[e.detected.eq(True)].state_class == "exact"), "covers": n_of(c), "mean error": round(e.frac_err.mean(), 4)}
        rows.append(r)
    d = pd.DataFrame(rows)
    d.to_csv(f"{R}/gate_g8.tsv", sep="\t", index=False)
    print(d.set_index("variant").T.to_string(), "\n")
    # G9
    f6 = rd("e6", "fits")
    print(f6[["line", "purity_true", "set", "variant", "purity", "ploidy", "fit_ok", "rank_true", "sub_mb_outside_x", "flags"]].to_string())


if __name__ == "__main__":
    main()
