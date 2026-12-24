#!/usr/bin/env python
"""gates_e4.py FITS_X EVENTS_X FITS_X2 EVENTS_X2 CONTROLS OUT   G8 on the windows of X2, and pooled with X

G8 as in gates.py: found windows of 5 Mb or more at f of 0.2 or more, in mixtures right in both versions; default at
least 95% of v020. CONTROLS is a directory with the fits of the unplanted base mixtures, {base}_{default|v020}.
`called without planting`: subclonal calls of default or v020 cover half of the window in the base mixture; G8 is given
with and without these windows. Written before the first fit on X2.
"""
import sys

import pandas as pd

fx, ex, f2, e2, controls, out = sys.argv[1:]
KEY = ["line", "purity_true", "depth", "f", "set"]
rd = lambda p: pd.read_csv(p, sep="\t")  # noqa: E731
F = pd.concat([rd(fx).assign(part="X"), rd(f2).assign(part="X2")], ignore_index=True)
E = pd.concat([rd(ex).assign(part="X"), rd(e2).assign(part="X2")], ignore_index=True)
n_of = lambda x: f"{int(x.sum())} of {len(x)}"  # noqa: E731
segs = {}


def called(e):
    for v in ("default", "v020"):
        p = f"{e.line}_c{e.purity_true:g}_D{e.depth}_f0_{v}"
        if p not in segs:
            s = rd(f"{controls}/{p}/{p}.segments.tsv")
            segs[p] = s[s.call == "subclonal"]
        s = segs[p][segs[p].chrom == e.chrom]
        if (s.end.clip(upper=e.end) - s.start.clip(lower=e.start)).clip(lower=0).sum() >= .5 * (e.end - e.start):
            return True
    return False


w = E.drop_duplicates(["line", "purity_true", "depth", "chrom", "start", "end"])[["line", "purity_true", "depth", "chrom", "start", "end", "mb", "state", "part", "set"]].copy()
w["bg"] = [called(e) for e in w.itertuples()]
E = E.merge(w[["line", "purity_true", "depth", "chrom", "start", "end", "bg"]], on=["line", "purity_true", "depth", "chrom", "start", "end"], validate="m:1")
print("windows called without planting\n", w[w.bg].to_string(index=False), "\n")
p = F[F.variant == "default"].merge(F[F.variant == "v020"], on=KEY + ["part"], suffixes=("_d", "_o"))
okb = p[p.fit_ok_d & p.fit_ok_o][KEY]
rows = []
for part, line in (("X", None), ("X2", None), ("X and X2", None), ("X2", "COLO829"), ("X2", "HG008")):
    q = lambda d: d[d.part.isin(part.split(" and ")) & (d.line.eq(line) if line else True)]  # noqa: E731
    for v in ("default", "v020", "no_allowance", "no_refit", "fixed"):
        f, e = q(F[F.variant == v]), q(E[E.variant == v])
        e = e if v == "fixed" else e.merge(okb, on=KEY)
        g = e[(e.mb >= 5) & (e.f >= .2)]
        r = {"part": part + (f" {line}" if line else ""), "variant": v, "right": n_of(f.fit_ok), "right in both": len(f.merge(okb, on=KEY)), "G8 found": n_of(g.detected.eq(True)),
             "G8 without bg": n_of(g[~g.bg].detected.eq(True)), "Mb outside": round(f.merge(okb, on=KEY).sub_mb_outside.mean(), 1)}
        for mb in (2, 5, 10, 20):
            r[f"{mb} Mb f>=0.2"] = n_of(e[(e.mb == mb) & (e.f >= .2) & ~e.bg].detected.eq(True))
            r[f"{mb} Mb f=0.1"] = n_of(e[(e.mb == mb) & (e.f == .1) & ~e.bg].detected.eq(True))
        k = e[~e.bg]
        r |= {"exact states": n_of(k[k.detected.eq(True)].state_class == "exact"), "covers": n_of(k[k.covered.notna()].covered.eq(True)), "mean error": round(k.frac_err.mean(), 4)}
        rows.append(r)
r = pd.DataFrame(rows)
r.to_csv(out, sep="\t", index=False)
for part, d in r.groupby("part", sort=False):
    a, b = (int(d[d.variant == v]["G8 found"].iloc[0].split()[0]) for v in ("default", "v020"))
    c, e = (int(d[d.variant == v]["G8 without bg"].iloc[0].split()[0]) for v in ("default", "v020"))
    print(f"\n{part}: G8 {a} against {b}, {'met' if a >= .95 * b else 'NOT met'}; without windows called unplanted {c} against {e}, {'met' if c >= .95 * e else 'NOT met'}")
    print(d.drop(columns="part").set_index("variant").T.to_string())
