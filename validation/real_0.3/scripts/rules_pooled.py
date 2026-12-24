#!/usr/bin/env python
"""rules_pooled.py R OUT   DR1 to DR3 as the handoff pools them (section 10): all mixtures of E1 to E4, per line and together

R holds the score.py tables (e1, e2, e4, e3/{s2,s3,x2}_{tags,vote}). DR3 uses mixtures counted both ways. `only a` and
`only b` are the fits right in one arm only. Written after gates_e3.py had been read; the pooling is that of the handoff.
"""
import sys

import pandas as pd

R, OUT = sys.argv[1:]
MIX = ["line", "purity_true", "depth", "f", "set"]
SETS = [("e1", "e1", "tags"), ("e1", "e2", "vote"), ("e4", "e4", "tags")] + [(q, f"e3/{q}_{s}", s) for q in ("s2", "s3", "x2") for s in ("tags", "vote")]
load = lambda t: pd.concat([pd.read_csv(f"{R}/{d}/{t}.tsv", sep="\t").assign(exp=e, src=s) for e, d, s in SETS], ignore_index=True)  # noqa: E731
F, E = load("fits"), load("events")
F["sub_mb_outside_x"] = F.sub_mb_outside_x.fillna(F.sub_mb_outside)  # score_windows.py (E4) names the column without _x


def row(rule, line, a, b, key):
    m = a.merge(b, on=key, suffixes=("_a", "_b"))
    assert len(m) and not m.duplicated(key).any()
    k = m[m.fit_ok_a & m.fit_ok_b]
    assert k[["sub_mb_outside_x_a", "sub_mb_outside_x_b"]].notna().all().all()
    ra, rb, ma, mb = int(m.fit_ok_a.sum()), int(m.fit_ok_b.sum()), k.sub_mb_outside_x_a.mean(), k.sub_mb_outside_x_b.mean()
    r = {"rule": rule, "line": line, "n": len(m), "right_a": ra, "right_b": rb, "only_a": ra - len(k), "only_b": rb - len(k),
         "mb_a": round(ma, 1), "mb_b": round(mb, 1)}
    if rule.startswith("DR1"):
        r["as written"] = "on" if ra >= rb - 1 and ma <= mb else "off"
    elif rule.startswith("DR3"):
        r["as written"] = "vote" if rb >= ra - 1 and mb <= ma else "tags"
    else:
        ev = E[E.set.isin(["X", "Z", "control", "X2"]) & (E.line.eq(line) | (line == "both"))]
        c = {v: ev[(ev.variant == v) & ev.covered.notna()].covered.eq(True).mean() for v in ("default", "switch")}
        er = {(v, s): ev[(ev.variant == v) & ev.set.isin(["X", "X2"]) & (ev.state == s)].frac_err.mean() for v in c for s in ("2+0", "2+1")}
        gain = c["switch"] - c["default"] >= .05 or all(abs(er["switch", s]) <= .5 * abs(er["default", s]) for s in ("2+0", "2+1"))
        r |= {"cover_a": round(c["default"], 3), "cover_b": round(c["switch"], 3)} | {f"err {s} {v}": round(x, 4) for (v, s), x in er.items()}
        r["as written"] = "on" if rb >= ra - 1 and mb <= 1.1 * ma and gain else "off"
    return r


rows = []
for line in ("COLO829", "HG008", "both"):
    f = F[F.line.eq(line) | (line == "both")]
    for rule, v in (("DR1 default | no_refit", "no_refit"), ("DR2 default | switch", "switch")):
        rows.append(row(rule, line, f[f.variant == "default"], f[f.variant == v], MIX + ["exp", "src"]))
    d = f[f.variant == "default"]
    rows.append(row("DR3 tags | vote", line, d[d.src == "tags"], d[d.src == "vote"], MIX + ["exp"]))
t = pd.DataFrame(rows).sort_values("rule", kind="stable")
t.to_csv(OUT, sep="\t", index=False)
print(t.to_string(index=False))
