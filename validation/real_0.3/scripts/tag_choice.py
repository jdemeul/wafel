#!/usr/bin/env python
"""tag_choice.py RUNS R OUT   can the data choose between the BAM's tags and wafel's read vote, sample by sample?

The 144 stage 3 mixtures (seeds 1 to 3, X2) are fitted both ways. RUNS holds the fits, R the score.py tables.
Candidate rules, listed and committed before their results were looked at. Each reads only what a user has, no truth:
  flips      the source with the lower flip_frac_est (haplotype pieces that change side inside a segment); the primary one,
             as it measures the tags themselves and not the solution
  phi_b      the lower overdispersion of the haplotype fraction
  tagged     the higher share of molecules with a haplotype
  distance   the lower distance of the rank 1 solution
  warnings   fewer of ambiguous, mostly_subclonal, alt_*; the vote when equal
  subclonal  the smaller share of the genome called subclonal
Ties go to the vote, the present behaviour. Baselines: always tags, always vote, and the best possible choice.
Also: do the two solutions agree (purity within 0.05 and ploidy within 0.2 of each other), and is disagreement a warning?
Outcomes: right fits; megabases of clonal truth called subclonal, over mixtures right with both sources.
With 10 or so mixtures that differ in outcome, in few bases, a rule that wins here is a hypothesis, not a result.
"""
import json
import sys

import pandas as pd

RUNS, R, OUT = sys.argv[1:]
MIX = ["line", "purity_true", "depth", "f", "set"]
rows = []
for part, tab, d in [("seed1", {"tags": "e1", "vote": "e2"}, {"tags": "E1/fits", "vote": "E2/fits"})] + [
        (p, {s: f"e3/{q}_{s}" for s in ("tags", "vote")}, {s: f"E3/{q}/{s}/fits" for s in ("tags", "vote")}) for p, q in (("seed2", "s2"), ("seed3", "s3"), ("X2", "x2"))]:
    for src in ("tags", "vote"):
        x = pd.read_csv(f"{R}/{tab[src]}/fits.tsv", sep="\t")
        for r in x[x.set.isin(["X", "Z", "control", "X2"]) & (x.variant == "default")].to_dict("records"):
            name = f"{r['line']}_c{r['purity_true']:g}_D{r['depth']:g}_f{r['f']:g}{'' if r['set'] == 'control' else r['set']}_default"
            j = json.load(open(f"{RUNS}/{d[src]}/{name}/{name}.run.json"))
            assert abs(j["purity"] - r["purity"]) < 1e-3, name
            q = j["qc"]["tumour"] if isinstance(j["qc"], dict) else json.load(open(j["command_line"].split("--qc ")[1].split()[0]))
            assert q["tag_mode"] == {"tags": "tags", "vote": "vcf"}[src], (name, q["tag_mode"])
            fl = j["solution"]["flags"]
            rows.append({k: r[k] for k in MIX} | {"part": part, "src": src, "ok": bool(r["fit_ok"]), "mb": r["sub_mb_outside_x"], "purity": j["purity"], "ploidy": j["ploidy"],
                         "flips": j["noise"]["flip_frac_est"], "phi_b": j["noise"]["phi_b_raw"], "tagged": -q["tagged_fraction"], "distance": j["solution"]["distance"],
                         "warnings": sum(w in fl for w in ("ambiguous", "mostly_subclonal", "alt_")), "subclonal": j["solution"]["frac_subclonal"]})
F = pd.DataFrame(rows)
K = MIX + ["part"]
m = F[F.src == "tags"].merge(F[F.src == "vote"], on=K, suffixes=("_t", "_v"))
assert len(m) == 144
m["agree"] = ((m.purity_t - m.purity_v).abs() <= .05) & ((m.ploidy_t - m.ploidy_v).abs() <= .2)
m["discordant"] = m.ok_t != m.ok_v
RULES = ["flips", "phi_b", "tagged", "distance", "warnings", "subclonal"]
pick = {"always tags": pd.Series(True, m.index), "always vote": pd.Series(False, m.index)} | {r: m[f"{r}_t"] < m[f"{r}_v"] for r in RULES}
out = []
for line in ("both", "COLO829", "HG008"):
    q = (m.line == line) | (line == "both")
    b = q & m.ok_t & m.ok_v
    for r, t in pick.items():
        ok, mb = m.ok_t.where(t, m.ok_v), m.mb_t.where(t, m.mb_v)
        dis = q & m.discordant
        out.append({"line": line, "rule": r, "n": int(q.sum()), "takes tags": int(t[q].sum()), "right": int(ok[q].sum()), "right where sources differ": f"{int(ok[dis].sum())} of {int(dis.sum())}",
                    "Mb, right with both": round(mb[b].mean(), 1)})
    out.append({"line": line, "rule": "best possible", "n": int(q.sum()), "right": int((m.ok_t | m.ok_v)[q].sum()), "Mb, right with both": round(m[["mb_t", "mb_v"]].min(axis=1)[b].mean(), 1)})
o = pd.DataFrame(out)
o.to_csv(f"{OUT}/tag_choice.tsv", sep="\t", index=False)
m.round(5).to_csv(f"{OUT}/tag_choice_mixtures.tsv", sep="\t", index=False)
print(o.to_string(index=False))
print("\nagreement of the two solutions against outcome\n", m.assign(outcome=m.ok_t.map({True: "tags right", False: "tags wrong"}) + ", " + m.ok_v.map({True: "vote right", False: "vote wrong"})).groupby(["line", "outcome", "agree"]).size().unstack(fill_value=0).to_string())
print("\nmixtures where the outcome differs\n", m[m.discordant][K + ["ok_t", "ok_v"] + [f"{r}_{s}" for r in RULES for s in "tv"]].round(4).to_string(index=False))
