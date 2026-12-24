#!/usr/bin/env python
"""Score wafel fits of the mixtures: fits.tsv (one row per fit) and events.tsv (one row per planted event and fit).

A fit is right when purity is within 0.05 and ploidy within 0.2 of the truth. Events are runs of one published
state of 5 Mb or more on the chromosomes with subclones (gaps up to 1 Mb bridged), scored with event_metrics of
benchmarks/wbench.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from make_truth import STEP, put

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--fits", required=True, help="directory with one folder {id}_{variant} per fit")
ap.add_argument("--mixtures", required=True)
ap.add_argument("--truth", required=True, help="directory with {line}.truth.tsv.gz")
ap.add_argument("--wbench", required=True, help="benchmarks/wbench of the wafel repository")
ap.add_argument("--outdir", default=".")
args = ap.parse_args()
sys.path.insert(0, os.path.dirname(os.path.abspath(args.wbench)))
from wafel.schema import Config  # noqa: E402
from wbench.evaluate import event_metrics  # noqa: E402

ONE_STEP = ["2+1", "1+0", "2+0", "2+2"]


def events(truth, chroms):
    rows = []
    for c in chroms:
        d = truth[(truth.chrom == c) & truth.major.notna()]
        cur = None
        for p, a, b in zip(d.pos, d.major, d.minor):
            if cur and (a, b) == (cur["dv_a"], cur["dv_b"]) and p - cur["end"] <= 1e6:
                cur["end"] = p
            else:
                cur = dict(chrom=c, start=p, end=p, dv_a=a, dv_b=b)
                rows.append(cur)
    e = pd.DataFrame(rows, columns=["chrom", "start", "end", "dv_a", "dv_b"])
    e["start"] -= STEP // 2
    e["end"] += STEP // 2
    e["mb"] = (e.end - e.start) / 1e6
    e = e[(e.mb >= 5) & ~((e.dv_a == 1) & (e.dv_b == 1))].copy()
    e["state"] = e.dv_a.astype(int).astype(str) + "+" + e.dv_b.astype(int).astype(str)
    e["bg_a"] = e["bg_b"] = 1.
    e["two_state"] = e.state.isin(ONE_STEP)
    return e.reset_index(drop=True)


mix = pd.read_csv(args.mixtures, keep_default_na=False)
truth, cache, cfg = {}, {}, Config()
fits, evs = [], []
for m in mix.to_dict("records"):
    for name in sorted(d for d in os.listdir(args.fits) if d.startswith(m["id"] + "_")):
        variant, p = name[len(m["id"]) + 1:], os.path.join(args.fits, name, name)
        if m["line"] not in truth:
            truth[m["line"]] = pd.read_csv(f"{args.truth}/{m['line']}.truth.tsv.gz", sep="\t")
        g = truth[m["line"]]
        run = json.load(open(p + ".run.json"))
        sol = pd.read_csv(p + ".solutions.tsv", sep="\t")
        seg = pd.read_csv(p + ".segments.tsv", sep="\t")
        purity = np.nan if run["purity"] is None else run["purity"]
        c, q, x = float(m["purity"]), float(m["ploidy_true"]), m["score_chroms"].split()
        near = sol[(abs(sol.purity - c) <= .05) & (abs(sol.ploidy - q) <= .2)]
        ok = bool(abs(purity - c) <= .05 and abs(run["ploidy"] - q) <= .2)
        z = put(g, seg.assign(sub=(seg.call == "subclonal").astype(int)), ["n_tot1", "sub"])
        known, on_x = g.total.notna(), g.chrom.isin(x)
        sub, right, out = z["sub"] == 1, z.n_tot1 == g.total, known & ~on_x
        head = dict(line=m["line"], purity_true=c, depth=int(m["depth"]), f=float(m["f"]), set=m["set"], variant=variant)
        fits.append({**head, "wafel_version": run["wafel_version"], "purity": purity, "ploidy": run["ploidy"],
                     "ploidy_true": q, "fit_ok": ok, "rank_true": int(near["rank"].iloc[0]) if len(near) else "-",
                     "flags": str(sol["flags"].iloc[0]).replace("nan", ""),
                     "clonal_correct": (right & (z["sub"] == 0) & out).sum() / out.sum(),
                     "main_state_correct": (right & out).sum() / out.sum(),
                     "sub_outside_x": (sub & out).sum() / out.sum(), "sub_mb_outside_x": (sub & out).sum() * STEP / 1e6,
                     "sub_on_x": (sub & known & on_x).sum() / max((known & on_x).sum(), 1),
                     "kappa": run["noise"]["kappa"], "phi_b": run["noise"]["phi_b"]})
        if not x:
            continue
        key = (m["line"], *x)
        if key not in cache:
            cache[key] = events(g, x)
        for e in cache[key].to_dict("records"):
            r = event_metrics(seg, {**e, "ccf": float(m["f"]) if m["x_chroms"] else 1.}, cfg)
            k = seg[(seg.chrom == e["chrom"]) & (seg.end > e["start"]) & (seg.start < e["end"])]
            evs.append({**head, "fit_ok": ok, **{a: e[a] for a in ("chrom", "start", "end", "mb", "state", "two_state")},
                        **r, "any_complex": bool(k["flags"].fillna("").str.contains("complex").any())})
if not fits:
    sys.exit("no fit found that matches the mixtures")
pd.DataFrame(fits).round(4).to_csv(f"{args.outdir}/fits.tsv", sep="\t", index=False)
if evs:
    pd.DataFrame(evs).round(4).to_csv(f"{args.outdir}/events.tsv", sep="\t", index=False)
print(len(fits), "fits,", len(evs), "event rows")
