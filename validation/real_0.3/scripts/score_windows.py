#!/usr/bin/env python
"""score_windows.py FITS MIXTURES.csv WINDOWS.tsv TRUTH_DIR WBENCH OUTDIR   E4: fits.tsv and events.tsv

As workflow/bin/score.py: a fit is right when purity is within 0.05 and ploidy within 0.2; events are scored with
event_metrics of benchmarks/wbench (found: subclonal calls cover half of the window). The other state is 1+1.
sub_mb_outside is the known truth outside the four windows that is called subclonal.
"""
import json
import os
import sys

import pandas as pd

fits, mixtures, windows, truth_dir, wbench, outdir = sys.argv[1:]
sys.path[:0] = [os.path.dirname(os.path.abspath(wbench)),
                os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../real/workflow/bin")]
from make_truth import STEP, put  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench.evaluate import event_metrics  # noqa: E402

mix, win = pd.read_csv(mixtures), pd.read_csv(windows, sep="\t")
truth = {x: pd.read_csv(f"{truth_dir}/{x}.truth.tsv.gz", sep="\t") for x in mix.line.unique()}
F, E, cfg = [], [], Config()
for m in mix.itertuples():
    w = win[(win.line == m.line) & (win.wset == m.set)]
    g = truth[m.line]
    inside = pd.Series(False, index=g.index)
    for x in w.itertuples():
        inside |= (g.chrom == x.chrom) & (g.pos >= x.start) & (g.pos < x.end)
    for name in sorted(d for d in os.listdir(fits) if d.startswith(m.id + "_")):
        p = f"{fits}/{name}/{name}"
        run, seg = json.load(open(p + ".run.json")), pd.read_csv(p + ".segments.tsv", sep="\t")
        ok = run["purity"] is not None and abs(run["purity"] - m.purity) <= .05 and abs(run["ploidy"] - m.ploidy_true) <= .2
        sub = put(g, seg.assign(sub=(seg.call == "subclonal").astype(int)), ["sub"])["sub"] == 1
        head = dict(line=m.line, purity_true=m.purity, depth=m.depth, f=m.f, set=m.set, variant=name[len(m.id) + 1:], fit_ok=ok)
        F.append({**head, "purity": run["purity"], "ploidy": run["ploidy"], "ploidy_true": m.ploidy_true,
                  "flags": ";".join(run.get("fit_flags") or []), "sub_mb_outside": (sub & g.total.notna() & ~inside).sum() * STEP / 1e6})
        for x in w.to_dict("records"):
            r = event_metrics(seg, {**x, "bg_a": 1., "bg_b": 1., "ccf": m.f}, cfg)
            E.append({**head, **{k: x[k] for k in ("chrom", "start", "end", "mb", "state")}, **r})
pd.DataFrame(F).round(4).to_csv(f"{outdir}/fits.tsv", sep="\t", index=False)
pd.DataFrame(E).round(4).to_csv(f"{outdir}/events.tsv", sep="\t", index=False)
print(len(F), "fits,", len(E), "event rows")
