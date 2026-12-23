"""Explore burst settings against the acceptance targets, on a small subset of V9 `dev`.

For each setting (applied on top of the measured switch rate and tag error of a profile):
- the two V9a genomes at purity 1 with timing_sd 0.008 (tri, hypo): phasing statistics
  (wbench/phasing_stats.py, with wafel's pieces), fit, false subclonal Mb by evidence;
- four V9b genomes (tri and hypo, purity 0.7, 30x, f 0.3 and 0.7): fraction error with
  purity and ploidy given (oracle), per event.
The genomes are simulated afresh (not cached) and use the 0.2.0 caller of this tree.

    python benchmarks/realike/explore_bursts.py --out DIR --jobs 2 \
        --setting NAME:tag_burst_rate_per_mb=0.2,tag_burst_len=1e6,tag_burst_flip=0.06 ...

Writes DIR/explore_genomes.tsv and DIR/explore_events.tsv (one row per genome or event and
setting). ``--base`` names the profile whose switch rate and eps_tag are used (real_tags).
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse  # noqa: E402
import sys  # noqa: E402
from multiprocessing import get_context  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from wafel import simulate as sim  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import evaluate as ev  # noqa: E402
from wbench import phasing_stats as ps  # noqa: E402
from wbench import realike as R  # noqa: E402


def _parse(s):
    name, _, kv = s.partition(":")
    return name, {k: float(v) for k, v in (x.split("=") for x in filter(None, kv.split(",")))}


def subset():
    a = [t for t in R.tasks_v9a("dev") if t["purity"] == 1.0 and t["tags"] == "real_tags" and t["timing_sd"] == 0.008]
    b = [t for t in R.tasks_v9b("dev") if t["purity"] == 0.7 and t["depth"] == 30 and t["f"] in (0.3, 0.7)]
    return a + b


def one(arg):
    name, kw, task = arg
    cfg = Config()
    rng = np.random.default_rng(task["seed"])
    planted = R.PLANTED_CHROMS[task["archetype"]] if task["exp"] == "v9b" else ()
    g, prof, edf = R.archetype_profile(rng, task["archetype"], planted=planted, f=task.get("f", 1.0))
    res = sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=False,
                       normal_depth=R.NORMAL_DEPTH, seed=task["seed"], timing_sd=task["timing_sd"], **kw)
    base = dict(setting=name, **{k: v for k, v in kw.items()}, exp=task["exp"], archetype=task["archetype"],
                purity=task["purity"], f=task.get("f", np.nan))
    if task["exp"] == "v9a":
        chain = ev.run_chain(res, cfg)
        fr = chain["fr"]
        row = dict(base, **ps.phasing_stats(res.hap, res.truth_segments, chain["pieces"]))
        row.update(fit_ok=ev.fit_metrics(fr, res.params)["fit_ok"], kappa=chain["noise"]["kappa"],
                   phi_b=chain["noise"]["phi_b"], mb_clonal=R.clonal_mb(res.truth_segments),
                   mb_fp=ev.genome_metrics(fr.calls, res.truth_segments, cfg)["mb_subclonal_fp"],
                   **R.false_subclonal_by_evidence(fr.calls, res.truth_segments, cfg))
        return [row], []
    # V9b: segment once, then the oracle fit only
    from wafel import fit, normalise as nz, segment as sg
    from dataclasses import replace
    cfg = replace(cfg, het_source="normal")
    bins = nz.normalise(res.bins, normal_bins=res.normal_bins, cfg=cfg)
    noise = nz.estimate_noise(bins, res.hap, cfg)
    segs, pieces = sg.segment(bins, res.hap, cfg, noise=noise)
    orc = fit.fit_and_call(segs, pieces, noise, cfg, purity=float(res.params["purity"]),
                           ploidy=float(res.params["ploidy"]))
    erows = []
    for _, e in edf.iterrows():
        m = ev.event_metrics(orc.calls, e, cfg, prefix="or_")
        erows.append(dict(base, type=e["type"], length_mb=e["length_mb"], **m))
    return [dict(base, kappa=noise["kappa"], phi_b=noise["phi_b"])], erows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--setting", action="append", default=[])
    ap.add_argument("--base", default="real_tags")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    base = {k: v for k, v in sim.NOISE_PROFILES[a.base].items() if k in ("switch_rate_per_mb", "eps_tag")}
    jobs = []
    for s in a.setting:
        name, kw = _parse(s)
        jobs += [(name, dict(base, **kw), t) for t in subset()]
    with get_context("fork").Pool(a.jobs) as pool:
        res = pool.map(one, jobs, chunksize=1)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    g = pd.DataFrame([r for x in res for r in x[0]])
    e = pd.DataFrame([r for x in res for r in x[1]])
    for name, df in (("explore_genomes", g), ("explore_events", e)):
        p = out / f"{name}.tsv"
        if p.exists():  # append to earlier explorations
            df = pd.concat([pd.read_csv(p, sep="\t"), df], ignore_index=True)
        df.to_csv(p, sep="\t", index=False, float_format="%.6g")
    print(g.to_string())
    if len(e):
        ex = e[e["or_state_class"] == "exact"]
        print(ex.groupby(["setting", "type"])["or_frac_err"].agg(["mean", "size"]).round(4).to_string())


if __name__ == "__main__":
    main()
