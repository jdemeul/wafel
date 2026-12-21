"""Where the false subclonal calls of the liberal defaults came from, and what removes them.

Background: halving the pass-2 segmentation penalty (seg_penalty 0.5) together with
Battenberg's minimum-deviation rule raised detection of low-fraction subclones, but the
full benchmark then showed more false subclonal segments on clonal genomes. This script
reproduces the two experiments that explain and fix it.

  clonal  the 72 purely clonal simulated genomes of benchmark V1 (aberrant profiles; three
          purities, two depths, tumour-only and matched) and V6 (eight noise conditions).
          Every subclonal call is false. Full chain, purity and ploidy fitted.
  events  the 160 designed genomes of benchmark V3 (1,600 subclonal events). Detection with
          the true purity and ploidy supplied, and false subclonal calls outside the events.

Each genome is simulated once and segmented once per segmentation penalty; the settings
differ in Config fields only.

Run from the repository root (about 25 min on two cores):

    python benchmarks/followup/false_calls_experiment.py --jobs 2

Tables written next to this file:
  clonal_false_calls.csv     one row per clonal genome and setting
  clonal_false_segments.csv  one row per false subclonal segment (first four settings),
                             with its size, evidence and the truth under it
  events_detection.csv       events and detections per setting, type, fraction, length,
                             depth and purity
  events_false_calls.csv     false subclonal Mb and segments outside the events, per genome
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # benchmarks/, for wbench

from wafel import simulate as sim  # noqa: E402
from wafel import subclonal as sc  # noqa: E402
from wafel.schema import SEGMENT_COLUMNS, Config  # noqa: E402
from wbench import evaluate as ev  # noqa: E402
from wbench import experiments as ex  # noqa: E402

#: name -> Config overrides. The first is wafel 0.1.0, the sixth the 0.2.0 default.
SETTINGS = {
    "interval_pen1.0_bh": dict(clonal_rule="interval", seg_penalty=1.0, clonal_multiplicity="bh"),
    "interval_pen0.5_bh": dict(clonal_rule="interval", seg_penalty=0.5, clonal_multiplicity="bh"),
    "min_dev_pen1.0_bh": dict(clonal_rule="min_deviation", seg_penalty=1.0, clonal_multiplicity="bh"),
    "min_dev_pen0.5_bh": dict(clonal_rule="min_deviation", seg_penalty=0.5, clonal_multiplicity="bh"),
    "min_dev_pen0.5_scan": dict(clonal_rule="min_deviation", seg_penalty=0.5, clonal_multiplicity="scan"),
    "min_dev_pen0.5_scan_bh": dict(clonal_rule="min_deviation", seg_penalty=0.5, clonal_multiplicity="scan_bh"),
    # the look-elsewhere factor of a whole human genome: the simulated genomes are 228 Mb
    # (clonal) and 474 Mb (events), so their own factor is 13 and 6 times smaller
    "min_dev_pen0.5_scan_bh_2.9Gb": dict(clonal_rule="min_deviation", seg_penalty=0.5,
                                         clonal_multiplicity="scan_bh", scan_genome_length=2.9e9),
}
#: settings for which every false segment is written out
DETAILED = ("interval_pen1.0_bh", "interval_pen0.5_bh", "min_dev_pen1.0_bh", "min_dev_pen0.5_bh")
#: settings run on the designed events (the two single changes add little there)
EVENT_SETTINGS = ("interval_pen1.0_bh", "min_dev_pen0.5_bh", "min_dev_pen0.5_scan",
                  "min_dev_pen0.5_scan_bh", "min_dev_pen0.5_scan_bh_2.9Gb")


def clonal_tasks() -> list[dict]:
    out = [t for t in ex.tasks_v1(False) if t["profile"] == "aberrant"]
    out += [t for t in ex.tasks_v6(False) if t["design"] == "clonal"]
    return out


def _simulate_clonal(task):
    g, prof = ex._mini_clonal_profile(task["seed"], flat=False)
    if task["exp"] == "v1":
        matched = task["mode"] == "matched"
        return sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not matched,
                            normal_depth=30.0 if matched else None, seed=task["seed"])
    kw, _ = ex.V6_CONDITIONS[task["condition"]]
    skw = dict(purity=task["purity"], depth=30.0, tumour_only=True, seed=task["seed"])
    skw.update(kw)
    return sim.simulate(prof, g, **skw)


def _truth_under(truth: pd.DataFrame, chrom, start, end) -> dict:
    """Which true states lie under a called segment, and how much of each (Mb)."""
    t = truth[(truth["chrom"] == chrom) & (truth["end"] > start) & (truth["start"] < end)]
    if not len(t):
        return dict(truth_states="", truth_n_states=0, truth_modal_frac=np.nan)
    ov = np.minimum(t["end"], end) - np.maximum(t["start"], start)
    key = t["n_maj1"].astype(int).astype(str) + "+" + t["n_min1"].astype(int).astype(str)
    w = ov.groupby(key.to_numpy()).sum().sort_values(ascending=False)
    return dict(truth_states=";".join(f"{k}:{v / 1e6:.2f}" for k, v in w.items()),
                truth_n_states=int(len(w)), truth_modal_frac=float(w.iloc[0] / w.sum()))


def run_clonal(task: dict) -> dict:
    res = _simulate_clonal(task)
    base = {k: task.get(k) for k in ("exp", "condition", "mode", "purity", "depth", "seed")}
    cache: dict[float, tuple] = {}
    g_rows, s_rows = [], []
    for name, over in SETTINGS.items():
        cfg = replace(Config(), **over)
        chain = ev.run_chain(res, cfg, seg_cache=cache.get(cfg.seg_penalty))
        cache[cfg.seg_penalty] = (chain["bins"], chain["noise"], chain["segs"], chain["pieces"])
        fr, cfg2 = chain["fr"], chain["cfg"]
        m = ev.genome_metrics(fr.calls, res.truth_segments, cfg2)
        fm = ev.fit_metrics(fr, res.params)
        g_rows.append(dict(base, setting=name, fit_ok=fm.get("fit_ok"), n_subclonal_fp=m["n_subclonal_fp"],
                           mb_subclonal_fp=m["mb_subclonal_fp"], genome_mb=m["genome_mb"]))
        sub = fr.calls[fr.calls["call"] == "subclonal"]
        if name not in DETAILED or not len(sub) or not np.isfinite(fr.rho):
            continue
        # the clonality test of the final (merged) segments, for the deviations it saw
        prep = sc.prepare(fr.calls[SEGMENT_COLUMNS], fr.pieces, chain["noise"], cfg2)
        ct = sc.clonal_test(prep, fr.rho, fr.psi, cfg2)
        idx = {sid: i for i, sid in enumerate(prep.seg["segment_id"].to_numpy())}
        for _, c in sub.iterrows():
            i = idx[c["segment_id"]]
            s_rows.append(dict(
                base, setting=name, fit_ok=fm.get("fit_ok"), chrom=c["chrom"], start=int(c["start"]),
                end=int(c["end"]), length_mb=(c["end"] - c["start"]) / 1e6, n_reads=c["n_reads"],
                n_tagged=c["n_tagged"], n_pieces=c["n_pieces"], r=c["r"], se_r=c["se_r"], b=c["b"], se_b=c["se_b"],
                clonal_state=f"{ct.state[i][0]:.0f}+{ct.state[i][1]:.0f}", dev_b=ct.dev_b[i], dev_r=ct.dev_r[i],
                lrt=ct.lrt[i], p=ct.p[i], q=ct.q[i],
                pair=f"{c['n_maj1']:.0f}+{c['n_min1']:.0f}|{c['n_maj2']:.0f}+{c['n_min2']:.0f}",
                frac1=c["frac1"], flags=c["flags"],
                **_truth_under(res.truth_segments, c["chrom"], c["start"], c["end"])))
    return dict(genomes=g_rows, segments=s_rows)


def run_events(task: dict) -> dict:
    _, edf, res, _, _ = ex._run_events(task)
    cache: dict[float, dict] = {}
    g_rows, e_rows = [], []
    for name in EVENT_SETTINGS:
        over = SETTINGS[name]
        cfg = replace(Config(), **over)
        if cfg.seg_penalty not in cache:
            cache[cfg.seg_penalty] = ev.run_chain(res, cfg)  # for its segments; the fitted calls are not used
        chain = dict(cache[cfg.seg_penalty])
        chain["cfg"] = cfg2 = replace(chain["cfg"], **over)
        orc = ev.run_oracle(chain, res.params, cfg2)
        gm = ev.genome_metrics(orc.calls, res.truth_segments, cfg2, exclude=edf)
        g_rows.append(dict(setting=name, seed=task["seed"], type=task["type"], ccf=task["ccf"], depth=task["depth"],
                           purity=task["purity"], or_mb_subclonal_fp=gm["mb_subclonal_fp"],
                           or_n_subclonal_fp=gm["n_subclonal_fp"], genome_mb=gm["genome_mb"]))
        for _, e in edf.iterrows():
            m = ev.event_metrics(orc.calls, e, cfg2, prefix="or_")
            e_rows.append(dict(setting=name, seed=task["seed"], depth=task["depth"], purity=task["purity"],
                               type=e["type"], ccf=e["ccf"], length_mb=e["length_mb"],
                               detected=m["or_detected"], state_class=m["or_state_class"]))
    return dict(genomes=g_rows, events=e_rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--outdir", type=Path, default=HERE)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    with Pool(args.jobs) as pool:
        c = pool.map(run_clonal, clonal_tasks(), chunksize=1)
        e = pool.map(run_events, ex.tasks_v3(False), chunksize=1)
    genomes = pd.DataFrame([r for o in c for r in o["genomes"]])
    genomes.to_csv(args.outdir / "clonal_false_calls.csv", index=False)
    pd.DataFrame([r for o in c for r in o["segments"]]).to_csv(args.outdir / "clonal_false_segments.csv", index=False)
    events = pd.DataFrame([r for o in e for r in o["events"]])
    keys = ["setting", "type", "ccf", "length_mb", "depth", "purity"]
    det = events.groupby(keys).agg(events=("detected", "size"), detected=("detected", "sum"),
                                   exact_pair=("state_class", lambda x: int((x == "exact").sum()))).reset_index()
    det.to_csv(args.outdir / "events_detection.csv", index=False)
    pd.DataFrame([r for o in e for r in o["genomes"]]).to_csv(args.outdir / "events_false_calls.csv", index=False)
    print(genomes.groupby("setting", sort=False).agg(
        genomes=("seed", "size"), genomes_with_false_call=("n_subclonal_fp", lambda s: int((s > 0).sum())),
        false_segments=("n_subclonal_fp", "sum"), false_mb=("mb_subclonal_fp", "sum")).round(1).to_string())
    print(det.groupby("setting", sort=False)[["events", "detected"]].sum().to_string())


if __name__ == "__main__":
    main()
