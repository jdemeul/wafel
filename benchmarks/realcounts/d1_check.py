#!/usr/bin/env python
"""Check D1 of docs/dev/PLAN_0.3.md: matched fits of the undiluted cell lines on real counts.

Fits COLO829 and HG008 (tumour with its normal, no SV file) with the wafel source tree
given by --src and an optional config, and compares the subclonal calls with those of
wafel 0.2.0 on the cluster (validation/real/results/stage1_subclonal_calls.tsv), which
carry the share of each call that lies on clonal truth.

Columns written (one row per line):
  purity, ploidy, flags           first solution
  n_seg, n_sub, sub_mb            segments, subclonal segments, their megabases
  old_false_mb                    megabases 0.2.0 called subclonal on clonal truth (the cluster's figure)
  old_false_still_mb              of those, megabases still called subclonal (overlap x share on clonal truth)
  real_<region>                   share of the old subclonal megabases NOT on clonal truth in a region the
                                  report judges real that is still called subclonal
  new_mb                          megabases called subclonal now that no old call covers (truth unknown)
  T_<class>_mb, T_<class>_still   with --targets (d1_targets.tsv, amendment of 23 December, night): megabases of
                                  0.2.0 subclonal calls on clonal truth per class, and megabases of them still
                                  called subclonal. Classes: depth_only (the cluster's flag), towards_half
                                  (imbalanced truth state, haplotype fraction below it, depth within 5%), other.
  T_gate_share                    still called / listed, over depth_only and towards_half: the gate asks for 0.5 or less
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

# regions the real-data report judges to hold real subclones (hg38; arms split at the centromere, Mb)
REAL = {
    "COLO829": {"1p": ("chr1", 0, 123.4e6), "10p": ("chr10", 0, 39.8e6), "18": ("chr18", 0, 1e12),
                "8": ("chr8", 0, 1e12)},
    "HG008": {"1q": ("chr1", 123.4e6, 1e12), "2q": ("chr2", 93.9e6, 1e12), "10": ("chr10", 0, 1e12),
              "Xp": ("chrX", 0, 60.6e6)},
}


def overlap_bp(a: pd.DataFrame, b: pd.DataFrame, weight=None) -> float:
    """Sum over rows of ``a`` of weight x bases covered by the union of ``b`` (same chromosome)."""
    tot = 0.0
    for chrom, ga in a.groupby("chrom"):
        gb = b[b.chrom == chrom].sort_values("start")
        if gb.empty:
            continue
        s, e = gb.start.to_numpy(float), gb.end.to_numpy(float)
        for i, r in enumerate(ga.itertuples()):
            ov = np.clip(np.minimum(e, r.end) - np.maximum(s, r.start), 0, None).sum()
            tot += ov * (1.0 if weight is None else float(ga[weight].iloc[i]))
    return tot


def run_fit(src: str, counts: Path, line: str, outdir: Path, config: str | None) -> float:
    env = dict(os.environ, PYTHONPATH=f"{src}/src")
    pre = counts / f"{line}-PB"
    cmd = [sys.executable, "-c", "import sys; from wafel.cli import main; sys.exit(main())", "fit",
           "--bins", f"{pre}_T.bins.tsv.gz", "--hap", f"{pre}_T.hap.tsv.gz",
           "--normal-bins", f"{pre}_N.bins.tsv.gz", "--qc", f"{pre}_T.count_qc.json",
           "--prefix", line, "--outdir", str(outdir), "--no-plots"]
    if config:
        cmd += ["--config", config]
    t0 = time.time()
    p = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"wafel fit failed for {line}:\n{p.stderr[-2000:]}")
    return time.time() - t0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", required=True, help="wafel source tree (its src/ is put first on PYTHONPATH)")
    ap.add_argument("--counts", type=Path, required=True)
    ap.add_argument("--old-calls", type=Path, required=True, help="stage1_subclonal_calls.tsv")
    ap.add_argument("--config", default=None)
    ap.add_argument("--label", required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--reuse", action="store_true", help="do not fit again when the outputs are there")
    ap.add_argument("--targets", type=Path, default=None, help="d1_targets.tsv")
    args = ap.parse_args()
    old_all = pd.read_csv(args.old_calls, sep="\t")
    rows = []
    for line in ("COLO829", "HG008"):
        out = args.outdir / args.label
        out.mkdir(parents=True, exist_ok=True)
        done = out / f"{line}.run.json"
        secs = float("nan") if (args.reuse and done.exists()) else run_fit(args.src, args.counts, line, out, args.config)
        seg = pd.read_csv(out / f"{line}.segments.tsv", sep="\t")
        sol = pd.read_csv(out / f"{line}.solutions.tsv", sep="\t")
        info = json.load(open(out / f"{line}.run.json"))
        sub = seg[seg.call == "subclonal"]
        old = old_all[(old_all.line == line) & (old_all["mode"] == "TN")].copy()
        old["false_share"] = old.share_on_clonal_truth.fillna(0.0)
        old["real_share"] = 1.0 - old["false_share"]
        row = dict(label=args.label, line=line, purity=round(float(sol.purity.iloc[0]), 3),
                   ploidy=round(float(sol.ploidy.iloc[0]), 3), flags=sol["flags"].iloc[0],
                   n_seg=len(seg), n_sub=len(sub), sub_mb=round((sub.end - sub.start).sum() / 1e6, 1),
                   n_sub_lt3=int(((sub.end - sub.start) < 3e6).sum()),
                   old_false_mb=round((old.Mb * old.false_share).sum(), 1),
                   old_false_still_mb=round(overlap_bp(old, sub, "false_share") / 1e6, 1))
        for name, (chrom, lo, hi) in REAL[line].items():
            reg = old[(old.chrom == chrom) & (old.start >= lo) & (old.end <= hi) & (old.real_share > 0.5)]
            tot = float(((reg.end - reg.start) * reg.real_share).sum())
            row[f"real_{name}"] = round(overlap_bp(reg, sub, "real_share") / tot, 2) if tot > 0 else np.nan
            row[f"real_{name}_mb"] = round(tot / 1e6, 1)
        old_iv = old[["chrom", "start", "end"]]
        row["new_mb"] = round(((sub.end - sub.start).sum() - overlap_bp(sub, old_iv)) / 1e6, 1)
        if args.targets is not None:
            tg = pd.read_csv(args.targets, sep="\t")
            tg = tg[tg.line == line]
            num = den = 0.0
            for c in ("depth_only", "towards_half", "other"):
                k = tg[tg.cls == c]
                tot = float((k.end - k.start).sum()) / 1e6
                still = overlap_bp(k, sub) / 1e6
                row[f"T_{c}_mb"] = round(tot, 1)
                row[f"T_{c}_still"] = round(still, 1)
                if c != "other":
                    num += still
                    den += tot
            row["T_gate_share"] = round(num / den, 2) if den > 0 else np.nan
        noise = info.get("noise", {})
        for k in ("kappa", "phi_b", "sigma_wave", "flip_frac_est"):
            if k in noise and noise[k] is not None:
                row[k] = round(float(noise[k]), 4)
        row["fit_s"] = round(secs, 1)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(args.outdir / f"d1_{args.label}.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(df.T.to_string())


if __name__ == "__main__":
    main()
