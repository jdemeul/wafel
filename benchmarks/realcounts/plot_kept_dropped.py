#!/usr/bin/env python
"""Figure of docs/VALIDATION_0.3.md, section 4: the subclonal calls of wafel 0.2.0 on the two
real cell lines in the plane of depth and haplotype deviation, kept or dropped by 0.3.0rc1.

    python benchmarks/realcounts/plot_kept_dropped.py --old DIR --new DIR --src TREE --out PNG

--old, --new: outputs of `wafel fit` for COLO829 and HG008 written by d1_check.py with the
two versions (<line>.segments.tsv, <line>.solutions.tsv); --src: a wafel source tree, for
expected_rb. A call counts as kept when at least half of its length is still called
subclonal in --new. The count tables are not in the repository.
"""
import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from diagnose_counts import segment_deviations  # noqa: E402

KEPT, DROP = "#1F4E79", "#B5651D"
XL, YL = (-45, 45), (-0.30, 0.22)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ("--old", "--new", "--src", "--out"):
        ap.add_argument(a, required=True)
    args = ap.parse_args()
    sys.path.insert(0, f"{args.src}/src")
    from wafel.subclonal import expected_rb
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.0), layout="constrained", sharey=True)
    for ax, line in zip(axes, ("COLO829", "HG008")):
        sol = pd.read_csv(f"{args.old}/{line}.solutions.tsv", sep="\t").iloc[0]
        s = segment_deviations(pd.read_csv(f"{args.old}/{line}.segments.tsv", sep="\t"), float(sol.purity), float(sol.psi), expected_rb)
        sub = s[s.call == "subclonal"].copy()
        new = pd.read_csv(f"{args.new}/{line}.segments.tsv", sep="\t")
        new = new[new.call == "subclonal"]
        kept = []
        for t in sub.itertuples():
            k = new[(new.chrom == t.chrom) & (new.end > t.start) & (new.start < t.end)]
            kept.append((np.minimum(k.end, t.end) - np.maximum(k.start, t.start)).sum() / (t.end - t.start) >= 0.5)
        kept = np.array(kept, bool)
        x = np.clip(sub.dev_r * 100, XL[0] + 2, XL[1] - 2)
        y = np.clip(sub.dev_b, YL[0] + 0.012, YL[1] - 0.012)
        size = 6 + 5.5 * np.sqrt(sub.Mb.clip(upper=120))
        ax.axhline(0, color="#BBBBBB", lw=0.6, zorder=0)
        ax.axvline(0, color="#BBBBBB", lw=0.6, zorder=0)
        ax.scatter(x[~kept], y[~kept], s=size[~kept], facecolors="none", edgecolors=DROP, linewidths=0.9, zorder=2)
        ax.scatter(x[kept], y[kept], s=size[kept], facecolors=KEPT, edgecolors="white", linewidths=0.4, marker="s", alpha=0.85, zorder=3)
        ax.set_xlim(*XL)
        ax.set_ylim(*YL)
        ax.grid(True, color="#E6E6E6", lw=0.5)
        ax.set_axisbelow(True)
        ax.set_xlabel("Depth, deviation from the nearest clonal state (%)")
        ax.set_title(f"{line}: {int((~kept).sum())} calls dropped ({sub.Mb[~kept].sum():.0f} Mb), "
                     f"{int(kept.sum())} kept ({sub.Mb[kept].sum():.0f} Mb)", loc="left", fontsize=11)
    axes[0].set_ylabel("Haplotype fraction, deviation\nfrom the nearest clonal state")
    handles = [Line2D([], [], marker="s", ls="", mfc=KEPT, mec="white", ms=8, label="still called subclonal by the new version"),
               Line2D([], [], marker="o", ls="", mfc="none", mec=DROP, ms=8, label="called subclonal by the old version only"),
               Line2D([], [], marker="o", ls="", mfc="none", mec="#6B6B6B", ms=np.sqrt(11.5), label="1 Mb"),
               Line2D([], [], marker="o", ls="", mfc="none", mec="#6B6B6B", ms=np.sqrt(6 + 5.5 * np.sqrt(50)), label="50 Mb (marker area grows with length)")]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, fontsize=10)
    fig.savefig(args.out, dpi=300)


if __name__ == "__main__":
    main()
