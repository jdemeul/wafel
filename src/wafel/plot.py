"""Figures for wafel: genome-wide profile, purity/ploidy search surface, (r, b) lattice.

Design rules shared by the three plots
--------------------------------------
* Figures are built with ``matplotlib.figure.Figure`` + ``FigureCanvasAgg`` and styled
  inside ``matplotlib.rc_context``: importing this module or calling a function never
  changes the user's backend or global rcParams.
* One colour per entity in all plots (Okabe-Ito, colour-blind safe): major haplotype
  copy number vermillion, minor blue, subclonal green, total-only / neutral grey, clonal
  dark grey. Colour is never the only cue: haplotypes sit at fixed vertical offsets,
  subclonal segments are shaded and drawn with width proportional to cell fraction.
* Depth ratio is drawn on a log2-spaced axis (ticks labelled with the ratio) so that
  gains and losses are symmetric; values beyond the axis are drawn as clip markers.
* Copy number is capped at ``CN_CAP`` with clip markers.

Public API: :func:`plot_profile`, :func:`plot_sunrise`, :func:`plot_lattice`.
"""
from __future__ import annotations

import os
from contextlib import contextmanager

import matplotlib as mpl
import matplotlib.patheffects  # noqa: F401  (mpl.patheffects)
import matplotlib.ticker  # noqa: F401
import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from .lik import major_fraction, total_ratio

__all__ = ["plot_profile", "plot_sunrise", "plot_lattice", "COLOURS"]

# --------------------------------------------------------------------------- #
# palette (Okabe-Ito) and constants
# --------------------------------------------------------------------------- #
COLOURS = {
    "major": "#D55E00",      # vermillion
    "minor": "#0072B2",      # blue
    "subclonal": "#009E73",  # bluish green
    "clonal": "#4D4D4D",     # dark grey
    "total": "#8C8C8C",      # neutral grey (total-only)
    "points": "#9A9A9A",     # raw aggregated data
    "best": "#E69F00",       # orange: best solution marker on the sunrise
    "band": "#F3F3F3",       # alternating chromosome background
}
CN_CAP = 8                    # copy number axis cap
DEPTH_WINDOW_BP = 300_000     # aggregation window for the profile
MIN_HAP_WINDOW = 20           # minimum molecules for a plotted haplotype-fraction window
DPI = 150
LATTICE_R_PERCENTILE = 99.5  # the lattice plot's depth axis ends here (plus a margin)


@contextmanager
def _style(base: float):
    """Local rcParams: open frame, outward ticks, frameless legends, three font sizes."""
    rc = {
        "font.size": base - 1,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "axes.titleweight": "regular",
        "axes.titlelocation": "left",
        "xtick.labelsize": base - 2,
        "ytick.labelsize": base - 2,
        "legend.fontsize": base - 1,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
    with mpl.rc_context(rc):
        yield


def _save(fig: Figure, path) -> None:
    if path is None:
        return
    path = os.fspath(path)
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    fig.savefig(path, dpi=DPI)


def _new_figure(figsize):
    fig = Figure(figsize=figsize, dpi=DPI)
    FigureCanvasAgg(fig)
    return fig


# --------------------------------------------------------------------------- #
# helpers: genome layout, aggregation
# --------------------------------------------------------------------------- #
def _chrom_key(c: str):
    s = str(c)
    s = s[3:] if s.lower().startswith("chr") else s
    if s.isdigit():
        return (0, int(s), "")
    order = {"X": 1, "Y": 2, "M": 3, "MT": 3}
    return (1, order.get(s.upper(), 9), s)


def _chrom_label(c: str) -> str:
    s = str(c)
    return s[3:] if s.lower().startswith("chr") else s


def _layout(bins, calls):
    """Chromosome order, lengths and cumulative offsets (bp)."""
    ln = {}
    for df in (bins, calls):
        if df is None or len(df) == 0:
            continue
        for c, e in df.groupby("chrom")["end"].max().items():
            ln[c] = max(ln.get(c, 0), int(e))
    chroms = sorted(ln, key=_chrom_key)
    lengths = np.array([ln[c] for c in chroms], float)
    offsets = np.concatenate([[0.0], np.cumsum(lengths)[:-1]])
    return chroms, dict(zip(chroms, offsets)), dict(zip(chroms, lengths))


def _bin_size(bins) -> int:
    return int(np.median((bins["end"] - bins["start"]).to_numpy())) if len(bins) else 10_000


def _aggregate_depth(bins, offs, window_bp, min_valid=5):
    """Mean depth ratio per window of unmasked bins -> (x, ratio) arrays (genome coords)."""
    b = bins
    if "mask" in b:
        b = b[~b["mask"].astype(bool)]
    b = b[np.isfinite(b["ratio"].to_numpy(float))]
    if len(b) == 0:
        return np.array([]), np.array([])
    mid = (b["start"].to_numpy(float) + b["end"].to_numpy(float)) / 2
    w = (mid // window_bp).astype(np.int64)
    wt = b["expected"].to_numpy(float) if "expected" in b else np.ones(len(b))
    wt = np.where(np.isfinite(wt) & (wt > 0), wt, 1.0)
    d = pd.DataFrame({"chrom": b["chrom"].to_numpy(), "w": w, "mid": mid,
                      "rw": b["ratio"].to_numpy(float) * wt, "wt": wt})
    g = d.groupby(["chrom", "w"], sort=False)
    out = g.agg(mid=("mid", "mean"), rw=("rw", "sum"), wt=("wt", "sum"), n=("mid", "size")).reset_index()
    out = out[out["n"] >= min_valid]
    x = out["mid"].to_numpy() + out["chrom"].map(offs).to_numpy(float)
    return x, (out["rw"] / out["wt"]).to_numpy()


def _segment_index(chrom_arr, pos_arr, calls):
    """Row index in ``calls`` of the segment containing each position (-1 if none)."""
    idx = np.full(len(pos_arr), -1, dtype=np.int64)
    chrom_arr = np.asarray(chrom_arr)
    pos_arr = np.asarray(pos_arr, float)
    for c, sub in calls.reset_index(drop=True).groupby("chrom"):
        m = chrom_arr == c
        if not m.any():
            continue
        order = np.argsort(sub["start"].to_numpy())
        st = sub["start"].to_numpy()[order]
        en = sub["end"].to_numpy()[order]
        rows = sub.index.to_numpy()[order]
        k = np.searchsorted(st, pos_arr[m], side="right") - 1
        ok = (k >= 0)
        kk = np.clip(k, 0, len(st) - 1)
        ok &= pos_arr[m] < en[kk]
        res = np.where(ok, rows[kk], -1)
        idx[m] = res
    return idx


def _aggregate_hap(hap, calls, phaselets, offs, window_bp):
    """Folded haplotype fraction per (phase set, window[, segment]) -> x, f (major side)."""
    if hap is None or len(hap) == 0:
        return np.array([]), np.array([])
    h = hap.copy()
    mid = (h["start"].to_numpy(float) + h["end"].to_numpy(float)) / 2
    h["mid"] = mid
    h["w"] = (mid // window_bp).astype(np.int64)
    calls = calls.reset_index(drop=True)
    orient_by_seg = None
    if phaselets is not None and len(phaselets) and "post_h1_major" in phaselets:
        h["seg"] = _segment_index(h["chrom"].to_numpy(), mid, calls)
        sid = calls["segment_id"].to_numpy()
        h["segment_id"] = np.where(h["seg"] >= 0, sid[np.clip(h["seg"], 0, None)], -1)
        ph = phaselets.copy()
        ph["post_h1_major"] = pd.to_numeric(ph["post_h1_major"], errors="coerce")
        ph = ph.drop_duplicates(["segment_id", "ps"])
        h = h.merge(ph[["segment_id", "ps", "post_h1_major"]], on=["segment_id", "ps"], how="left")
        keys = ["chrom", "ps", "w", "segment_id"]
        orient_by_seg = True
    else:
        keys = ["chrom", "ps", "w"]
    agg_cols = dict(mid=("mid", "mean"), n_h1=("n_h1", "sum"), n_h2=("n_h2", "sum"))
    if orient_by_seg:
        agg_cols["pm"] = ("post_h1_major", "first")
    a = h.groupby(keys, sort=False).agg(**agg_cols).reset_index()
    n = a["n_h1"] + a["n_h2"]
    a = a[n >= MIN_HAP_WINDOW]
    n = a["n_h1"] + a["n_h2"]
    f = (a["n_h1"] / n).to_numpy(float)
    folded = np.maximum(f, 1 - f)
    if orient_by_seg:
        pm = a["pm"].to_numpy(float)
        oriented = np.where(pm > 0.5, f, 1 - f)
        folded = np.where(np.isfinite(pm), oriented, folded)
    x = a["mid"].to_numpy() + a["chrom"].map(offs).to_numpy(float)
    return x, folded


def _fmt(v, nd=2, na="n/a"):
    return na if v is None or not np.isfinite(v) else f"{v:.{nd}f}"


def _states(row):
    """Haplotype states of a call: list of (n_maj, n_min, fraction); None entries as NaN."""
    sub = str(row.get("call", "")) == "subclonal"
    n1 = (row.get("n_maj1", np.nan), row.get("n_min1", np.nan), row.get("frac1", np.nan))
    if sub:
        n2 = (row.get("n_maj2", np.nan), row.get("n_min2", np.nan), row.get("frac2", np.nan))
        f1 = n1[2]
        f2 = n2[2]
        if not np.isfinite(f1) and np.isfinite(f2):
            f1 = 1 - f2
        if not np.isfinite(f2) and np.isfinite(f1):
            f2 = 1 - f1
        return [(n1[0], n1[1], f1), (n2[0], n2[1], f2)]
    return [(n1[0], n1[1], 1.0)]


def _is_total_only(row) -> bool:
    """Alleles cannot be told apart: flag total_only, or a state without both alleles."""
    if "total_only" in str(row.get("flags", "")).split(";"):
        return True
    return not (np.isfinite(row.get("n_maj1", np.nan)) and np.isfinite(row.get("n_min1", np.nan)))


def _totals(row):
    """Total copy-number states of a call: list of (n_tot, fraction), from n_tot1/n_tot2.

    n_maj1 is never read as a total: total-only rows carry NaN alleles and the totals
    live in n_tot1/n_tot2 (schema.CALL_COLUMNS).
    """
    if "n_tot1" not in row.index:
        raise ValueError("calls lack column 'n_tot1' (tables from an older wafel); re-run fit")
    out = [(row.get("n_tot1", np.nan), 1.0)]
    if str(row.get("call", "")) == "subclonal":
        f1 = row.get("frac1", np.nan)
        f2 = row.get("frac2", np.nan)
        f1 = f1 if np.isfinite(f1) else (1 - f2 if np.isfinite(f2) else np.nan)
        f2 = f2 if np.isfinite(f2) else (1 - f1 if np.isfinite(f1) else np.nan)
        out = [(row.get("n_tot1", np.nan), f1), (row.get("n_tot2", np.nan), f2)]
    return [(t, f) for t, f in out if np.isfinite(t) and np.isfinite(f)]


# --------------------------------------------------------------------------- #
# plot_profile
# --------------------------------------------------------------------------- #
def plot_profile(bins, hap, calls, pieces, phaselets=None, *, purity, ploidy,
                 title=None, path=None) -> Figure:
    """Genome-wide depth ratio, haplotype fraction and copy number (three stacked panels).

    ``bins``: normalised bins (chrom, start, end, ratio, mask, expected optional);
    ``hap``: per (bin, phase set) counts; ``calls``: segments with calls;
    ``pieces``: per (segment, phase set) counts (used only to orient windows when
    ``phaselets`` is absent from the pipeline, i.e. not needed here); ``phaselets``:
    optional table (chrom, start, end, ps, segment_id, post_h1_major) giving which
    haplotype is major in each phaselet piece. Returns the Figure; saves it to ``path``.
    """
    calls = calls.reset_index(drop=True)
    with _style(11):
        fig = _new_figure((16, 9))
        axes = fig.subplots(3, 1, sharex=True, gridspec_kw=dict(height_ratios=[3, 3, 3.4]))
        ax1, ax2, ax3 = axes
        fig.subplots_adjust(left=0.06, right=0.995, top=0.875, bottom=0.07, hspace=0.07)

        chroms, offs, lens = _layout(bins, calls)
        total = float(sum(lens.values())) if lens else 1.0
        win = max(DEPTH_WINDOW_BP, _bin_size(bins))

        # background bands, separators, chromosome labels
        for i, c in enumerate(chroms):
            for ax in axes:
                if i % 2 == 0:
                    ax.axvspan(offs[c], offs[c] + lens[c], color=COLOURS["band"], lw=0, zorder=0)
                if i > 0:
                    ax.axvline(offs[c], color="#BBBBBB", lw=0.5, zorder=0.5)
        centres = [offs[c] + lens[c] / 2 for c in chroms]
        ax3.set_xticks(centres)
        ax3.set_xticklabels([_chrom_label(c) for c in chroms])
        ax3.tick_params(axis="x", length=0, pad=3)
        ax3.set_xlabel("Chromosome")
        ax3.set_xlim(0, total)
        for ax in (ax1, ax2):
            ax.tick_params(axis="x", length=0)

        # subclonal spans
        sub_mask = (calls["call"].astype(str) == "subclonal").to_numpy()
        seg_off = calls["chrom"].map(offs).to_numpy(float)
        sx0 = calls["start"].to_numpy(float) + seg_off
        sx1 = calls["end"].to_numpy(float) + seg_off
        for ax in axes:
            for a0, a1 in zip(sx0[sub_mask], sx1[sub_mask]):
                ax.axvspan(a0, a1, color=COLOURS["subclonal"], alpha=0.10, lw=0, zorder=0.8)

        # ---- panel 1: depth ratio (log2 spaced) ------------------------------
        x, r = _aggregate_depth(bins, offs, win)
        rseg = calls["r"].to_numpy(float)
        fin = rseg[np.isfinite(rseg) & (rseg > 0)]
        hi = 2.0
        lo = 0.25
        if len(fin):
            hi = float(np.clip(np.nanmax(fin) * 1.2, 2.0, 8.0))
            lo = float(np.clip(np.nanmin(fin) / 1.2, 0.05, 0.5))
        hi = 2 ** (np.ceil(np.log2(hi) * 2) / 2)
        lo = 2 ** (np.floor(np.log2(lo) * 2) / 2)
        ax1.set_yscale("log", base=2)
        ax1.set_ylim(lo, hi)
        inside = (r >= lo) & (r <= hi)
        ax1.scatter(x[inside], r[inside], s=5, c=COLOURS["points"], lw=0, alpha=0.7,
                    rasterized=True, zorder=2)
        up, dn = r > hi, r < lo
        ax1.scatter(x[up], np.full(up.sum(), hi), s=14, marker="^", c=COLOURS["clonal"], lw=0,
                    rasterized=True, zorder=3, clip_on=False)
        ax1.scatter(x[dn], np.full(dn.sum(), lo), s=14, marker="v", c=COLOURS["clonal"], lw=0,
                    rasterized=True, zorder=3, clip_on=False)
        ok = np.isfinite(rseg) & (rseg > 0)
        segs_r = [[(a0, v), (a1, v)] for a0, a1, v in zip(sx0[ok], sx1[ok], rseg[ok]) if lo <= v <= hi]
        ax1.add_collection(LineCollection(segs_r, colors=COLOURS["clonal"], linewidths=2.0, zorder=4))
        for a0, a1, v in zip(sx0[ok], sx1[ok], rseg[ok]):
            if v > hi or v < lo:
                ax1.plot([(a0 + a1) / 2], [hi if v > hi else lo], marker="^" if v > hi else "v",
                         ms=6, color="#222222", mec="white", mew=0.5, ls="", zorder=5, clip_on=False)
        ticks = [t for t in 2.0 ** np.arange(-4, 4) if lo * 0.999 <= t <= hi * 1.001]
        ax1.set_yticks(ticks)
        ax1.set_yticklabels([f"{t:g}" for t in ticks])
        ax1.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax1.set_ylabel("Depth ratio\n(log$_2$ spaced)")

        # ---- panel 2: haplotype fraction -------------------------------------
        hx, hf = _aggregate_hap(hap, calls, phaselets, offs, win)
        for f in (hf, 1 - hf):
            ax2.scatter(hx, f, s=5, c=COLOURS["points"], lw=0, alpha=0.7, rasterized=True, zorder=2)
        b = calls["b"].to_numpy(float)
        okb = np.isfinite(b)
        for f in (b, 1 - b):
            ax2.add_collection(LineCollection(
                [[(a0, v), (a1, v)] for a0, a1, v in zip(sx0[okb], sx1[okb], f[okb])],
                colors=COLOURS["clonal"], linewidths=2.0, zorder=4))
        ax2.set_ylim(0, 1)
        ax2.set_yticks([0, 0.25, 0.5, 0.75, 1])
        ax2.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax2.axhline(0.5, color="#BBBBBB", lw=0.5, zorder=1)
        ax2.set_ylabel("Haplotype fraction\n(b and 1 - b)")

        # ---- panel 3: allele-specific copy number ----------------------------
        vals_cn = []
        for _, row in calls.iterrows():
            if _is_total_only(row):
                vals_cn += [t for t, _ in _totals(row)]
            else:
                for st in _states(row):
                    vals_cn += [v for v in st[:2] if np.isfinite(v)]
        top = int(min(CN_CAP, max(3, np.ceil(max(vals_cn)) if vals_cn else 3)))
        ax3.set_ylim(-0.7, top + 1.5)
        ax3.set_yticks(range(0, top + 1))
        ax3.set_ylabel("Copy number")
        off = {"major": 0.12, "minor": -0.12}
        any_clip = False
        n_total_only = 0
        for i, row in calls.iterrows():
            a0, a1 = sx0[i], sx1[i]
            states = _states(row)
            if _is_total_only(row):
                n_total_only += 1
                for tot, fr in _totals(row):
                    y = min(tot, top + 0.6)
                    ax3.plot([a0, a1], [y, y], color=COLOURS["total"], lw=0.8 + 2.7 * fr,
                             alpha=0.4 + 0.6 * fr, solid_capstyle="butt", zorder=3)
                    if tot > top:
                        any_clip = True
                        ax3.plot([(a0 + a1) / 2], [top + 1.0], marker="^", ms=6, color=COLOURS["total"], ls="")
                continue
            for hname, k in (("major", 0), ("minor", 1)):
                vals = {}
                for st in states:
                    v, fr = st[k], st[2]
                    if np.isfinite(v) and np.isfinite(fr):
                        vals[v] = vals.get(v, 0.0) + fr
                for v, fr in vals.items():
                    y = min(v, top + 0.6) + off[hname]
                    lw = 0.8 + 2.7 * fr
                    ax3.plot([a0, a1], [y, y], color=COLOURS[hname], lw=lw, alpha=0.4 + 0.6 * fr,
                             solid_capstyle="butt", zorder=3)
                    if v > top:
                        any_clip = True
                        ax3.plot([(a0 + a1) / 2], [top + 1.15 + off[hname]], marker="^", ms=5,
                                 color=COLOURS[hname], ls="", clip_on=False, zorder=4)
        # solid strip marking subclonal segments (legible even when shading is faint)
        for a0, a1 in zip(sx0[sub_mask], sx1[sub_mask]):
            ax3.plot([a0, a1], [-0.58, -0.58], color=COLOURS["subclonal"], lw=3, solid_capstyle="butt", zorder=2)
        # copy-number gridlines
        for y in range(0, top + 1):
            ax3.axhline(y, color="#DDDDDD", lw=0.4, zorder=0.6)
        if any_clip:
            ax3.axhline(top + 0.5, color="#999999", lw=0.5, ls=(0, (2, 2)), zorder=1)

        # ---- header -----------------------------------------------------------
        seglen = (calls["end"] - calls["start"]).to_numpy(float)
        fsub = float(seglen[sub_mask].sum() / seglen.sum()) if seglen.sum() > 0 else 0.0
        head = (f"purity {_fmt(purity)}   ploidy {_fmt(ploidy)}   {len(calls)} segments   "
                f"{100 * fsub:.0f}% of the genome subclonal")
        fig.text(0.06, 0.968, title if title else "Copy number profile", fontsize=14,
                 fontweight="bold", va="center", ha="left")
        fig.text(0.06, 0.935, head, fontsize=11, va="center", ha="left", color="#333333")
        handles = [
            Line2D([], [], marker="o", ls="", ms=4, color=COLOURS["points"], label="window (about 300 kb)"),
            Line2D([], [], color=COLOURS["clonal"], lw=2, label="segment value (r, b, 1 - b)"),
            Line2D([], [], color=COLOURS["major"], lw=3, label="major copy number"),
            Line2D([], [], color=COLOURS["minor"], lw=3, label="minor copy number"),
        ]
        if n_total_only:
            handles.append(Line2D([], [], color=COLOURS["total"], lw=3, label="total copy number (alleles unknown)"))
        handles.append(Patch(facecolor=COLOURS["subclonal"], alpha=0.35, lw=0,
                             label="subclonal segment (line width = cell fraction)"))
        handles.append(Line2D([], [], marker="^", ls="", ms=6, color="#222222", label="value beyond axis"))
        fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.995, 0.995), ncol=4,
                   columnspacing=1.2, handlelength=1.6, handletextpad=0.5, labelspacing=0.4)
        _save(fig, path)
    return fig


# --------------------------------------------------------------------------- #
# plot_sunrise
# --------------------------------------------------------------------------- #
def plot_sunrise(distance, rho_axis, psi_axis, solutions, path=None) -> Figure:
    """Purity/ploidy search surface with the candidate solutions marked."""
    D = np.asarray(distance, float)
    rho_axis = np.asarray(rho_axis, float)
    psi_axis = np.asarray(psi_axis, float)
    with _style(10):
        fig = _new_figure((7, 6))
        ax = fig.add_axes([0.11, 0.22, 0.70, 0.70])
        cax = fig.add_axes([0.84, 0.22, 0.025, 0.70])
        finite = D[np.isfinite(D)]
        pos = finite[finite > 0]
        vmin = float(pos.min()) if pos.size else 1e-3
        vmax = float(np.percentile(pos, 90)) if pos.size else 1.0
        if vmax <= vmin:
            vmax = vmin * 10
        D = np.where(D > 0, D, vmin)   # log colour scale: exact zeros shown at the floor
        dr = np.diff(rho_axis).mean() if len(rho_axis) > 1 else 0.01
        dp = np.diff(psi_axis).mean() if len(psi_axis) > 1 else 0.02
        cmap = mpl.colormaps["viridis"].with_extremes(bad="#DDDDDD")
        im = ax.imshow(np.ma.masked_invalid(D), origin="lower", aspect="auto", cmap=cmap,
                       norm=mpl.colors.LogNorm(vmin=vmin, vmax=vmax), interpolation="nearest", rasterized=True,
                       extent=[rho_axis[0] - dr / 2, rho_axis[-1] + dr / 2,
                               psi_axis[0] - dp / 2, psi_axis[-1] + dp / 2])
        cb = fig.colorbar(im, cax=cax, extend="max" if (finite > vmax).any() else "neither")
        cb.ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        cb.ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        cb.set_label("Distance to integer copy numbers\n(log scale; lower = better fit)")
        cb.outline.set_linewidth(0.5)
        ax.set_xlabel("Purity")
        ax.set_ylabel("Ploidy scale parameter $\\psi$\n(average copy number of the sample)")
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)

        sol = solutions if solutions is not None else pd.DataFrame()
        if len(sol):
            sol = sol.sort_values("rank")
            others = sol[sol["rank"] > 1].head(9)
            best = sol[sol["rank"] == 1].head(1)
            ax.scatter(others["purity"], others["psi"], s=48, c="white", edgecolors="#222222",
                       linewidths=0.9, zorder=4)
            for _, s in others.iterrows():
                ax.annotate(f"{int(s['rank'])}", (s["purity"], s["psi"]), xytext=(-9, 4) if s["purity"] > 0.9 else (5, 4),
                            textcoords="offset points", fontsize=8, color="white",
                            fontweight="bold", zorder=5,
                            path_effects=[mpl.patheffects.withStroke(linewidth=1.8, foreground="#222222")])
            if len(best):
                s = best.iloc[0]
                ax.scatter([s["purity"]], [s["psi"]], s=170, marker="*", c=COLOURS["best"],
                           edgecolors="#222222", linewidths=1.0, zorder=6)
                right = (s["purity"] - rho_axis[0]) < 0.5 * (rho_axis[-1] - rho_axis[0])
                ax.annotate(f"1: purity {_fmt(s['purity'])}, ploidy {_fmt(s['ploidy'])}",
                            (s["purity"], s["psi"]),
                            xytext=(12 if right else -12, 12), textcoords="offset points",
                            ha="left" if right else "right", va="bottom", fontsize=9, zorder=7,
                            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#222222", lw=0.6))
        ax.set_xlim(rho_axis[0] - dr / 2, rho_axis[-1] + dr / 2 + 0.035 * (rho_axis[-1] - rho_axis[0]))
        ax.set_ylim(psi_axis[0] - dp / 2, psi_axis[-1] + dp / 2)
        handles = [Line2D([], [], marker="*", ls="", ms=12, mfc=COLOURS["best"], mec="#222222",
                          label="best solution (rank 1)"),
                   Line2D([], [], marker="o", ls="", ms=7, mfc="white", mec="#222222",
                          label="alternative solutions (numbered by rank)")]
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1,
                  handletextpad=0.4, labelspacing=0.3)
        _save(fig, path)
    return fig


# --------------------------------------------------------------------------- #
# plot_lattice
# --------------------------------------------------------------------------- #
def plot_lattice(calls, rho, psi, path=None) -> Figure:
    """Phased segments in (depth ratio, major haplotype fraction) over the integer lattice.

    The depth axis ends LATTICE_R_PERCENTILE of the way through the phased segments'
    depth ratios (plus a margin): one extreme segment (a ratio of 164 on real data)
    otherwise squeezes all others into one column. Segments beyond the axis are counted
    in the plot.
    """
    calls = calls.reset_index(drop=True)
    have_model = rho is not None and np.isfinite(rho) and psi is not None and np.isfinite(psi)
    with _style(10):
        fig = _new_figure((7, 6))
        ax = fig.add_axes([0.12, 0.24, 0.84, 0.68])
        r = calls["r"].to_numpy(float)
        b = calls["b"].to_numpy(float)
        ok = np.isfinite(r) & np.isfinite(b)
        d = calls[ok]
        n_unphased = int((~ok).sum())
        sub = (d["call"].astype(str) == "subclonal").to_numpy()
        nb = d["n_bins"].to_numpy(float)
        nmax = max(nb.max(), 1.0) if len(nb) else 1.0
        kscale = 500.0 / nmax          # marker area (pt^2) per bin
        sizes = np.maximum(kscale * nb, 5.0)

        if len(d):
            xmin = float(d["r"].min())
            # "lower": an observed ratio, so that with fewer than 200 segments one outlier
            # cannot pull the cut most of the way towards itself (linear interpolation)
            xmax = float(np.percentile(d["r"].to_numpy(float), LATTICE_R_PERCENTILE, method="lower"))
        else:
            xmin, xmax = 0.5, 1.5
        span = max(xmax - xmin, 0.2)
        xlim = (max(0.0, xmin - 0.12 * span), xmax + 0.12 * span)
        n_beyond = int((d["r"].to_numpy(float) > xlim[1]).sum())
        ylim = (0.47, 1.02)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)

        if have_model:
            tmax = 14
            nodes = [(a, c) for t in range(0, tmax + 1) for a in range(t, -1, -1)
                     for c in [t - a] if a >= c]
            nr = np.array([float(total_ratio(a + c, rho, psi)) for a, c in nodes])
            nbv = np.array([float(major_fraction(a, c, rho)) for a, c in nodes])
            inside = (nr >= xlim[0]) & (nr <= xlim[1])
            # subclonal connecting lines (exact mixture path between the two states)
            tau = np.linspace(0, 1, 40)
            for _, row in d[sub].iterrows():
                m1, n1, m2, n2 = (row.get("n_maj1"), row.get("n_min1"), row.get("n_maj2"), row.get("n_min2"))
                if not np.all(np.isfinite([m1, n1, m2, n2])):
                    continue
                mm = tau * m1 + (1 - tau) * m2
                nn = tau * n1 + (1 - tau) * n2
                ax.plot(total_ratio(mm + nn, rho, psi), major_fraction(mm, nn, rho),
                        color=COLOURS["subclonal"], lw=0.7, alpha=0.8, zorder=2, clip_on=True)
            ax.scatter(nr[inside], nbv[inside], s=14, marker="s", facecolors="white",
                       edgecolors="#666666", linewidths=0.7, zorder=3)
            # greedy label declutter in inches
            lab_w, lab_h = 0.34, 0.15
            placed = []
            order = sorted(range(len(nodes)), key=lambda i: (sum(nodes[i]), -nodes[i][0]))
            for i in order:
                a, c = nodes[i]
                if not inside[i] or a + c > 8 or not (ylim[0] <= nbv[i] <= ylim[1]):
                    continue
                px, py = ax.transData.transform((nr[i], nbv[i])) / fig.dpi
                box = (px + 0.05, py + 0.02, px + 0.05 + lab_w, py + 0.02 + lab_h)
                if any(not (box[2] < p[0] or box[0] > p[2] or box[3] < p[1] or box[1] > p[3]) for p in placed):
                    continue
                if box[2] * fig.dpi > ax.get_window_extent().x1 or box[3] * fig.dpi > ax.get_window_extent().y1:
                    continue
                placed.append(box)
                ax.annotate(f"{a}+{c}", (nr[i], nbv[i]), xytext=(4, 2), textcoords="offset points",
                            fontsize=8, color="#444444", zorder=8,
                            path_effects=[mpl.patheffects.withStroke(linewidth=2.2, foreground="white")])

        ax.scatter(d["r"][~sub], d["b"][~sub], s=sizes[~sub], c=COLOURS["clonal"], alpha=0.8,
                   edgecolors="white", linewidths=0.5, zorder=5)
        ax.scatter(d["r"][sub], d["b"][sub], s=sizes[sub], c=COLOURS["subclonal"], alpha=0.9,
                   edgecolors="white", linewidths=0.5, zorder=6)
        ax.axhline(0.5, color="#CCCCCC", lw=0.5, zorder=0)

        ax.set_xlabel("Depth ratio $r$ (relative to the sample average)")
        ax.set_ylabel("Major haplotype fraction $b$")
        if have_model:
            ttl = (f"{len(d)} phased segments at purity {_fmt(rho)}, ploidy scale $\\psi$ {_fmt(psi)}")
        else:
            ttl = f"{len(d)} phased segments (no purity/ploidy model)"
        ax.set_title(ttl, fontsize=10)

        handles = [Line2D([], [], marker="o", ls="", ms=7, color=COLOURS["clonal"], label="clonal segment"),
                   Line2D([], [], marker="o", ls="", ms=7, color=COLOURS["subclonal"], label="subclonal segment")]
        if have_model:
            handles.append(Line2D([], [], marker="s", ls="", ms=5, mfc="white", mec="#666666",
                                  label="integer state (major+minor)"))
            handles.append(Line2D([], [], color=COLOURS["subclonal"], lw=1,
                                  label="mix of the two called states"))
        leg1 = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.02, -0.13), ncol=1,
                         handletextpad=0.4, labelspacing=0.4, borderaxespad=0)
        ax.add_artist(leg1)
        # point-size key (area proportional to unmasked bins)
        refs = [v for v in (100, 1000, 10000, 100000) if v <= nmax * 1.001][-3:]
        if refs:
            sh = [Line2D([], [], marker="o", ls="", color="#BBBBBB",
                         ms=float(np.sqrt(max(kscale * v, 5.0))),
                         label=(f"{v // 1000}k" if v >= 1000 else f"{v}")) for v in refs]
            ax.legend(handles=sh, title="Unmasked bins", loc="upper right", bbox_to_anchor=(1.0, -0.13),
                      ncol=len(sh), columnspacing=1.0, handletextpad=0.2, borderaxespad=0,
                      title_fontsize=9, alignment="right")
        notes = []
        if n_beyond:
            notes.append(f"{n_beyond} segment{'s' if n_beyond != 1 else ''} beyond depth ratio "
                         f"{xlim[1]:.2f} not shown")
        if n_unphased:
            notes.append(f"{n_unphased} unphased segment{'s' if n_unphased != 1 else ''} not shown")
        if notes:
            ax.text(0.995, 0.015, "\n".join(notes), transform=ax.transAxes,
                    ha="right", va="bottom", fontsize=8, color="#555555")
        _save(fig, path)
    return fig
