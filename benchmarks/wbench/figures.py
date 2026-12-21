"""Figures for docs/VALIDATION.md, drawn from the TSVs with plain matplotlib.

Style: page width 7.2 in, three font sizes (9 / 8 / 7 pt), open frames, colour-blind
safe palette (Okabe-Ito), every categorical series also told apart by marker or by its
place on a labelled axis, every rate drawn with its Wilson 95% interval.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .summarise import _bool, load, wilson  # noqa: E402

PAGE_W = 7.2
OKABE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#000000", "#F0E442"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]
TYPE_LABEL = {"gain": "gain 1+1 to 2+1", "loss": "loss 1+1 to 1+0", "cnloh": "CN-LOH 1+1 to 2+0",
              "gain_imb": "gain 2+1 to 3+1"}


def _style():
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "axes.titleweight": "normal", "axes.titlelocation": "left", "savefig.dpi": 300,
        "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans",
    })


CHECK = None
"""Optional callable(fig, path) run after saving (used during development to run the
figure-style layout check); None in normal runs."""


def _save(fig, path):
    fig.savefig(path)
    if CHECK is not None:
        CHECK(fig, str(path))
    plt.close(fig)


def _letter(ax, s):
    ax.text(-0.16, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def _rate_err(k, n):
    p = k / n if n else np.nan
    lo, hi = wilson(k, n)
    return p, p - lo, hi - p


# --------------------------------------------------------------------------- #
def fig_v2(d, out: Path):
    df = d["v2"].copy()
    df["fit_ok"] = _bool(df.fit_ok)
    fig, axs = plt.subplots(1, 2, figsize=(PAGE_W, 3.0), gridspec_kw=dict(wspace=0.35))
    ax = axs[0]
    if "true_frac_odd" in df:
        df.loc[(df.fit_class == "halved") & (df.true_frac_odd < 0.05), "fit_class"] = "halved_unidentifiable"
    classes = ["ok", "ploidy_ok_purity_off", "doubled", "halved", "halved_unidentifiable", "tripled", "x1.5",
               "other", "nonaberrant"]
    names = {"ok": "correct", "ploidy_ok_purity_off": "purity off", "doubled": "ploidy x2",
             "halved": "ploidy x0.5", "halved_unidentifiable": "x0.5, no odd states in truth",
             "tripled": "ploidy x3", "x1.5": "ploidy x1.5", "other": "other", "nonaberrant": "nonaberrant"}
    hi = max(6.5, float(np.nanmax(df.ploidy_hat)) + 0.4, float(np.nanmax(df.true_ploidy)) + 0.4)
    lim = [1.0, hi]
    ax.plot(lim, lim, color="#999999", lw=0.8, zorder=0)
    ax.plot(lim, [2 * x for x in lim], color="#999999", lw=0.8, ls="--", zorder=0)
    ax.plot(lim, [x / 2 for x in lim], color="#999999", lw=0.8, ls=":", zorder=0)
    ax.plot(lim, [3 * x for x in lim], color="#999999", lw=0.8, ls="-.", zorder=0)
    MK = ["o", "s", "^", "v", "<", "D", "P", "X", "*"]
    COL = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#000000", "#999933", "#882255"]
    for i, c in enumerate(classes):
        g = df[df.fit_class == c]
        if len(g):
            ax.scatter(g.true_ploidy, g.ploidy_hat, s=16, marker=MK[i], color=COL[i],
                       label=f"{names[c]} ({len(g)})", alpha=0.85, linewidths=0)
    ax.set_xlim(min(1.2, float(df.true_ploidy.min()) - 0.2), float(df.true_ploidy.max()) + 0.4)
    ax.set_ylim(min(1.0, float(np.nanmin(df.ploidy_hat)) - 0.3), hi)
    ax.set_xlabel("true ploidy")
    ax.set_ylabel("fitted ploidy (rank 1)")
    ax.set_title("Fitted vs true ploidy (lines x1, x2, x3, x0.5)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=7, handletextpad=0.2)
    _letter(ax, "a")
    ax = axs[1]
    depths = sorted(df.depth.unique())
    pur = sorted(df.purity.unique())
    for j, dep in enumerate(depths):
        ys, el, eh = [], [], []
        for p in pur:
            g = df[(df.depth == dep) & (df.purity == p)]
            y, l, h = _rate_err(int(g.fit_ok.sum()), len(g))
            ys.append(y), el.append(l), eh.append(h)
        x = np.arange(len(pur)) + (j - (len(depths) - 1) / 2) * 0.15
        ax.errorbar(x, ys, yerr=[el, eh], fmt=MARKERS[j], color=OKABE[j], ms=4, lw=0.8, capsize=0,
                    label=f"{dep:g}x")
    ax.set_xticks(np.arange(len(pur)), [f"{p:g}" for p in pur])
    ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel("true purity")
    ax.set_ylabel("rank-1 solution correct")
    n_per = int(len(df) / max(len(pur) * len(depths), 1))
    ax.set_title(f"Rank-1 correct (n={n_per} per point)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, title="depth", fontsize=7,
              title_fontsize=7)
    _letter(ax, "b")
    p = out / "v2_purity_ploidy.png"
    _save(fig, p)
    return p


def _heat(ax, M, K, N, xt, yt, title, show_y=True):
    im = ax.imshow(M, vmin=0, vmax=1, cmap="viridis", aspect="auto", origin="lower")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if N[i, j] == 0:
                continue
            ax.text(j, i, f"{int(K[i, j])}/{int(N[i, j])}", ha="center", va="center", fontsize=6.5,
                    color="white" if M[i, j] < 0.6 else "black")
    ax.set_xticks(range(len(xt)), xt)
    ax.set_yticks(range(len(yt)), yt if show_y else [""] * len(yt))
    ax.set_title(title, fontsize=8)
    ax.tick_params(length=2)
    return im


def fig_v3(d, out: Path, pre: str = ""):
    ev = d["v3_events"]
    types = [t for t in TYPE_LABEL if t in set(ev.type)]
    depths = sorted(ev.depth.unique())
    ccfs = sorted(ev.ccf.unique())
    lens = sorted(ev.length_mb.unique())
    fig, axs = plt.subplots(len(depths), len(types), figsize=(PAGE_W, 1.9 * len(depths) + 0.5), squeeze=False,
                            gridspec_kw=dict(wspace=0.08, hspace=0.45))
    for i, dep in enumerate(depths):
        for j, t in enumerate(types):
            g = ev[(ev.depth == dep) & (ev.type == t)]
            M = np.full((len(ccfs), len(lens)), np.nan)
            K = np.zeros_like(M)
            N = np.zeros_like(M)
            for a, c in enumerate(ccfs):
                for b, L in enumerate(lens):
                    gg = g[(g.ccf == c) & (g.length_mb == L)]
                    N[a, b] = len(gg)
                    K[a, b] = _bool(gg[pre + "detected"]).sum()
                    M[a, b] = K[a, b] / N[a, b] if len(gg) else np.nan
            ax = axs[i, j]
            im = _heat(ax, M, K, N, [f"{L:g}" for L in lens], [f"{c:g}" for c in ccfs],
                       TYPE_LABEL[t] if i == 0 else "", show_y=(j == 0))
            if j == 0:
                ax.set_ylabel(f"{dep:g}x: CCF")
            if i == len(depths) - 1:
                ax.set_xlabel("length (Mb)")
    cb = fig.colorbar(im, ax=axs, shrink=0.8, pad=0.015)
    cb.set_label("detection rate (subclonal call over >= 50% of event)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    which = "true purity and ploidy supplied" if pre else "purity and ploidy fitted"
    fig.suptitle(f"Subclonal detection, {which}; purities pooled", x=0.06, ha="left", fontsize=9,
                 y=1.0 + 0.1 / len(depths))
    p = out / f"v3_detection{'_oracle' if pre else ''}.png"
    _save(fig, p)
    return p


def fig_v3_fraction(d, out: Path):
    ev = d["v3_events"]
    pre = "or_"  # true purity/ploidy supplied: the caller's own calibration
    ev = ev[(ev[pre + "state_class"] == "exact") & _bool(ev[pre + "detected"])].copy()
    ev = ev.assign(covered=ev[pre + "covered"], frac_hat=ev[pre + "frac_hat"], frac_lo=ev[pre + "frac_lo"],
                   frac_hi=ev[pre + "frac_hi"])
    types = [t for t in TYPE_LABEL if t in set(ev.type)]
    fig, axs = plt.subplots(1, len(types), figsize=(PAGE_W, 2.4), sharey=True, squeeze=False,
                            gridspec_kw=dict(wspace=0.06))
    rng = np.random.default_rng(0)
    for j, t in enumerate(types):
        ax = axs[0, j]
        g = ev[ev.type == t]
        ax.plot([0, 0.8], [0, 0.8], color="#999999", lw=0.8, zorder=0)
        cov = _bool(g.covered)
        x = g.ccf + rng.uniform(-0.02, 0.02, len(g))
        for flag, col, mk, lab in ((True, OKABE[0], "o", "95% interval covers true CCF"),
                                   (False, OKABE[5], "x", "95% interval misses true CCF")):
            s = cov == flag
            ax.errorbar(x[s], g.frac_hat[s], yerr=[g.frac_hat[s] - g.frac_lo[s], g.frac_hi[s] - g.frac_hat[s]],
                        fmt=mk, ms=2.5, lw=0.4, color=col, alpha=0.6, label=lab)
        ax.set_xlim(0, 0.8)
        ax.set_xticks([0, 0.2, 0.4, 0.6])
        ax.set_ylim(0, 1.0)
        ax.set_title(f"{TYPE_LABEL[t]}\ncovered {int(cov.sum())} of {len(g)}", fontsize=8)
        ax.set_xlabel("true CCF")
        if j == 0:
            ax.set_ylabel("reported fraction")
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=7)
    fig.suptitle("Reported fraction with 95% interval; detected events with the exact state pair, "
                 "true purity/ploidy supplied", x=0.06, ha="left", fontsize=9, y=1.12)
    p = out / "v3_fraction.png"
    _save(fig, p)
    return p


def fig_v4(d, out: Path):
    ev = d["v4_events"]
    n50s = sorted(ev.n50.unique())
    ccfs = sorted(ev.ccf.unique())
    fig, axs = plt.subplots(1, 3, figsize=(PAGE_W, 2.6), gridspec_kw=dict(wspace=0.38))
    xt = np.log10(n50s)
    lab_x = [f"{n / 1e3:g}" if n < 1e6 else f"{n / 1e6:g}M" for n in n50s]
    for a, t in enumerate(("gain", "cnloh")):
        ax = axs[a]
        for k, c in enumerate(ccfs):
            g = ev[(ev.type == t) & (ev.ccf == c)]
            vals = [_rate_err(int(_bool(g[g.n50 == n].or_detected).sum()), int((g.n50 == n).sum())) for n in n50s]
            x = xt + (k - (len(ccfs) - 1) / 2) * 0.04
            ax.errorbar(x, [v[0] for v in vals], yerr=[[v[1] for v in vals], [v[2] for v in vals]],
                        fmt="-" + MARKERS[k], color=OKABE[k], ms=4, lw=0.8, label=f"CCF {c:g}")
        ax.set_ylim(-0.04, 1.04)
        ax.set_xticks(xt, lab_x)
        ax.set_xlabel("phaselet N50 (kb)")
        ax.set_title("gain 1+1 to 2+1" if t == "gain" else "CN-LOH 1+1 to 2+0")
        _letter(ax, "ab"[a])
    axs[0].set_ylabel("detection rate")
    axs[1].legend(loc="lower right", fontsize=7)
    ax = axs[2]
    k = 0
    for t in ("gain", "cnloh"):
        for c in ccfs:
            g = ev[(ev.type == t) & (ev.ccf == c)]
            ws = []
            for n in n50s:
                ex = g[(g.n50 == n) & (g.or_state_class == "exact") & _bool(g.or_detected)]
                ws.append(float(ex.or_frac_width.median()) if len(ex) else np.nan)
            ax.plot(xt, ws, ("-" if t == "gain" else "--") + MARKERS[k % len(ccfs)], color=OKABE[k % len(ccfs)],
                    ms=3.5, lw=0.8, label=f"{'gain' if t == 'gain' else 'CN-LOH'} {c:g}")
            k += 1
    ax.set_xticks(xt, lab_x)
    ax.set_xlabel("phaselet N50 (kb)")
    ax.set_ylabel("median 95% interval width")
    ax.set_title("Fraction interval width")
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, handlelength=1.6)
    _letter(ax, "c")
    n_cell = int(len(ev) / max(len(n50s) * len(ccfs) * 2, 1))
    fig.suptitle(f"Phasing ablation: 20 Mb events, purity 0.7, 30x, true purity/ploidy supplied (n={n_cell} per point)",
                 x=0.06, ha="left", fontsize=9, y=1.06)
    p = out / "v4_phasing.png"
    _save(fig, p)
    return p


SHORT_V6 = {"baseline": "baseline", "switch_x10": "switch errors x10", "fixed_x3": "fixed-pattern noise x3",
            "wave_x3": "depth wave x3", "wave_x5": "depth wave x5", "overdisp": "extra depth noise",
            "depth10": "depth 10x", "tag2pct": "tag error 2%"}


def fig_v6(d, out: Path):
    from .experiments import V6_CONDITIONS
    ev, gen = d["v6_events"], d["v6_genomes"]
    conds = list(V6_CONDITIONS)
    fig, axs = plt.subplots(1, 2, figsize=(PAGE_W, 2.8), sharey=True, gridspec_kw=dict(wspace=0.08))
    y = np.arange(len(conds))[::-1]
    for k, (pre, lab) in enumerate((("", "purity/ploidy fitted"), ("or_", "true purity/ploidy"))):
        vals = [_rate_err(int(_bool(ev[ev.condition == c][pre + "detected"]).sum()), int((ev.condition == c).sum()))
                for c in conds]
        axs[0].errorbar([v[0] for v in vals], y + (k - 0.5) * 0.2, xerr=[[v[1] for v in vals], [v[2] for v in vals]],
                        fmt=MARKERS[k], color=OKABE[k], ms=4, lw=0.8, label=lab)
    axs[0].set_yticks(y, [SHORT_V6.get(c, c) for c in conds])
    axs[0].set_xlim(-0.04, 1.04)
    axs[0].set_xlabel("detection rate, 20 Mb events")
    axs[0].legend(loc="lower left", fontsize=7)
    axs[0].set_title("Sensitivity (CCF 0.2 and 0.3)")
    mb = [gen[(gen.condition == c) & (gen.design == "clonal")].mb_subclonal.sum() for c in conds]
    ng = [int(((gen.condition == c) & (gen.design == "clonal")).sum()) for c in conds]
    axs[1].barh(y, mb, color=OKABE[5], height=0.5)
    pad = max(max(mb), 1) * 0.02
    for yy, m in zip(y, mb):
        axs[1].text(m + pad, yy, f"{m:.0f}", va="center", fontsize=7)
    axs[1].set_xlabel(f"Mb subclonal, clonal genomes (n={ng[0]})")
    axs[1].set_title("False subclonal calls")
    axs[1].set_xlim(0, max(max(mb) * 1.25, 1))
    _letter(axs[0], "a")
    _letter(axs[1], "b")
    p = out / "v6_robustness.png"
    _save(fig, p)
    return p


def fig_v8(d, out: Path):
    from .experiments import V8_VARIANTS
    h = d["v8_homdels"]
    sizes = sorted(h.size_kb.unique())
    purs = sorted(h.purity.unique())
    fig, axs = plt.subplots(2, len(purs), figsize=(PAGE_W, 4.2), sharex=True, sharey=True, squeeze=False,
                            gridspec_kw=dict(wspace=0.08, hspace=0.35))
    labels = {"default": "default (joint depth + haplotype)", "breakpoints": "true edges supplied",
              "baf_decides": "BAF-decides partition (emulation)"}
    for i, bg in enumerate(("1+1", "1+0")):
        for j, p in enumerate(purs):
            ax = axs[i, j]
            for k, var in enumerate(V8_VARIANTS):
                x = h[(h.variant == var) & (h.background == bg) & (h.purity == p)]
                vals = [_rate_err(int((x[x.size_kb == kb].outcome == "zero").sum()), int((x.size_kb == kb).sum()))
                        for kb in sizes]
                xs = np.log10(sizes) + (k - 1) * 0.03
                ax.errorbar(xs, [v[0] for v in vals], yerr=[[v[1] for v in vals], [v[2] for v in vals]],
                            fmt="-" + MARKERS[k], color=OKABE[k], ms=3.5, lw=0.8, label=labels[var])
            ax.set_ylim(-0.04, 1.04)
            ax.set_xticks(np.log10(sizes), [f"{kb:g}" if kb < 1000 else f"{kb / 1000:g}M" for kb in sizes])
            ax.set_title(f"{bg} background, purity {p:g}", fontsize=8)
            if j == 0:
                ax.set_ylabel("found as 0 copies")
            if i == 1:
                ax.set_xlabel("deletion size (kb)")
    h_, l_ = axs[0, 0].get_legend_handles_labels()
    fig.legend(h_, l_, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=7)
    n = int(len(h[(h.variant == "default") & (h.background == "1+1") & (h.purity == purs[0]) & (h.size_kb == sizes[0])]))
    fig.suptitle(f"Clonal homozygous deletions, 30x, fitted purity/ploidy; modes pooled (n={n} per point for "
                 "sizes up to 500 kb)", x=0.06, ha="left", fontsize=9, y=1.0)
    p_ = out / "v8_homdel.png"
    _save(fig, p_)
    return p_


def make_all(results: Path, figdir: Path) -> list[Path]:
    _style()
    d = load(results)
    figdir = Path(figdir)
    made = []
    jobs = [("v2", fig_v2, {}), ("v3_events", fig_v3, {}), ("v3_events", fig_v3, dict(pre="or_")),
            ("v3_events", fig_v3_fraction, {}), ("v4_events", fig_v4, {}), ("v6_events", fig_v6, {}),
            ("v8_homdels", fig_v8, {})]
    for need, fn, kw in jobs:
        if need in d:
            try:
                made.append(fn(d, figdir, **kw))
            except Exception as ex:  # noqa: BLE001
                print(f"figure {fn.__name__} failed: {ex!r}")
    return made
