"""Follow-up experiment behind the 0.2.0 defaults (clonal_rule = "min_deviation", seg_penalty = 0.5).

Designed subclonal events (single-copy gain or copy-neutral LOH at a chosen cell fraction, 10/20/40 Mb,
inside 30 Mb balanced flanks; purity 0.7, 30x) are simulated under three kinds of phasing and analysed with
several segmentation variants and three clonality rules, with the true purity/ploidy supplied. The module
holds the functions; the driver cells that set EVENTS / COMBOS / SEGVARS for each of the four experiments
and summarised them are described in README.md beside this file, with the resulting tables.
Note: written against wafel 0.1.0, whose defaults were clonal_rule "interval" and seg_penalty 1.0; the
"interval" rule is reproduced here by the default Config of that version, "min_dev" by a post-hoc filter.
"""
import os, sys, warnings
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # benchmarks/, for wbench
from dataclasses import replace
from wafel import simulate as sim, normalise as nz, segment as sg, fit, lik
from wafel.schema import Config
from wbench import designs, evaluate as ev, experiments as ex

PURITY, DEPTH, FLANK_MB = 0.7, 30.0, 30
EVENTS = [dict(type="gain", ccf=c, length_mb=L) for c in (0.05, 0.10, 0.15, 0.20) for L in (10, 20, 40)]
PHASING = {
    "reads_400kb":       dict(phaselet_n50=400_000,    switch_rate_per_mb=0.02),
    "scaffold_ideal":    dict(phaselet_n50=10_000_000, switch_rate_per_mb=0.02),
    "scaffold_10pc_err": dict(phaselet_n50=10_000_000, switch_rate_per_mb=0.25),
}
SEGVARS = {"joint_p1.0": ("joint", 1.0, False), "joint_p0.5": ("joint", 0.5, False), "baf_only": ("baf", 1.0, False),
           "depth_only": ("depth", 1.0, False), "joint_trueBP": ("joint", 1.0, True)}
COMBOS = [("reads_400kb", s) for s in SEGVARS] + [("scaffold_ideal", s) for s in ("joint_p1.0", "joint_p0.5", "baf_only")] \
         + [("scaffold_10pc_err", s) for s in ("joint_p1.0", "joint_p0.5")]

CLONAL_SEGVARS = ("joint_p1.0", "joint_p0.5")

def recompute_baf(segs, pieces, noise, cfg):
    out = segs.copy(); grp = {k: v for k, v in pieces.groupby("segment_id")}
    for i, row in out.iterrows():
        p = grp.get(row.segment_id)
        if not bool(row.phased) or p is None: continue
        a, n = lik.effective_counts(p.n_h1.values, (p.n_h1 + p.n_h2).values, noise["phi_b"])
        m = lik.baf_mle(a, n, noise["rho_bb"], cfg.eps_tag)
        out.loc[i, ["b", "se_b", "lrt_balanced", "p_balanced"]] = [m["b"], m["se"], m["lrt_balanced"], m["p_balanced"]]
    return out

def segment_variant(res, seg="joint", penalty=1.0, bps=None):
    cfg = replace(Config(), het_source="tumour", seg_penalty=penalty)
    bins = nz.normalise(res.bins, cfg=cfg); noise = nz.estimate_noise(bins, res.hap, cfg)
    nseg = dict(noise)
    if seg == "baf":   nseg["kappa"] = noise["kappa"] * 1e4
    if seg == "depth": nseg["phi_b"] = noise["phi_b"] * 1e4
    segs, pieces = sg.segment(bins, res.hap, cfg, noise=nseg, sex="XX", breakpoints=bps)
    if seg == "baf":   segs["se_r"] = lik.depth_se(segs["r"], segs["n_reads"], noise["kappa"], segs["n_reads_normal"])
    if seg == "depth": segs = recompute_baf(segs, pieces, noise, cfg)
    return segs, pieces, noise, cfg

def call_rules(segs, pieces, noise, cfg, rho, psi):
    out = {"interval": fit.call_subclones(segs, pieces, rho, psi, noise, cfg)[0]}
    c0 = fit.call_subclones(segs, pieces, rho, psi, noise, replace(cfg, margin_baf=0.0, margin_r=0.0))[0]
    out["no_margin"] = c0
    c1 = c0.copy()
    r_exp = lik.total_ratio(c1["n_tot1"].astype(float), rho, psi, c1["normal_cn"].astype(float))
    dr = (c1["r"] - r_exp).abs() / r_exp
    mf = lik.major_fraction(c1["n_maj1"].astype(float), c1["n_min1"].astype(float), rho)
    db = (c1["b"] - np.maximum(mf, 1 - mf)).abs()
    keep = ((db >= cfg.margin_baf) | (dr >= cfg.margin_r)).fillna(False)
    c1.loc[(c1["call"] == "subclonal") & ~keep, "call"] = "clonal"
    out["min_dev"] = c1
    return out

def _fp_mb(c, edf, anchors=("chr1", "chr2", "chr3")):
    sub = c[c["call"] == "subclonal"]
    anc = float((sub[sub.chrom.isin(anchors)].end - sub[sub.chrom.isin(anchors)].start).sum()) / 1e6
    fl = 0.0
    for _, e in edf.iterrows():
        s = sub[sub.chrom == e.chrom]
        tot = float((s.end - s.start).sum()); inside = float(np.clip(np.minimum(s.end, e.end) - np.maximum(s.start, e.start), 0, None).sum())
        fl += (tot - inside) / 1e6
    return anc, fl

def run_rep(rep):
    warnings.filterwarnings("ignore")
    g, prof, edf = designs.designed_genome(EVENTS, flank_mb=FLANK_MB)
    bps = pd.DataFrame(dict(chrom=np.repeat(edf.chrom.values, 2), pos=np.c_[edf.start.values, edf.end.values].ravel()))
    grid = pd.concat([pd.DataFrame(dict(chrom=r.chrom, pos=np.arange(500_000, int(r.length), 500_000))) for r in g.itertuples()], ignore_index=True)
    erows, grows = [], []
    for ph, kw in PHASING.items():
        res = sim.simulate(prof, g, purity=PURITY, depth=DEPTH, tumour_only=True, seed=5000 + rep, **kw)
        for ph2, sv in COMBOS:
            if ph2 != ph: continue
            seg, pen, usebp = SEGVARS[sv]
            segs, pieces, noise, cfg = segment_variant(res, seg, pen, (grid if usebp == "grid" else bps) if usebp else None)
            fr = fit.fit_and_call(segs, pieces, noise, cfg, purity=res.params["purity"], ploidy=res.params["ploidy"])
            for rule, c in call_rules(segs, pieces, noise, cfg, fr.rho, fr.psi).items():
                anc, fl = _fp_mb(c, edf)
                grows.append(dict(rep=rep, phasing=ph, segvar=sv, rule=rule, n_segments=len(c), fp_anchor_mb=anc, fp_flank_mb=fl,
                                  n50_obs=res.params.get("phaselet_n50", np.nan), genome_mb=float(g.length.sum()) / 1e6))
                for _, e in edf.iterrows():
                    m = ev.event_metrics(c, e, cfg)
                    erows.append(dict(rep=rep, phasing=ph, segvar=sv, rule=rule, ccf=e.ccf, length_mb=e.length_mb, detected=m["detected"],
                                      state=m["state_class"], edges=m["n_edges_found"], frac_hat=m["frac_hat"], covered=m["covered"],
                                      cov_subclonal=m["cov_subclonal"]))
    return erows, grows

def run_clonal(seed):
    warnings.filterwarnings("ignore")
    g, prof = ex._mini_clonal_profile(int(seed), False)
    rows = []
    for ph in ("reads_400kb", "scaffold_ideal"):
        res = sim.simulate(prof, g, purity=PURITY, depth=DEPTH, tumour_only=True, seed=int(seed), **PHASING[ph])
        for sv in CLONAL_SEGVARS:
            seg, pen, usebp = SEGVARS[sv]
            grid = pd.concat([pd.DataFrame(dict(chrom=r.chrom, pos=np.arange(500_000, int(r.length), 500_000))) for r in g.itertuples()], ignore_index=True)
            segs, pieces, noise, cfg = segment_variant(res, seg, pen, grid if usebp == "grid" else None)
            fr = fit.fit_and_call(segs, pieces, noise, cfg)
            ok = abs(fr.rho - res.params["purity"]) <= 0.05 and abs(fr.ploidy - res.params["ploidy"]) <= 0.2
            for rule, c in call_rules(segs, pieces, noise, cfg, fr.rho, fr.psi).items():
                sub = c[c["call"] == "subclonal"]
                rows.append(dict(seed=seed, phasing=ph, segvar=sv, rule=rule, fit_ok=ok, d_purity=fr.rho - res.params["purity"],
                                 n_segments=len(c), n_sub=len(sub), fp_mb=float((sub.end - sub.start).sum()) / 1e6,
                                 genome_mb=float(g.length.sum()) / 1e6))
    return rows
