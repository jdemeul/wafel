"""Run the wafel library chain on simulated data and score its output against the truth.

Every metric used in docs/VALIDATION.md is defined here, once.
"""
from __future__ import annotations

import time
from dataclasses import replace

import numpy as np
import pandas as pd

from wafel import fit, normalise as nz, segment as sg
from wafel.schema import Config

#: purity / ploidy tolerances for a fit to count as correct
TOL_RHO = 0.05
TOL_PLOIDY = 0.2
#: a called boundary is false if no true boundary lies within this distance (bp)
BP_TOL = 1_000_000
#: grid step for genome-fraction metrics (bp); equal to the default bin size
GRID_STEP = 10_000


# --------------------------------------------------------------------------- #
# running the chain
# --------------------------------------------------------------------------- #
def run_chain(res, cfg: Config, sex: str = "XX", seg_cache=None, covariates=None):
    """normalise -> estimate_noise -> segment -> fit_and_call. Returns a dict.

    ``seg_cache`` (dict) may carry (bins, noise, segs, pieces) from an earlier call on the
    same simulation, so that an oracle refit does not re-segment.
    """
    t0 = time.perf_counter()
    # As pipeline.py does: with a matched normal the phased hets come from the normal, so a
    # het desert is a germline run of homozygosity and not tumour LOH.
    cfg = replace(cfg, het_source="normal" if res.normal_bins is not None else "tumour")
    if seg_cache is None:
        # as pipeline.py does, including the covariate refit and the depth-wave estimate
        # of 0.3.0 (Config.covariate_refit, Config.systematic_allowance)
        from wafel import pipeline
        bins, noise, segs, pieces = pipeline.segment_tables(res.bins, res.hap, cfg,
                                                            normal_bins=res.normal_bins, sex=sex,
                                                            covariates=covariates)
    else:
        bins, noise, segs, pieces = seg_cache
    t1 = time.perf_counter()
    fr = fit.fit_and_call(segs, pieces, noise, cfg)
    t2 = time.perf_counter()
    return dict(bins=bins, noise=noise, segs=segs, pieces=pieces, fr=fr, cfg=cfg,
                t_segment=t1 - t0, t_fit=t2 - t1)


def run_oracle(chain: dict, params: dict, cfg: Config):
    """fit_and_call with the true purity and ploidy supplied (manual override)."""
    return fit.fit_and_call(chain["segs"], chain["pieces"], chain["noise"], chain.get("cfg", cfg),
                            purity=float(params["purity"]), ploidy=float(params["ploidy"]))


# --------------------------------------------------------------------------- #
# purity / ploidy
# --------------------------------------------------------------------------- #
def classify_fit(rho_hat, ploidy_hat, rho, ploidy, nonaberrant: bool) -> str:
    """Outcome class of a purity/ploidy fit.

    ok        |purity error| <= 0.05 and |ploidy error| <= 0.2
    ploidy_ok_purity_off   ploidy within 0.2, purity off by more than 0.05
    doubled   fitted ploidy within 10% of twice the truth (the WGD side of the
              50%-subclone versus whole-genome-doubling ambiguity)
    halved    fitted ploidy within 10% of half the truth (the subclonal side)
    tripled   fitted ploidy within 10% of three times the truth (subclones near 1/3 or
              2/3 read as clonal states of a tripled genome)
    x1.5      fitted ploidy within 10% of 1.5 times the truth
    other     anything else; nonaberrant: the caller declined to fit
    """
    if nonaberrant or not np.isfinite(rho_hat):
        return "nonaberrant"
    if abs(rho_hat - rho) <= TOL_RHO and abs(ploidy_hat - ploidy) <= TOL_PLOIDY:
        return "ok"
    if abs(ploidy_hat - ploidy) <= TOL_PLOIDY:
        return "ploidy_ok_purity_off"
    for name, f in (("doubled", 2.0), ("halved", 0.5), ("tripled", 3.0), ("x1.5", 1.5)):
        if abs(ploidy_hat / (f * ploidy) - 1.0) <= 0.10:
            return name
    return "other"


def _present(truth: pd.DataFrame) -> pd.DataFrame:
    """Truth rows with at least one germline copy (drops chrY of a female genome)."""
    if "germ_a" in truth:
        return truth[(truth["germ_a"] + truth["germ_b"]) > 0]
    return truth


def truth_descriptors(truth: pd.DataFrame, cfg: Config) -> dict:
    """Length-weighted properties of the simulated truth (non-gap sequence).

    true_frac_homdel   clonal total copy number 0 (ASCAT rejects solutions above
                       cfg.max_homdel_frac = 2%, so such a truth cannot be accepted)
    true_frac_odd      clonal states with an odd copy number on either allele (the
                       quantity behind cfg.min_odd_frac)
    true_frac_subclonal  rows with two states
    Chromosomes absent from the germline (chrY in a female) are left out.
    """
    truth = _present(truth)
    L = (truth["end"] - truth["start"]).to_numpy(float)
    clonal = _is_clonal_truth(truth)
    maj = truth["n_maj1"].to_numpy(float)
    mnr = truth["n_min1"].to_numpy(float)
    hd = clonal & (maj + mnr == 0)
    odd = clonal & ((np.mod(maj, 2) == 1) | (np.mod(mnr, 2) == 1))
    tot = L.sum()
    out = dict(true_frac_homdel=float(L[hd].sum() / tot), true_frac_odd=float(L[odd].sum() / tot),
               true_frac_subclonal=float(L[~clonal].sum() / tot))
    out["truth_violates_homdel"] = bool(out["true_frac_homdel"] > cfg.max_homdel_frac)
    return out


def fit_metrics(fr, params: dict) -> dict:
    rho, ploidy = float(params["purity"]), float(params["ploidy"])
    nonab = "nonaberrant" in fr.flags
    sols = fr.solutions
    truth_rank = np.nan
    for r in sols.itertuples():
        if np.isfinite(r.purity) and abs(r.purity - rho) <= TOL_RHO and abs(r.ploidy - ploidy) <= TOL_PLOIDY:
            truth_rank = int(r.rank)
            break
    rho_hat = float(fr.rho) if fr.rho is not None else np.nan
    return dict(
        true_purity=rho, true_ploidy=ploidy, purity_hat=rho_hat, ploidy_hat=float(fr.ploidy),
        d_purity=rho_hat - rho, d_ploidy=float(fr.ploidy) - ploidy,
        fit_ok=bool(np.isfinite(rho_hat) and abs(rho_hat - rho) <= TOL_RHO
                    and abs(fr.ploidy - ploidy) <= TOL_PLOIDY),
        fit_class=classify_fit(rho_hat, float(fr.ploidy), rho, ploidy, nonab),
        truth_rank=truth_rank, n_solutions=len(sols), nonaberrant=nonab,
        fit_flags=";".join(fr.flags),
        rank1_flags=str(sols["flags"].iloc[0]) if len(sols) else "",
        wgd_called=bool(sols["wgd"].iloc[0]) if len(sols) and "wgd" in sols else False,
    )


# --------------------------------------------------------------------------- #
# genome-wide comparison on a fixed grid
# --------------------------------------------------------------------------- #
def _lookup(points: np.ndarray, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    """Index of the interval containing each point, -1 if none (intervals sorted, disjoint)."""
    k = np.searchsorted(starts, points, side="right") - 1
    ok = (k >= 0) & (points < ends[np.maximum(k, 0)])
    return np.where(ok, k, -1)


def _is_clonal_truth(t: pd.DataFrame) -> np.ndarray:
    return ~(t["frac2"].fillna(0.0).to_numpy(float) > 0)


def truth_boundaries(truth: pd.DataFrame) -> dict[str, np.ndarray]:
    """Positions where the haplotype-specific state changes between contiguous truth rows."""
    out = {}
    keys = ["cn_a1", "cn_b1", "frac1", "cn_a2", "cn_b2", "frac2"]
    for chrom, t in truth.groupby("chrom", sort=False):
        t = t.sort_values("start")
        v = t[keys].fillna(-1).to_numpy(float)
        contig = t["start"].to_numpy()[1:] == t["end"].to_numpy()[:-1]
        diff = np.any(v[1:] != v[:-1], axis=1)
        out[chrom] = t["end"].to_numpy()[:-1][contig & diff].astype(float)
    return out


def called_boundaries(calls: pd.DataFrame, max_gap: int) -> dict[str, np.ndarray]:
    """Boundaries between adjacent called segments not separated by a gap > max_gap."""
    out = {}
    for chrom, c in calls.groupby("chrom", sort=False):
        c = c.sort_values("start")
        e = c["end"].to_numpy()[:-1]
        s = c["start"].to_numpy()[1:]
        keep = (s - e) <= max_gap
        out[chrom] = ((e + s) / 2.0)[keep]
    return out


def _desert_edges(calls: pd.DataFrame, max_gap: int) -> dict[str, np.ndarray]:
    """For each called boundary (same order as ``called_boundaries``): is it the edge of a
    het-desert segment? Those are forced boundaries around runs without haplotagged
    molecules (simulated germline ROH, or tumour-only LOH), not copy-number breakpoints."""
    out = {}
    for chrom, c in calls.groupby("chrom", sort=False):
        c = c.sort_values("start")
        e = c["end"].to_numpy()[:-1]
        s = c["start"].to_numpy()[1:]
        d = c["desert"].to_numpy().astype(bool) if "desert" in c else np.zeros(len(c), bool)
        out[chrom] = (d[:-1] | d[1:])[(s - e) <= max_gap]
    return out


def boundary_metrics(calls: pd.DataFrame, truth: pd.DataFrame, cfg: Config) -> dict:
    """Called versus true copy-number boundaries.

    n_false_bp counts called boundaries with no true boundary within BP_TOL that are NOT
    het-desert edges; such desert edges are counted separately in n_desert_bp (added after
    the first full run, in which every one of 68 unmatched boundaries on the V1 genomes
    turned out to be a desert edge; see benchmarks/check_desert_boundaries.py).
    """
    tb = truth_boundaries(_present(truth))
    cb = called_boundaries(calls, cfg.max_gap)
    de = _desert_edges(calls, cfg.max_gap)
    n_called = n_false = n_true = n_found = n_desert = 0
    for chrom in set(tb) | set(cb):
        t = tb.get(chrom, np.zeros(0))
        c = cb.get(chrom, np.zeros(0))
        n_called += c.size
        n_true += t.size
        if c.size:
            d = np.abs(c[:, None] - t[None, :]).min(axis=1) if t.size else np.full(c.size, np.inf)
            unmatched = d > BP_TOL
            edge = de.get(chrom, np.zeros(c.size, bool))
            n_desert += int(np.sum(unmatched & edge))
            n_false += int(np.sum(unmatched & ~edge))
        if t.size:
            d = np.abs(t[:, None] - c[None, :]).min(axis=1) if c.size else np.full(t.size, np.inf)
            n_found += int(np.sum(d <= BP_TOL))
    return dict(n_called_bp=n_called, n_false_bp=n_false, n_desert_bp=n_desert,
                n_true_bp=n_true, n_true_bp_found=n_found)


def genome_metrics(calls: pd.DataFrame, truth: pd.DataFrame, cfg: Config,
                   exclude: pd.DataFrame | None = None) -> dict:
    """Genome-fraction metrics on a 10 kb grid over the non-gap truth.

    frac_called          grid points covered by any call
    frac_correct_as      truth clonal, call clonal, (n_maj1, n_min1) equal to truth
                         (denominator: all truth-clonal points, uncovered points count as wrong)
    frac_correct_total   as above but only the total copy number must match (total-only
                         segments, whose alleles are NaN, can only score here; the total is
                         read from n_tot1)
    mb_subclonal         Mb of calls labelled subclonal
    mb_subclonal_fp      Mb of subclonal calls where the truth is clonal (and, if given,
                         outside ``exclude`` regions)
    n_subclonal_fp       number of called subclonal segments with more than half of their
                         length on truth-clonal, non-excluded sequence
    """
    truth = _present(truth)
    tot_pts = cov = cl_pts = cor_as = cor_tot = 0
    sub_fp_bp = 0.0
    n_sub_fp = 0
    for chrom, t in truth.groupby("chrom", sort=False):
        t = t.sort_values("start")
        lo, hi = int(t["start"].min()), int(t["end"].max())
        pts = np.arange(lo + GRID_STEP // 2, hi, GRID_STEP, dtype=np.int64)
        ti = _lookup(pts, t["start"].to_numpy(), t["end"].to_numpy())
        pts, ti = pts[ti >= 0], ti[ti >= 0]
        c = calls[calls["chrom"] == chrom].sort_values("start")
        ci = _lookup(pts, c["start"].to_numpy(), c["end"].to_numpy()) if len(c) else np.full(pts.size, -1)
        tot_pts += pts.size
        cov += int(np.sum(ci >= 0))
        tclonal = _is_clonal_truth(t)[ti]
        if exclude is not None and len(exclude):
            ex = exclude[exclude["chrom"] == chrom]
            ein = _lookup(pts, ex["start"].to_numpy(), ex["end"].to_numpy()) >= 0 if len(ex) else np.zeros(pts.size, bool)
        else:
            ein = np.zeros(pts.size, bool)
        tmaj = t["n_maj1"].to_numpy(float)[ti]
        tmin = t["n_min1"].to_numpy(float)[ti]
        has = ci >= 0
        cc = np.maximum(ci, 0)
        cmaj = c["n_maj1"].to_numpy(float)[cc] if len(c) else np.full(pts.size, np.nan)
        cmin = c["n_min1"].to_numpy(float)[cc] if len(c) else np.full(pts.size, np.nan)
        # total copy number of the (first) state: n_tot1 where the caller reports it (alleles
        # are NaN on total-only segments), else n_maj1 + n_min1
        if len(c) and "n_tot1" in c:
            ctot = c["n_tot1"].to_numpy(float)[cc]
        else:
            ctot = cmaj + np.nan_to_num(cmin)
        csub = (c["call"].to_numpy()[cc] == "subclonal") if len(c) else np.zeros(pts.size, bool)
        cclon = has & ~csub
        cl_pts += int(np.sum(tclonal))
        cor_as += int(np.sum(tclonal & cclon & (cmaj == tmaj) & (cmin == tmin)))
        cor_tot += int(np.sum(tclonal & cclon & (ctot == tmaj + tmin)))
        fp = has & csub & tclonal & ~ein
        sub_fp_bp += float(fp.sum()) * GRID_STEP
        if len(c):
            for j in np.unique(ci[has & csub]):
                sel = ci == j
                if np.sum(fp & sel) > 0.5 * np.sum(sel):
                    n_sub_fp += 1
    sub = calls["call"] == "subclonal"
    return dict(
        frac_called=cov / max(tot_pts, 1),
        frac_correct_as=cor_as / max(cl_pts, 1),
        frac_correct_total=cor_tot / max(cl_pts, 1),
        n_segments=len(calls),
        n_subclonal=int(sub.sum()),
        mb_subclonal=float((calls.loc[sub, "end"] - calls.loc[sub, "start"]).sum()) / 1e6,
        mb_subclonal_fp=sub_fp_bp / 1e6,
        n_subclonal_fp=n_sub_fp,
        genome_mb=tot_pts * GRID_STEP / 1e6,
    )


# --------------------------------------------------------------------------- #
# designed events
# --------------------------------------------------------------------------- #
def _major_orient(ev) -> tuple[tuple, tuple]:
    """(background, derived) states as (n_maj, n_min) in the truth's orientation: the
    major haplotype is the one with more fraction-weighted tumour copies (as
    simulate.truth_segments defines it)."""
    ccf = float(ev["ccf"])
    ta = (1 - ccf) * ev["bg_a"] + ccf * ev["dv_a"]
    tb = (1 - ccf) * ev["bg_b"] + ccf * ev["dv_b"]
    if ta >= tb:
        return (ev["bg_a"], ev["bg_b"]), (ev["dv_a"], ev["dv_b"])
    return (ev["bg_b"], ev["bg_a"]), (ev["dv_b"], ev["dv_a"])


def _pair_can_average_to(s1, s2, target) -> bool:
    """True if t * s1 + (1 - t) * s2 == target (both alleles) for some t in [0, 1]."""
    s1, s2, target = (np.asarray(x, float) for x in (s1, s2, target))
    d = s1 - s2
    if not np.any(d != 0):
        return bool(np.allclose(s1, target))
    t = float(np.dot(d, target - s2) / np.dot(d, d))
    return bool(0.0 <= t <= 1.0 and np.allclose(t * s1 + (1 - t) * s2, target, atol=1e-9))


def event_metrics(calls: pd.DataFrame, ev, cfg: Config, prefix: str = "") -> dict:
    """Score the calls over one designed subclonal event.

    detected        subclonal calls cover >= 50% of the event (union of overlaps)
    cov_subclonal   fraction of the event covered by subclonal calls
    state_class     for the subclonal call with the largest overlap:
                    exact       {(n_maj1, n_min1), (n_maj2, n_min2)} equals the truth's pair
                    equivalent  a different pair whose fraction-weighted average can equal
                                the truth's average exactly (the documented case: 50%
                                (1,1)+(2,0) versus 50% (1,0)+(2,1))
                    wrong       anything else; none: no subclonal call overlaps
    frac_hat, frac_lo, frac_hi
                    reported fraction (and 95% interval) of tumour cells carrying the
                    derived state; only when state_class == exact
    frac_err        frac_hat - CCF;  covered: CCF inside [frac_lo, frac_hi]
    bnd_err_kb      mean absolute distance (kb) of the start and end of the union of
                    overlapping subclonal calls from the true event edges (detected only)
    n_edges_found   true event edges (0-2) with any called segment boundary within 1 Mb,
                    regardless of the call (localisation, not subclonality)
    mid_call, mid_state, mid_flags
                    call, (n_maj1, n_min1) and flags of the segment covering the event
                    midpoint
    """
    s, e = int(ev["start"]), int(ev["end"])
    L = e - s
    c = calls[calls["chrom"] == ev["chrom"]].sort_values("start").reset_index(drop=True)
    ov = np.clip(np.minimum(c["end"].to_numpy(), e) - np.maximum(c["start"].to_numpy(), s), 0, None)
    sub = (c["call"] == "subclonal").to_numpy()
    cov = float(ov[sub].sum()) / L
    out = dict(detected=bool(cov >= 0.5), cov_subclonal=cov, state_class="none",
               frac_hat=np.nan, frac_lo=np.nan, frac_hi=np.nan, frac_err=np.nan, covered=np.nan,
               frac_width=np.nan, frac_se=np.nan, bnd_err_kb=np.nan, n_edges_found=0,
               call_n_maj1=np.nan, call_n_min1=np.nan, call_n_maj2=np.nan, call_n_min2=np.nan,
               call_frac1=np.nan, call_flags="", mid_call="", mid_state="", mid_flags="")
    bg, dv = _major_orient(ev)
    ccf = float(ev["ccf"])
    if np.any(sub & (ov > 0)):
        j = int(np.argmax(np.where(sub, ov, -1)))
        r = c.iloc[j]
        s1 = (r["n_maj1"], r["n_min1"])
        s2 = (r["n_maj2"], r["n_min2"])
        out.update(call_n_maj1=r["n_maj1"], call_n_min1=r["n_min1"], call_n_maj2=r["n_maj2"],
                   call_n_min2=r["n_min2"], call_frac1=r["frac1"], call_flags=str(r["flags"]))
        if any(np.isnan(np.asarray(x, float)).any() for x in (s1, s2)):
            out["state_class"] = "total_only"
        elif {tuple(map(float, s1)), tuple(map(float, s2))} == {tuple(map(float, bg)), tuple(map(float, dv))}:
            out["state_class"] = "exact"
            if tuple(map(float, s1)) == tuple(map(float, dv)):
                f, lo, hi = r["frac1"], r["frac1_lo"], r["frac1_hi"]
            else:
                f, lo, hi = 1 - r["frac1"], 1 - r["frac1_hi"], 1 - r["frac1_lo"]
            out.update(frac_hat=f, frac_lo=lo, frac_hi=hi, frac_err=f - ccf,
                       covered=bool(lo <= ccf <= hi), frac_width=hi - lo, frac_se=r["frac1_se"])
        else:
            target = (1 - ccf) * np.asarray(bg, float) + ccf * np.asarray(dv, float)
            out["state_class"] = "equivalent" if _pair_can_average_to(s1, s2, target) else "wrong"
        ovs = sub & (ov > 0)
        us, ue = c["start"].to_numpy()[ovs].min(), c["end"].to_numpy()[ovs].max()
        out["bnd_err_kb"] = (abs(us - s) + abs(ue - e)) / 2e3
    # localisation of the event edges by any boundary
    if len(c) > 1:
        cb = (c["end"].to_numpy()[:-1] + c["start"].to_numpy()[1:]) / 2.0
        out["n_edges_found"] = int(np.any(np.abs(cb - s) <= BP_TOL)) + int(np.any(np.abs(cb - e) <= BP_TOL))
    mid = (s + e) // 2
    k = np.flatnonzero((c["start"].to_numpy() <= mid) & (c["end"].to_numpy() > mid))
    if k.size:
        r = c.iloc[int(k[0])]
        out.update(mid_call=r["call"], mid_state=f"{r['n_maj1']:g}+{r['n_min1']:g}",
                   mid_flags=str(r["flags"]))
    return {prefix + k: v for k, v in out.items()}


# --------------------------------------------------------------------------- #
# V8: homozygous deletions
# --------------------------------------------------------------------------- #
def run_chain_variant(res, cfg: Config, sex: str = "XX", breakpoints=None, baf_decides: bool = False,
                      norm=None):
    """run_chain with (b) supplied candidate breakpoints and/or (c) a BAF-decides partition.

    (c) is an emulation inside wafel of a BAF-first segmentation, NOT Battenberg: the depth
    noise passed to segment() is inflated 1e4-fold so that depth carries no weight in the
    partition; the segments' depth standard errors are then recomputed with the true kappa
    before purity/ploidy fitting and calling, so only the partition differs.
    """
    from wafel import lik
    t0 = time.perf_counter()
    cfg = replace(cfg, het_source="normal" if res.normal_bins is not None else "tumour")
    if norm is None:  # (bins, noise) may be shared between variants of the same simulation
        bins = nz.normalise(res.bins, normal_bins=res.normal_bins, cfg=cfg)
        noise = nz.estimate_noise(bins, res.hap, cfg)
    else:
        bins, noise = norm
    nseg = dict(noise)
    if baf_decides:
        nseg["kappa"] = noise["kappa"] * 1e4
    segs, pieces = sg.segment(bins, res.hap, cfg, noise=nseg, sex=sex, breakpoints=breakpoints)
    if baf_decides:
        nrn = segs["n_reads_normal"] if "n_reads_normal" in segs else None
        segs = segs.copy()
        segs["se_r"] = lik.depth_se(segs["r"], segs["n_reads"], noise["kappa"], nrn)
    t1 = time.perf_counter()
    fr = fit.fit_and_call(segs, pieces, noise, cfg)
    t2 = time.perf_counter()
    return dict(bins=bins, noise=noise, segs=segs, pieces=pieces, fr=fr, cfg=cfg,
                t_segment=t1 - t0, t_fit=t2 - t1)


def _tot1(c: pd.DataFrame) -> np.ndarray:
    if "n_tot1" in c:
        return c["n_tot1"].to_numpy(float)
    return c["n_maj1"].to_numpy(float) + np.nan_to_num(c["n_min1"].to_numpy(float))


def homdel_metrics(calls: pd.DataFrame, ev, prefix: str = "") -> dict:
    """Score the calls over one clonal homozygous deletion.

    outcome      zero: calls whose total copy number (n_tot1: the clonal state, or the
                 larger-fraction state of a subclonal call) is 0 cover >= 50% of the event;
                 loss: not zero, but calls with a total below the background's (state 1, or
                 the fraction-weighted average for subclonal calls) cover >= 50%;
                 missed: anything else
    cov_zero     fraction of the event covered by total-0 calls
    edge_err_kb  for outcome zero: mean absolute distance of the start and end of the union
                 of overlapping total-0 calls from the true edges
    """
    s, e = int(ev["start"]), int(ev["end"])
    L = e - s
    c = calls[calls["chrom"] == ev["chrom"]]
    ov = np.clip(np.minimum(c["end"].to_numpy(), e) - np.maximum(c["start"].to_numpy(), s), 0, None)
    t1 = _tot1(c)
    zero = (t1 == 0)
    if "n_tot2" in c:
        avg = (c["frac1"].to_numpy(float) * t1
               + np.nan_to_num(c["frac2"].to_numpy(float)) * np.nan_to_num(c["n_tot2"].to_numpy(float)))
    else:
        avg = t1
    lower = ~zero & (avg < float(ev["bg_total"]) - 0.25)
    cz = float(ov[zero].sum()) / L
    cl = float(ov[lower].sum()) / L
    out = dict(cov_zero=cz, cov_loss=cl, outcome="zero" if cz >= 0.5 else ("loss" if cz + cl >= 0.5 else "missed"),
               edge_err_kb=np.nan)
    if cz > 0:
        sel = zero & (ov > 0)
        us, ue = c["start"].to_numpy()[sel].min(), c["end"].to_numpy()[sel].max()
        out["edge_err_kb"] = (abs(us - s) + abs(ue - e)) / 2e3
    return {prefix + k: v for k, v in out.items()}


def false_homdel_mb(calls: pd.DataFrame, exclude: pd.DataFrame) -> float:
    """Mb of calls with total copy number 0 (state 1) outside the ``exclude`` regions
    (includes calls that overshoot the edges of a true deletion)."""
    z = calls[_tot1(calls) == 0]
    tot = 0.0
    for _, r in z.iterrows():
        ex = exclude[exclude["chrom"] == r["chrom"]]
        ov = np.clip(np.minimum(ex["end"].to_numpy(), r["end"]) - np.maximum(ex["start"].to_numpy(), r["start"]),
                     0, None).sum()
        tot += (r["end"] - r["start"]) - ov
    return tot / 1e6


def isolated_false_homdels(calls: pd.DataFrame, exclude: pd.DataFrame) -> tuple[int, float]:
    """Calls with total copy number 0 that overlap no ``exclude`` region: (count, Mb).
    Unlike false_homdel_mb, this leaves out edge overshoot of true deletions."""
    z = calls[_tot1(calls) == 0]
    n, mb = 0, 0.0
    for _, r in z.iterrows():
        ex = exclude[exclude["chrom"] == r["chrom"]]
        if not np.any((ex["start"].to_numpy() < r["end"]) & (ex["end"].to_numpy() > r["start"])):
            n += 1
            mb += (r["end"] - r["start"]) / 1e6
    return n, mb
