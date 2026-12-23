"""Experiment grids (V1-V7) and the per-task runner.

A task is a plain dict; ``run_task`` simulates, runs the library chain and returns
{table_name: [row, ...]}. Every task carries its own seed, derived deterministically from
its design factors, so results do not depend on execution order or --jobs.
"""
from __future__ import annotations

import time
import traceback
import zlib
from dataclasses import replace

import numpy as np
import pandas as pd

from wafel import simulate as sim
from wafel.schema import Config

from . import designs
from . import evaluate as ev

PHASE_N50 = [10_000, 50_000, 150_000, 400_000, 1_000_000, 5_000_000]
V6_CONDITIONS = {
    # name: (simulate() overrides, description)
    "baseline": ({}, "simulator defaults"),
    "switch_x10": (dict(switch_rate_per_mb=0.2), "phase switch errors x10 (0.2 per Mb)"),
    "fixed_x3": (dict(fixed_pattern_sd=0.09), "fixed-pattern depth noise x3 (log-sd 0.09)"),
    "wave_x3": (dict(wave_amp=0.03), "depth wave amplitude x3 (0.03)"),
    "wave_x5": (dict(wave_amp=0.05), "depth wave amplitude x5 (0.05)"),
    "overdisp": (dict(overdispersion=0.05), "extra per-bin gamma depth noise (variance 0.05)"),
    "depth10": (dict(depth=10.0), "tumour depth 10x"),
    "tag2pct": (dict(eps_tag=0.02), "haplotag error 2% (caller assumes 0.5%)"),
}
SEG_PENALTIES = [0.5, 0.75, 1.0]


def seed_of(*parts) -> int:
    """Deterministic 31-bit seed from the design factors."""
    return zlib.crc32("|".join(map(str, parts)).encode()) & 0x7FFFFFFF


# --------------------------------------------------------------------------- #
# grids
# --------------------------------------------------------------------------- #
def tasks_v1(quick: bool) -> list[dict]:
    purities = [0.3, 0.9] if quick else [0.3, 0.6, 0.9]
    depths = [30] if quick else [30, 60]
    n_ab, n_flat = (1, 1) if quick else (4, 2)
    out = []
    for p in purities:
        for d in depths:
            for mode in ("tumour_only", "matched"):
                for kind, n in (("aberrant", n_ab), ("flat", n_flat)):
                    for rep in range(n):
                        out.append(dict(exp="v1", purity=p, depth=d, mode=mode, profile=kind, rep=rep,
                                        seed=seed_of("v1", p, d, mode, kind, rep)))
    return out


def tasks_v2(quick: bool) -> list[dict]:
    if quick:
        grid = [(p, 30, w, "moderate") for p in (0.4, 0.8) for w in (False, True)]
    else:
        grid = [(p, d, w, b) for p in (0.2, 0.4, 0.6, 0.8, 0.95) for d in (15, 30, 60)
                for w in (False, True) for b in ("none", "moderate")]
    return [dict(exp="v2", purity=p, depth=d, wgd=w, burden=b, rep=0,
                 seed=seed_of("v2", p, d, w, b, 0)) for p, d, w, b in grid]


V3_TYPES = ["gain", "loss", "cnloh", "gain_imb"]
V3_CCF = [0.1, 0.2, 0.3, 0.5, 0.7]
V3_LEN = [2, 5, 10, 20, 40]


def tasks_v3(quick: bool) -> list[dict]:
    if quick:
        ccfs, depths, purities, reps, copies, lens = [0.2, 0.5], [30], [0.7], 1, 1, V3_LEN
    else:
        ccfs, depths, purities, reps, copies, lens = V3_CCF, [30, 60], [0.4, 0.7], 2, 2, V3_LEN
    out = []
    for t in V3_TYPES:
        for c in ccfs:
            for d in depths:
                for p in purities:
                    for rep in range(reps):
                        out.append(dict(exp="v3", type=t, ccf=c, depth=d, purity=p, rep=rep,
                                        lengths=lens, copies=copies,
                                        seed=seed_of("v3", t, c, d, p, rep)))
    return out


def tasks_v4(quick: bool) -> list[dict]:
    n50s = [10_000, 400_000, 5_000_000] if quick else PHASE_N50
    reps, copies = (1, 1) if quick else (2, 3)
    return [dict(exp="v4", n50=n, type=t, rep=rep, ccfs=[0.1, 0.2, 0.3], copies=copies, length_mb=20,
                 depth=30, purity=0.7, seed=seed_of("v4", n, t, rep))
            for n in n50s for t in ("gain", "cnloh") for rep in range(reps)]


def tasks_v5(quick: bool) -> list[dict]:
    purities = [0.7, 0.95] if quick else [0.5, 0.7, 0.95]
    reps = 1 if quick else 3
    return [dict(exp="v5", purity=p, mode=m, depth=30, rep=rep, seed=seed_of("v5", p, m, rep))
            for p in purities for m in ("tumour_only", "matched") for rep in range(reps)]


def tasks_v6(quick: bool) -> list[dict]:
    reps = 1 if quick else 3
    out = []
    for cond in V6_CONDITIONS:
        for rep in range(reps):
            out.append(dict(exp="v6", condition=cond, design="clonal", rep=rep, purity=0.6,
                            seed=seed_of("v6c", rep)))
            out.append(dict(exp="v6", condition=cond, design="events", rep=rep, purity=0.7,
                            seed=seed_of("v6e", rep)))
    return out


def tasks_v7(quick: bool) -> list[dict]:
    reps = 1 if quick else 2
    out = []
    for rep in range(reps):
        for p in (0.6, 0.9):
            out.append(dict(exp="v7", design="clonal", purity=p, rep=rep, seed=seed_of("v7c", p, rep)))
        out.append(dict(exp="v7", design="events", purity=0.7, rep=rep, seed=seed_of("v7e", rep)))
    return out


def tasks_v8(quick: bool) -> list[dict]:
    purities = [0.3, 0.9] if quick else [0.3, 0.6, 0.9]
    reps = 1 if quick else 4
    return [dict(exp="v8", purity=p, depth=30, mode=m, rep=rep, seed=seed_of("v8", p, m, rep))
            for p in purities for m in ("tumour_only", "matched") for rep in range(reps)]


GRIDS = dict(v1=tasks_v1, v2=tasks_v2, v3=tasks_v3, v4=tasks_v4, v5=tasks_v5, v6=tasks_v6, v7=tasks_v7,
             v8=tasks_v8)
V8_VARIANTS = {"default": "defaults", "breakpoints": "true deletion edges supplied as candidate breakpoints",
               "baf_decides": "BAF-decides partition (emulation inside wafel, not Battenberg)"}


# --------------------------------------------------------------------------- #
# runners
# --------------------------------------------------------------------------- #
def _base(task: dict) -> dict:
    return {k: (";".join(map(str, v)) if isinstance(v, (list, tuple)) else v)
            for k, v in task.items() if k not in ("exp",)}


def _mini_clonal_profile(seed: int, flat: bool):
    g = sim.genome("mini")
    if flat:
        return g, sim.flat_profile(g)
    rng = np.random.default_rng(seed)
    return g, sim.random_profile(rng, g, n_clonal=8, n_subclonal=0)


def _genome_rows(task, res, chain, cfg, exclude=None, prefix="") -> dict:
    fr = chain["fr"]
    row = _base(task)
    row.update(status="nonaberrant" if "nonaberrant" in fr.flags else "ok")
    row.update(ev.fit_metrics(fr, res.params))
    row.update(ev.truth_descriptors(res.truth_segments, cfg))
    row.update(true_psi=res.params["psi"], psi_hat=fr.psi, kappa=chain["noise"]["kappa"],
               rho_bb=chain["noise"]["rho_bb"], n_segments_pre=len(chain["segs"]))
    row.update(ev.genome_metrics(fr.calls, res.truth_segments, cfg, exclude=exclude))
    row.update(ev.boundary_metrics(fr.calls, res.truth_segments, cfg))
    row.update(t_segment=chain["t_segment"], t_fit=chain["t_fit"])
    return {prefix + k if k not in task else k: v for k, v in row.items()}


def _events_design(task) -> list[dict]:
    if task["exp"] == "v3":
        return [dict(type=task["type"], ccf=task["ccf"], length_mb=L, copy=k)
                for L in task["lengths"] for k in range(task["copies"])]
    if task["exp"] == "v4":
        return [dict(type=task["type"], ccf=c, length_mb=task["length_mb"], copy=k)
                for c in task["ccfs"] for k in range(task["copies"])]
    # v6 / v7 event genomes: mid-difficulty events of three kinds
    ccfs = [0.2, 0.3] if task["exp"] == "v6" else [0.1, 0.2, 0.3]
    types = ["gain", "loss", "cnloh"] if task["exp"] == "v6" else ["gain", "cnloh"]
    return [dict(type=t, ccf=c, length_mb=20, copy=0) for t in types for c in ccfs]


def _event_rows(task, events_df, res, chain, oracle, cfg, extra=None) -> list[dict]:
    rows = []
    fm = ev.fit_metrics(chain["fr"], res.params) if chain is not None else {}
    for _, e in events_df.iterrows():
        row = _base(task)
        row.update({k: e[k] for k in ("type", "ccf", "length_mb", "copy", "chrom", "start", "end")})
        row.update(extra or {})
        row["status"] = ("nonaberrant" if "nonaberrant" in chain["fr"].flags else "ok")
        row.update({k: fm[k] for k in ("purity_hat", "ploidy_hat", "true_ploidy", "d_purity",
                                       "d_ploidy", "fit_ok", "fit_class", "truth_rank")})
        row.update(ev.event_metrics(chain["fr"].calls, e, cfg))
        if oracle is not None:
            row.update(ev.event_metrics(oracle.calls, e, cfg, prefix="or_"))
        rows.append(row)
    return rows


def _error_rows(task, err: str) -> dict:
    """Rows recorded for a task that crashed: one per event (event experiments) or one
    per genome, so that the crash stays in every denominator."""
    out: dict[str, list] = {}
    exp = task["exp"]
    base = _base(task)
    base.update(status="error", error=err)
    if exp == "v8":
        g, prof, hd, sub = designs.homdel_genome(task["rep"])
        out["v8_homdels"] = [dict(base, variant=v, size_kb=h.size_kb, background=h.background, outcome="error",
                                  or_outcome="error") for v in V8_VARIANTS for _, h in hd.iterrows()]
        out["v8_subclonal"] = [dict(base, variant=v, size_kb=e.size_kb, ccf=e.ccf, detected=False,
                                    or_detected=False, state_class="error") for v in V8_VARIANTS for _, e in sub.iterrows()]
        out["v8_genomes"] = [dict(base, variant=v) for v in V8_VARIANTS]
        return out
    if exp in ("v3", "v4") or (exp in ("v6", "v7") and task.get("design") == "events"):
        rows = []
        for e in _events_design(task):
            r = dict(base)
            r.update({k: e[k] for k in ("type", "ccf", "length_mb", "copy")})
            r.update(detected=False, state_class="error")
            if exp == "v7":
                for pen in SEG_PENALTIES:
                    rows.append(dict(r, seg_penalty=pen))
            else:
                rows.append(r)
        out[f"{exp}_events"] = rows
    if exp == "v7":
        out["v7_genomes"] = [dict(base, seg_penalty=p) for p in SEG_PENALTIES]
    elif exp in ("v3", "v4", "v6", "v5"):
        out[f"{exp}_genomes"] = [base]
    else:
        out[exp] = [base]
    return out


def run_task(task: dict) -> dict:
    t0 = time.perf_counter()
    try:
        out = _RUNNERS[task["exp"]](task)
    except Exception:  # noqa: BLE001 - crashes are results here
        out = _error_rows(task, traceback.format_exc(limit=3).strip().splitlines()[-1])
    dt = time.perf_counter() - t0
    for rows in out.values():
        for r in rows:
            r.setdefault("error", "")
            r["t_task"] = dt
    return out


def _run_v1(task):
    cfg = Config()
    g, prof = _mini_clonal_profile(task["seed"], task["profile"] == "flat")
    matched = task["mode"] == "matched"
    res = sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not matched,
                       normal_depth=30.0 if matched else None, seed=task["seed"])
    chain = ev.run_chain(res, cfg)
    row = _genome_rows(task, res, chain, cfg)
    for k in ("sigma_wave", "sigma_wave_lag_chromosome", "sigma_wave_lag_segment", "sigma_wave_seg"):
        row[k] = chain["noise"].get(k, float("nan"))
    return {"v1": [row]}


def _run_v2(task):
    cfg = Config()
    g = sim.genome("hg38")
    rng = np.random.default_rng(task["seed"])
    n_sub = 0 if task["burden"] == "none" else 6
    ccfs = tuple(np.round(rng.uniform(0.15, 0.85, max(n_sub, 1)), 2))
    prof = sim.random_profile(rng, g, n_clonal=20, n_subclonal=n_sub, ccfs=ccfs, wgd=task["wgd"])
    res = sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=True,
                       seed=task["seed"])
    chain = ev.run_chain(res, cfg)
    row = _genome_rows(task, res, chain, cfg)
    sols = chain["fr"].solutions
    for k in range(3):  # top three solutions, for the ambiguity analysis
        if k < len(sols):
            s = sols.iloc[k]
            row.update({f"sol{k + 1}_purity": s["purity"], f"sol{k + 1}_ploidy": s["ploidy"],
                        f"sol{k + 1}_distance": s["distance"], f"sol{k + 1}_frac_subclonal": s["frac_subclonal"],
                        f"sol{k + 1}_flags": s["flags"]})
    row["ccfs"] = ";".join(map(str, ccfs[:n_sub]))
    return {"v2": [row]}


def _run_events(task, sim_kw=None, cfg=None, oracle=True):
    cfg = cfg or Config()
    evs = _events_design(task)
    g, prof, edf = designs.designed_genome(evs)
    kw = dict(purity=task["purity"], depth=task.get("depth", 30), tumour_only=True, seed=task["seed"])
    if "n50" in task:
        kw["phaselet_n50"] = task["n50"]
    kw.update(sim_kw or {})
    res = sim.simulate(prof, g, **kw)
    return g, edf, res, cfg, oracle


def _run_v3(task):
    _, edf, res, cfg, _ = _run_events(task)
    chain = ev.run_chain(res, cfg)
    orc = ev.run_oracle(chain, res.params, cfg)
    grow = _genome_rows(task, res, chain, cfg, exclude=edf)
    grow.update(or_mb_subclonal_fp=ev.genome_metrics(orc.calls, res.truth_segments, cfg, exclude=edf)["mb_subclonal_fp"])
    return {"v3_events": _event_rows(task, edf, res, chain, orc, cfg),
            "v3_genomes": [grow]}


def _run_v4(task):
    _, edf, res, cfg, _ = _run_events(task)
    chain = ev.run_chain(res, cfg)
    orc = ev.run_oracle(chain, res.params, cfg)
    grow = _genome_rows(task, res, chain, cfg, exclude=edf)
    grow["phaselet_n50_obs"] = res.params["phaselet_n50"]
    return {"v4_events": _event_rows(task, edf, res, chain, orc, cfg,
                                     extra=dict(phaselet_n50_obs=res.params["phaselet_n50"])),
            "v4_genomes": [grow]}


def _run_v5(task):
    cfg = Config()
    g, prof = designs.loh_genome()
    matched = task["mode"] == "matched"
    res = sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not matched,
                       normal_depth=30.0 if matched else None, seed=task["seed"])
    chain = ev.run_chain(res, cfg)
    grow = _genome_rows(task, res, chain, cfg)
    calls = chain["fr"].calls
    truth = res.truth_segments
    # per LOH region
    rows = []
    loh = truth[(truth.n_min1 == 0) & (truth.n_maj1 > 0) & (truth.frac2.fillna(0) == 0)]
    for _, t in loh.iterrows():
        rows.append(dict(_base(task), status=grow["status"], chrom=t.chrom, start=t.start, end=t.end,
                         true_state=f"{int(t.n_maj1)}+0", length_mb=(t.end - t.start) / 1e6,
                         **_loh_region_metrics(calls, t), d_purity=grow["d_purity"],
                         d_ploidy=grow["d_ploidy"], fit_ok=grow["fit_ok"]))
    # het-desert flags on non-LOH sequence (germline ROH in the simulator: roh_frac 1%)
    nonloh = truth[~((truth.n_min1 == 0) & (truth.n_maj1 > 0))]
    grow["mb_desert_flag_nonloh"] = _flag_mb(calls, nonloh, "het_desert")
    grow["mb_desert_minor0_nonloh"] = _flag_mb(calls[(calls["n_min1"] == 0)], nonloh, "het_desert")
    grow["mb_roh_flag_nonloh"] = _flag_mb(calls, nonloh, "roh")
    grow["mb_nonloh"] = float((nonloh.end - nonloh.start).sum()) / 1e6
    grow["mb_desert_flag_total"] = float(calls.loc[calls["flags"].str.contains("het_desert"), "end"].sub(
        calls.loc[calls["flags"].str.contains("het_desert"), "start"]).sum()) / 1e6
    return {"v5_regions": rows, "v5_genomes": [grow]}


def _overlap_table(calls, chrom, s, e):
    c = calls[calls.chrom == chrom]
    ov = np.clip(np.minimum(c.end.to_numpy(), e) - np.maximum(c.start.to_numpy(), s), 0, None)
    return c, ov


def _loh_region_metrics(calls, t) -> dict:
    """Fractions of a clonal LOH region (by length) covered by calls with each property."""
    c, ov = _overlap_table(calls, t.chrom, t.start, t.end)
    L = float(t.end - t.start)
    tot_true = t.n_maj1
    ctot = (c["n_tot1"].to_numpy(float) if "n_tot1" in c
            else c.n_maj1.to_numpy(float) + np.nan_to_num(c.n_min1.to_numpy(float)))
    clonal = (c.call == "subclonal").to_numpy() == False  # noqa: E712
    fl = c["flags"].astype(str)
    return dict(
        f_het_desert=float(ov[fl.str.contains("het_desert").to_numpy()].sum()) / L,
        f_roh=float(ov[fl.str.contains("roh").to_numpy()].sum()) / L,
        f_total_correct=float(ov[clonal & (ctot == tot_true)].sum()) / L,
        f_minor_zero=float(ov[(c.n_min1.to_numpy(float) == 0) & clonal].sum()) / L,
        f_exact=float(ov[clonal & (c.n_maj1.to_numpy(float) == t.n_maj1) & (c.n_min1.to_numpy(float) == 0)].sum()) / L,
        f_subclonal=float(ov[~clonal].sum()) / L,
    )


def _flag_mb(calls, regions, flag) -> float:
    tot = 0.0
    sel = calls[calls["flags"].astype(str).str.contains(flag)]
    for _, t in regions.iterrows():
        _, ov = _overlap_table(sel, t.chrom, t.start, t.end)
        tot += float(ov.sum())
    return tot / 1e6


def _run_v6(task):
    kw, _ = V6_CONDITIONS[task["condition"]]
    cfg = Config()
    if task["design"] == "clonal":
        g, prof = _mini_clonal_profile(task["seed"], flat=False)
        skw = dict(purity=task["purity"], depth=30.0, tumour_only=True, seed=task["seed"])
        skw.update(kw)
        res = sim.simulate(prof, g, **skw)
        chain = ev.run_chain(res, cfg)
        return {"v6_genomes": [_genome_rows(task, res, chain, cfg)]}
    _, edf, res, cfg, _ = _run_events(task, sim_kw=kw)
    chain = ev.run_chain(res, cfg)
    orc = ev.run_oracle(chain, res.params, cfg)
    grow = _genome_rows(task, res, chain, cfg, exclude=edf)
    return {"v6_events": _event_rows(task, edf, res, chain, orc, cfg), "v6_genomes": [grow]}


def _run_v7(task):
    out_g, out_e = [], []
    if task["design"] == "clonal":
        g, prof = _mini_clonal_profile(task["seed"], flat=False)
        res = sim.simulate(prof, g, purity=task["purity"], depth=30.0, tumour_only=True, seed=task["seed"])
        edf = None
    else:
        _, edf, res, _, _ = _run_events(task)
    for pen in SEG_PENALTIES:
        cfg = replace(Config(), seg_penalty=pen)
        chain = ev.run_chain(res, cfg)
        t = dict(task, seg_penalty=pen)
        out_g.append(_genome_rows(t, res, chain, cfg, exclude=edf))
        if edf is not None:
            orc = ev.run_oracle(chain, res.params, cfg)
            out_e += _event_rows(t, edf, res, chain, orc, cfg)
    out = {"v7_genomes": out_g}
    if out_e:
        out["v7_events"] = out_e
    return out


def _run_v8(task):
    cfg = Config()
    g, prof, hd, sub = designs.homdel_genome(task["rep"])
    matched = task["mode"] == "matched"
    res = sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=not matched,
                       normal_depth=30.0 if matched else None, seed=task["seed"])
    allev = pd.concat([hd[["chrom", "start", "end"]], sub[["chrom", "start", "end"]]], ignore_index=True)
    bps = pd.DataFrame(dict(chrom=np.repeat(allev.chrom.to_numpy(), 2),
                            pos=np.c_[allev.start.to_numpy(), allev.end.to_numpy()].ravel()))
    erows, srows, grows = [], [], []
    norm = None
    for var in V8_VARIANTS:
        chain = ev.run_chain_variant(res, cfg, breakpoints=bps if var == "breakpoints" else None,
                                     baf_decides=(var == "baf_decides"), norm=norm)
        norm = (chain["bins"], chain["noise"])
        orc = ev.run_oracle(chain, res.params, cfg)
        fm = ev.fit_metrics(chain["fr"], res.params)
        base = dict(_base(task), variant=var, status="nonaberrant" if "nonaberrant" in chain["fr"].flags else "ok",
                    fit_ok=fm["fit_ok"], fit_class=fm["fit_class"], d_purity=fm["d_purity"], d_ploidy=fm["d_ploidy"])
        for _, h in hd.iterrows():
            r = dict(base, chrom=h.chrom, start=h.start, end=h.end, size_kb=h.size_kb, background=h.background)
            r.update(ev.homdel_metrics(chain["fr"].calls, h))
            r.update(ev.homdel_metrics(orc.calls, h, prefix="or_"))
            erows.append(r)
        for _, e in sub.iterrows():
            r = dict(base, chrom=e.chrom, start=e.start, end=e.end, size_kb=e.size_kb, ccf=e.ccf, type=e.type)
            r.update(ev.event_metrics(chain["fr"].calls, e, cfg))
            r.update(ev.event_metrics(orc.calls, e, cfg, prefix="or_"))
            srows.append(r)
        gr = dict(base, fit_flags=fm["fit_flags"], truth_rank=fm["truth_rank"],
                  true_frac_homdel=ev.truth_descriptors(res.truth_segments, cfg)["true_frac_homdel"],
                  false_homdel_mb=ev.false_homdel_mb(chain["fr"].calls, allev),
                  or_false_homdel_mb=ev.false_homdel_mb(orc.calls, allev),
                  n_isolated_false_homdel=ev.isolated_false_homdels(chain["fr"].calls, allev)[0],
                  mb_isolated_false_homdel=ev.isolated_false_homdels(chain["fr"].calls, allev)[1],
                  n_segments=len(chain["fr"].calls), t_segment=chain["t_segment"], t_fit=chain["t_fit"])
        gr.update(ev.boundary_metrics(chain["fr"].calls, res.truth_segments, chain["cfg"]))
        grows.append(gr)
    return {"v8_homdels": erows, "v8_subclonal": srows, "v8_genomes": grows}


_RUNNERS = dict(v1=_run_v1, v2=_run_v2, v3=_run_v3, v4=_run_v4, v5=_run_v5, v6=_run_v6, v7=_run_v7, v8=_run_v8)
