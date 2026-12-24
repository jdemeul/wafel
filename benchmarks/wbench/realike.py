"""Benchmarks V9a, V9b and V10: simulated genomes that fail the way real data did.

Designs (docs/dev/PLAN_0.3.md, section 2):

- Archetypes on hg38, matched normal 30x. ``tri``: ploidy about 3.1, mostly 2+1 with 2+0,
  2+2 and some 3+1 (after COLO829). ``hypo``: ploidy about 1.5, mostly 1+0 with 1+1 and
  2+0 (after HG008). Every arm is cut into one to three pieces and the pieces are given
  states so that the length shares match the archetype's weights.
- V9a, clonal: archetype x purity {1.0, 0.7, 0.4} x tags {real_tags, real_vote} x
  timing_sd {0.008, 0.027}: 24 genomes.
- V9b, planted: on three whole chromosomes (chr10, 17, 20 for ``tri``; chr9, 17, 20 for
  ``hypo``; 8.7 and 8.9% of the genome) a fraction f of the tumour cells carries the
  archetype's state on each arm, the rest 1+1; archetype x purity {0.4, 0.7} x f {0.1,
  0.2, 0.3, 0.5, 0.7} x depth {30, 20}: 40 genomes, real_tags, timing_sd 0.008 for
  ``tri`` and 0.027 for ``hypo``. The normal is 30x throughout.
- The ``hypo`` genomes with timing_sd 0.027 (V9a and V9b) have a timing field
  correlated with 1 Mb GC (timing_gc_corr = V9_GC_CORR, after HG008).
- V10, ploidy ambiguity: genomes of 480 Mb (12 chromosomes of 40 Mb, about the size of a
  V3 genome), matched normal 30x, purity {0.4, 0.7} x noise {default, real_tags} x 2
  replicates; 24 near-diploid genomes with one subclone in 45 to 55% of the cells over
  10, 20 or 35% of the genome, and 24 doubled genomes with 5, 15 or 35% of the genome at
  odd copy numbers.

Every design exists as two replicate sets with different seeds: ``dev`` (used while
developing) and ``holdout`` (generated and fitted once, at the end).

The count tables of each simulated genome (tumour and normal bins, hap, truth, events,
covariate tracks) are cached as one gzipped pickle under benchmarks/cache/realike/<set>/
by ``build``, so that later versions of the caller fit exactly the same data;
``fit_cached`` runs the caller (normalise, estimate_noise, segment, fit_and_call) of
whatever ``wafel`` is on the import path on such a file and scores it.
"""
from __future__ import annotations

import gzip
import json
import pickle
import time
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from wafel import simulate as sim
from wafel.schema import Config

from . import evaluate as ev

MB = 1_000_000
CACHE_DIR = Path(__file__).resolve().parent.parent / "cache" / "realike"
SETS = ("dev", "holdout")

#: archetype -> {(major, minor): share of the clonal genome}
ARCHETYPES = {
    "tri": {(2, 1): 0.55, (2, 0): 0.15, (2, 2): 0.20, (3, 1): 0.10},    # ploidy 3.15
    "hypo": {(1, 0): 0.50, (1, 1): 0.35, (2, 0): 0.15},                 # ploidy 1.50
}
#: V9b: chromosomes carrying the planted subclone, and the states planted on their arms
#: (one-step states from 1+1, as in the real mixtures)
PLANTED_CHROMS = {"tri": ("chr10", "chr17", "chr20"), "hypo": ("chr9", "chr17", "chr20")}
PLANTED_STATES = {"tri": [(2, 1), (2, 0), (2, 2), (2, 1), (2, 1), (2, 0)],
                  "hypo": [(1, 0), (1, 0), (2, 0), (1, 0), (2, 0), (1, 0)]}
V9A_PURITY = (1.0, 0.7, 0.4)
V9_TAGS = ("real_tags", "real_vote")
V9_TIMING = (0.008, 0.027)
V9B_PURITY = (0.4, 0.7)
V9B_F = (0.1, 0.2, 0.3, 0.5, 0.7)
V9B_DEPTH = (30, 20)
V9B_TIMING = {"tri": 0.008, "hypo": 0.027}
#: correlation of the timing field with 1 Mb GC: only where the field is HG008-like
#: (hypo, timing_sd 0.027); 0.85 gives r = 0.445 and 0.447 between 1 Mb windows within
#: segments (real HG008 0.48, target 0.38 to 0.58; calibration/gc_corr_sweep.tsv).
#: COLO829 (tri) showed r = -0.15, taken as 0.
V9_GC_CORR = 0.85
NORMAL_DEPTH = 30.0
#: covariate tracks cached with each V9 genome: correlation with the true timing field
COVARIATE_CORR = (0.5, 0.9)

V10_CHROMS, V10_CHROM_MB = 12, 40
V10_SUBCLONAL_COVER = (0.10, 0.20, 0.35)
V10_ODD_COVER = (0.05, 0.15, 0.35)
V10_PURITY = (0.4, 0.7)
V10_NOISE = ("default", "real_tags")
V10_REPS = 2


def seed_of(*parts) -> int:
    from .experiments import seed_of as _s
    return _s(*parts)


def _noise_kw(name: str) -> dict:
    return {} if name == "default" else dict(sim.NOISE_PROFILES[name])


# --------------------------------------------------------------------------- #
# grids
# --------------------------------------------------------------------------- #
def tasks_v9a(rset: str = "dev") -> list[dict]:
    out = []
    for arch in ARCHETYPES:
        for p in V9A_PURITY:
            for tags in V9_TAGS:
                for tsd in V9_TIMING:
                    out.append(dict(exp="v9a", set=rset, archetype=arch, purity=p, tags=tags, timing_sd=tsd,
                                    depth=30, seed=seed_of("v9a", rset, arch, p, tags, tsd)))
    return _keyed(out)


def tasks_v9b(rset: str = "dev") -> list[dict]:
    out = []
    for arch in ARCHETYPES:
        for p in V9B_PURITY:
            for f in V9B_F:
                for d in V9B_DEPTH:
                    out.append(dict(exp="v9b", set=rset, archetype=arch, purity=p, f=f, depth=d, tags="real_tags",
                                    timing_sd=V9B_TIMING[arch], seed=seed_of("v9b", rset, arch, p, f, d)))
    return _keyed(out)


def tasks_v10(rset: str = "dev") -> list[dict]:
    out = []
    for group, covers in (("near_diploid", V10_SUBCLONAL_COVER), ("doubled", V10_ODD_COVER)):
        for cover in covers:
            for p in V10_PURITY:
                for noise in V10_NOISE:
                    for rep in range(V10_REPS):
                        out.append(dict(exp="v10", set=rset, group=group, cover=cover, purity=p, noise=noise, rep=rep,
                                        depth=30, seed=seed_of("v10", rset, group, cover, p, noise, rep)))
    return _keyed(out)


def _keyed(tasks):
    for i, t in enumerate(tasks):
        t["key"] = f"{t['exp']}_{t['set']}_{i:03d}"
    return tasks


GRIDS = dict(v9a=tasks_v9a, v9b=tasks_v9b, v10=tasks_v10)


# --------------------------------------------------------------------------- #
# profiles
# --------------------------------------------------------------------------- #
def _row(chrom, s, e, a, b, frac1=1.0, a2=np.nan, b2=np.nan, frac2=0.0):
    return (chrom, int(s), int(e), a, b, frac1, a2, b2, frac2)


def _oriented(rng, state):
    """(copies of parental A, of B) with the major haplotype chosen at random."""
    mj, mn = state
    return (mj, mn) if rng.random() < 0.5 else (mn, mj)


def _assign_states(rng, lengths: np.ndarray, weights: dict) -> list:
    """Greedy: visit pieces in random order, give each the state furthest below its share."""
    states = list(weights)
    target = np.array([weights[s] for s in states]) * float(lengths.sum())
    got = np.zeros(len(states))
    out = [None] * len(lengths)
    for i in rng.permutation(len(lengths)):
        k = int(np.argmax(target - got))
        out[i] = states[k]
        got[k] += lengths[i]
    return out


def _arm_pieces(rng, s, e, max_pieces=3, min_len=3 * MB):
    n = int(rng.integers(1, max_pieces + 1))
    n = max(1, min(n, (e - s) // min_len))
    if n == 1:
        return [(s, e)]
    for _ in range(100):
        cuts = np.sort(rng.integers(s + min_len, e - min_len, n - 1))
        edges = np.r_[s, cuts, e]
        if np.all(np.diff(edges) >= min_len):
            return list(zip(edges[:-1], edges[1:]))
    return [(s, e)]


def archetype_profile(rng, archetype: str, planted: tuple[str, ...] = (), f: float = 1.0):
    """hg38 profile (female) of an archetype; arms of ``planted`` chromosomes carry
    PLANTED_STATES in a fraction ``f`` of tumour cells and 1+1 in the rest.

    Returns (genome_df, profile, events): events has one row per planted arm in the
    format of evaluate.event_metrics (empty without ``planted``)."""
    g = sim.genome("hg38")
    rows, pieces, ev_rows = [], [], []
    for r in g.itertuples():
        if r.chrom == "chrY":
            rows.append(_row(r.chrom, 0, r.length, 0, 0))
            continue
        if r.cen_start > 0:
            arms = [(0, int(r.cen_start)), (int(r.cen_end), int(r.length))]
        else:
            arms = [(int(r.cen_end), int(r.length))]
            rows.append(_row(r.chrom, 0, int(r.cen_end), 1, 1))  # acrocentric short arm: gap
        if r.cen_start > 0:
            rows.append(("gap", r.chrom, int(r.cen_start), int(r.cen_end)))
        for s, e in arms:
            if r.chrom in planted:
                pieces.append((r.chrom, s, e, "planted"))
            else:
                for ps, pe in _arm_pieces(rng, s, e):
                    pieces.append((r.chrom, ps, pe, "clonal"))
    clonal = [p for p in pieces if p[3] == "clonal"]
    lens = np.array([p[2] - p[1] for p in clonal], float)
    states = _assign_states(rng, lens, ARCHETYPES[archetype])
    out = [r for r in rows if r[0] != "gap"]
    for (c, s, e, _), st in zip(clonal, states):
        a, b = _oriented(rng, st)
        out.append(_row(c, s, e, a, b))
    pl = [p for p in pieces if p[3] == "planted"]
    pstates = list(PLANTED_STATES[archetype])
    for k, (c, s, e, _) in enumerate(pl):
        a, b = _oriented(rng, pstates[k % len(pstates)])
        if f > 0.5:
            out.append(_row(c, s, e, a, b, f, 1, 1, 1.0 - f))
        else:
            out.append(_row(c, s, e, 1, 1, 1.0 - f, a, b, f))
        ev_rows.append(dict(type=f"{max(a, b)}+{min(a, b)}", ccf=f, length_mb=(e - s) / MB, copy=k, chrom=c,
                            start=s, end=e, bg_a=1, bg_b=1, dv_a=a, dv_b=b))
    # centromeric gaps take the state of the piece before them (gap sequence is not simulated)
    for r in rows:
        if r[0] == "gap":
            _, c, s, e = r
            prev = [x for x in out if x[0] == c and x[2] == s]
            a, b = (prev[0][3], prev[0][4]) if prev else (1, 1)
            out.append(_row(c, s, e, a, b))
    prof = pd.DataFrame(out, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1", "cn_a2", "cn_b2", "frac2"])
    order = {c: i for i, c in enumerate(g.chrom)}
    prof = prof.sort_values(["chrom", "start"], key=lambda s: s.map(order) if s.name == "chrom" else s)
    return g, prof.reset_index(drop=True), pd.DataFrame(ev_rows)


def _v10_genome():
    g = pd.DataFrame([(f"chr{k + 1}", V10_CHROM_MB * MB, 0, 0) for k in range(V10_CHROMS)],
                     columns=["chrom", "length", "cen_start", "cen_end"])
    g.attrs["name"] = "mini"
    return g


def _runs(rng, g, lo_mb=5, hi_mb=20):
    """Cut every chromosome into runs of 5 to 20 Mb (multiples of 1 Mb)."""
    out = []
    for r in g.itertuples():
        pos = 0
        while pos < r.length:
            ln = int(rng.integers(lo_mb, hi_mb + 1)) * MB
            if r.length - (pos + ln) < lo_mb * MB:
                ln = r.length - pos
            out.append((r.chrom, pos, pos + ln))
            pos += ln
    return out


def _fill(rng, runs, shares: list[tuple[str, float]]):
    """Give runs labels so that each label covers about its share of the genome (in the
    listed order, runs in random order); the rest is labelled 'base'."""
    total = float(sum(e - s for _, s, e in runs))
    order = rng.permutation(len(runs))
    lab = ["base"] * len(runs)
    i = 0
    for name, share in shares:
        got = 0.0
        while i < len(order) and got + 0.5 * (runs[order[i]][2] - runs[order[i]][1]) <= share * total:
            lab[order[i]] = name
            got += runs[order[i]][2] - runs[order[i]][1]
            i += 1
    return lab


def v10_profile(rng, group: str, cover: float):
    """Profile of a V10 genome. Returns (genome_df, profile, events, frac_subclone)."""
    g = _v10_genome()
    runs = _runs(rng, g)
    rows, ev_rows = [], []
    f = float(np.round(rng.uniform(0.45, 0.55), 3)) if group == "near_diploid" else np.nan
    if group == "near_diploid":
        lab = _fill(rng, runs, [("sub", cover), ("c21", 0.10), ("c10", 0.10), ("c20", 0.05)])
        clonal = {"base": (1, 1), "c21": (2, 1), "c10": (1, 0), "c20": (2, 0)}
        derived = [(2, 1), (1, 0), (2, 0)]
        k = 0
        for (c, s, e), lb in zip(runs, lab):
            if lb == "sub":
                a, b = _oriented(rng, derived[k % 3])
                if f > 0.5:
                    rows.append(_row(c, s, e, a, b, f, 1, 1, 1 - f))
                else:
                    rows.append(_row(c, s, e, 1, 1, 1 - f, a, b, f))
                ev_rows.append(dict(type=f"{max(a, b)}+{min(a, b)}", ccf=f, length_mb=(e - s) / MB, copy=k,
                                    chrom=c, start=s, end=e, bg_a=1, bg_b=1, dv_a=a, dv_b=b))
                k += 1
            else:
                a, b = _oriented(rng, clonal[lb])
                rows.append(_row(c, s, e, a, b))
    else:
        lab = _fill(rng, runs, [("odd", cover), ("c20", 0.15), ("c42", 0.05)])
        clonal = {"base": (2, 2), "c20": (2, 0), "c42": (4, 2)}
        odd = [(3, 1), (2, 1), (3, 2)]
        k = 0
        for (c, s, e), lb in zip(runs, lab):
            st = odd[k % 3] if lb == "odd" else clonal[lb]
            k += lb == "odd"
            a, b = _oriented(rng, st)
            rows.append(_row(c, s, e, a, b))
    prof = pd.DataFrame(rows, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1", "cn_a2", "cn_b2", "frac2"])
    return g, prof, pd.DataFrame(ev_rows), f


# --------------------------------------------------------------------------- #
# simulation and cache
# --------------------------------------------------------------------------- #
def sim_kwargs(task: dict) -> dict:
    """Noise settings passed to simulate() for a task (profiles as they are now)."""
    if task["exp"] in ("v9a", "v9b"):
        kw = dict(_noise_kw(task["tags"]), timing_sd=task["timing_sd"])
        if task["archetype"] == "hypo" and task["timing_sd"] == 0.027:
            kw["timing_gc_corr"] = V9_GC_CORR
        return kw
    return _noise_kw(task["noise"])


def simulate_task(task: dict):
    """(SimResult, events or None, extra dict) for one task."""
    rng = np.random.default_rng(task["seed"])
    extra = {}
    kw = sim_kwargs(task)
    if task["exp"] in ("v9a", "v9b"):
        planted = PLANTED_CHROMS[task["archetype"]] if task["exp"] == "v9b" else ()
        g, prof, edf = archetype_profile(rng, task["archetype"], planted=planted, f=task.get("f", 1.0))
    else:
        g, prof, edf, f = v10_profile(rng, task["group"], task["cover"])
        extra["frac_subclone"] = f
    res = sim.simulate(prof, g, purity=task["purity"], depth=task["depth"], tumour_only=False,
                       normal_depth=NORMAL_DEPTH, seed=task["seed"], **kw)
    return res, (edf if len(edf) else None), extra


def cache_path(task: dict, cache_dir: Path | None = None) -> Path:
    return Path(cache_dir or CACHE_DIR) / task["set"] / f"{task['key']}.pkl.gz"


def _stamp(task: dict) -> dict:
    def js(v):
        return [js(x) for x in v] if isinstance(v, (tuple, list)) else float(v)
    return dict(seed=int(task["seed"]), **{k: js(v) for k, v in sim_kwargs(task).items()})


def build(task: dict, cache_dir: Path | None = None) -> Path:
    """Simulate one genome and cache its tables. An existing file is reused if the noise
    settings it was simulated with (recorded beside it in <key>.json) are those of the
    task now; otherwise it is stale and an error is raised (delete it to rebuild)."""
    path = cache_path(task, cache_dir)
    stamp = path.with_name(path.name.replace(".pkl.gz", ".json"))
    if path.exists():
        if stamp.exists() and json.loads(stamp.read_text()) != _stamp(task):
            raise RuntimeError(f"stale cache {path}: simulated with {stamp.read_text()}, task needs {_stamp(task)}")
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    res, edf, extra = simulate_task(task)
    cov = None
    if "timing" in res.truth_bins:
        cov = res.truth_bins[["chrom", "start", "end", "timing"]].copy()
        for c in COVARIATE_CORR:
            cov[f"rt_{c:g}"] = sim.timing_covariate(res, c)["rt"].to_numpy()
    keep = dict(task=task, bins=res.bins, hap=res.hap, normal_bins=res.normal_bins, truth=res.truth_segments,
                params=res.params, events=edf, covariates=cov, extra=extra,
                t_simulate=time.perf_counter() - t0)
    tmp = path.with_suffix(".tmp")
    with gzip.open(tmp, "wb", compresslevel=3) as fh:
        pickle.dump(keep, fh, protocol=pickle.HIGHEST_PROTOCOL)
    tmp.rename(path)
    stamp.write_text(json.dumps(_stamp(task)))
    return path


def load(path) -> dict:
    with gzip.open(path, "rb") as fh:
        return pickle.load(fh)


def as_result(c: dict):
    """The cached tables in the shape evaluate.run_chain expects of a SimResult."""
    return SimResult_like(bins=c["bins"], hap=c["hap"], normal_bins=c["normal_bins"],
                          truth_segments=c["truth"], params=c["params"])


def SimResult_like(**kw):  # noqa: N802 - mimics a dataclass constructor
    return SimpleNamespace(**kw)


# --------------------------------------------------------------------------- #
# scoring
# --------------------------------------------------------------------------- #
def false_subclonal_by_evidence(calls: pd.DataFrame, truth: pd.DataFrame, cfg: Config,
                                exclude: pd.DataFrame | None = None) -> dict:
    """Mb of clonal truth called subclonal, split by the evidence behind the call.

    For every subclonal call and every clonal truth row it overlaps (outside ``exclude``),
    the overlap is counted under
      mb_fp_depth     the call's haplotype fraction b is missing (unphased) or within
                      cfg.margin_baf of the truth's expected b: only depth can carry it
      mb_fp_baf_near  b off the truth's by more than the margin and less than 0.02
      mb_fp_baf_far   b off by 0.02 or more
    and, overlapping the last two, mb_fp_towards_half: b off by more than the margin,
    below the truth's, on an imbalanced truth state (a haplotype fraction pulled towards
    0.5, as label errors pull it).
    The truth's b is the expected major-haplotype fraction at the true purity.
    """
    out = dict(mb_fp_depth=0.0, mb_fp_baf_near=0.0, mb_fp_baf_far=0.0, mb_fp_towards_half=0.0)
    t = ev._present(truth)
    t = t[ev._is_clonal_truth(t)]
    sub = calls[calls["call"] == "subclonal"]
    for _, c in sub.iterrows():
        tt = t[(t["chrom"] == c["chrom"]) & (t["end"] > c["start"]) & (t["start"] < c["end"])]
        for _, r in tt.iterrows():
            s, e = max(r["start"], c["start"]), min(r["end"], c["end"])
            ov = float(e - s)
            if exclude is not None and len(exclude):
                ex = exclude[(exclude["chrom"] == c["chrom"]) & (exclude["end"] > s) & (exclude["start"] < e)]
                for _, x in ex.iterrows():
                    ov -= max(0, min(e, x["end"]) - max(s, x["start"]))
            if ov <= 0:
                continue
            b = c["b"] if bool(c.get("phased", True)) else np.nan
            d = abs(float(b) - float(r["b"])) if np.isfinite(b) and np.isfinite(r["b"]) else np.nan
            if not np.isfinite(d) or d <= cfg.margin_baf:
                k = "mb_fp_depth"
            elif d < 0.02:
                k = "mb_fp_baf_near"
            else:
                k = "mb_fp_baf_far"
            out[k] += ov / 1e6
            if k != "mb_fp_depth" and r["n_maj1"] != r["n_min1"] and float(b) < float(r["b"]):
                out["mb_fp_towards_half"] += ov / 1e6
    return out


def clonal_mb(truth: pd.DataFrame) -> float:
    """Mb of clonal truth (planted events are subclonal truth, so they are not in it)."""
    t = ev._present(truth)
    t = t[ev._is_clonal_truth(t)]
    return float((t["end"] - t["start"]).sum()) / 1e6


def _design(task: dict) -> dict:
    return {k: v for k, v in task.items() if k not in ("exp",)}


def fit_cached(path, cfg: Config | None = None, oracle: bool = True, with_pieces: bool = False,
               covariate: str | None = None) -> dict:
    """Run the caller on a cached genome and score it. Returns {table: [rows]}.

    ``covariate``: name of a cached covariate track (for example "rt_0.9") given to the
    caller as --covariates would be (V9 genomes only)."""
    t0 = time.perf_counter()
    c = load(path)
    task = c["task"]
    cfg = cfg or Config()
    res = as_result(c)
    edf = c["events"]
    cov = None
    if covariate is not None and c.get("covariates") is not None:
        cov = c["covariates"][["chrom", "start", "end", covariate]]
    try:
        chain = ev.run_chain(res, cfg, covariates=cov)
    except Exception as e:  # noqa: BLE001 - crashes are results
        row = dict(_design(task), status="error", error=f"{type(e).__name__}: {e}")
        return {f"{task['exp']}_genomes": [row]}
    fr = chain["fr"]
    fm = ev.fit_metrics(fr, c["params"])
    row = dict(_design(task), status="nonaberrant" if "nonaberrant" in fr.flags else "ok", error="")
    row.update(fm)
    row.update(kappa=chain["noise"]["kappa"], phi_b=chain["noise"]["phi_b"],
               timing_sd_realised=c["params"].get("timing_sd_realised", np.nan),
               n_bursts=c["params"].get("n_bursts", 0), **c.get("extra", {}))
    for k in ("sigma_wave", "sigma_wave_lag", "sigma_wave_seg", "sigma_wave_lag_chromosome", "sigma_wave_lag_segment", "flip_frac_est"):
        row[k] = chain["noise"].get(k, np.nan)
    cinfo = chain["bins"].attrs.get("covariates")
    if cinfo:
        for k, v in cinfo["slopes"].items():
            row[f"cov_slope_{k}"] = v
        row["cov_r2"] = cinfo["variance_explained"]
    gm = ev.genome_metrics(fr.calls, c["truth"], cfg, exclude=edf)
    row.update(gm)
    row["mb_clonal_truth"] = clonal_mb(c["truth"])
    row.update(false_subclonal_by_evidence(fr.calls, c["truth"], cfg, exclude=edf))
    sols = fr.solutions
    for k in range(3):
        if k < len(sols):
            s = sols.iloc[k]
            row.update({f"sol{k + 1}_purity": s["purity"], f"sol{k + 1}_ploidy": s["ploidy"],
                        f"sol{k + 1}_distance": s["distance"], f"sol{k + 1}_frac_subclonal": s["frac_subclonal"],
                        f"sol{k + 1}_flags": s["flags"]})
    from . import depth_stats as ds
    from . import phasing_stats as ps
    row.update(ds.gc_wave_corr(chain["bins"], chain["segs"]))
    if task.get("purity") == 1.0:
        row.update(ps.minority_by_cut(c["hap"], chain["segs"], c["truth"]))
        row.update({f"{k}_10mb": v for k, v in
                    ps.minority_by_cut(c["hap"], chain["segs"], c["truth"], min_seg=10_000_000).items()})
        row.update({f"ph_{k}": v for k, v in ps.phasing_stats(c["hap"], c["truth"], chain["pieces"]).items()})
        row.update({f"st_{k}": v for k, v in ps.stretch_stats(c["hap"], chain["segs"], c["truth"]).items()})
    out = {f"{task['exp']}_genomes": [row]}
    orc = None
    if oracle:
        orc = ev.run_oracle(chain, c["params"], cfg)
        go = ev.genome_metrics(orc.calls, c["truth"], cfg, exclude=edf)
        row["or_mb_subclonal_fp"] = go["mb_subclonal_fp"]
        row.update({f"or_{k}": v for k, v in false_subclonal_by_evidence(orc.calls, c["truth"], cfg,
                                                                           exclude=edf).items()})
    if edf is not None:
        erows = []
        for _, e in edf.iterrows():
            r = dict(_design(task), status=row["status"], error="")
            r.update({k: e[k] for k in ("type", "ccf", "length_mb", "copy", "chrom", "start", "end")})
            r.update({k: fm[k] for k in ("purity_hat", "ploidy_hat", "true_ploidy", "d_purity", "d_ploidy",
                                         "fit_ok", "fit_class", "truth_rank")})
            r.update(ev.event_metrics(fr.calls, e, cfg))
            if orc is not None:
                r.update(ev.event_metrics(orc.calls, e, cfg, prefix="or_"))
            erows.append(r)
        out[f"{task['exp']}_events"] = erows
    t1 = time.perf_counter()
    row.update(t_segment=chain["t_segment"], t_fit=chain["t_fit"], t_task=t1 - t0,
               t_simulate=c.get("t_simulate", np.nan))
    if with_pieces:
        out["_chain"] = chain
    return out


def run_task(task: dict, cache_dir: Path | None = None, cfg: Config | None = None) -> dict:
    """Build (if needed) and fit one task; the runner used by run_benchmarks.py."""
    t0 = time.perf_counter()
    try:
        path = build(task, cache_dir)
        out = fit_cached(path, cfg)
    except Exception as e:  # noqa: BLE001
        out = {f"{task['exp']}_genomes": [dict(_design(task), status="error", error=f"{type(e).__name__}: {e}")]}
    dt = time.perf_counter() - t0
    for rows in out.values():
        for r in rows:
            r.setdefault("error", "")
            r["t_task"] = dt
    return out


def with_config(cfg: Config | None = None, **overrides) -> Config:
    return replace(cfg or Config(), **overrides)
