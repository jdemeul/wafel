"""End-to-end wafel run: count -> normalise -> segment -> fit and call -> rephase -> write.

Two entry points:

* :func:`run` starts from BAM/CRAM files (tumour, optional matched normal) and calls
  :func:`wafel.count.count_bam` first.
* :func:`run_from_tables` starts from count tables (``bins``, ``hap`` and optionally the
  normal's ``bins``), as written by ``wafel count`` or produced by
  :func:`wafel.simulate.simulate`.

Tumour-only mode is simply "no normal": nothing in the model needs one (docs/DESIGN.md
section 5). :func:`write_outputs` writes the files whose names the Nextflow module
expects. Every step is timed and logged on the ``wafel`` logger; warnings raised while
running are recorded in ``RunResult.info["warnings"]`` (and re-issued afterwards).
"""
from __future__ import annotations

import contextlib
import dataclasses
import datetime as _dt
import importlib.metadata
import logging
import math
import platform
import shlex
import sys
import time
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterator

import pandas as pd

from . import __version__, count, fit, io, normalise, rephase, segment
from .fit import FitResult
from .schema import CALL_COLUMNS, SEGMENT_COLUMNS, SOLUTION_COLUMNS, Config

log = logging.getLogger("wafel")

#: packages whose versions are recorded in run.json
RECORDED_PACKAGES = ("numpy", "scipy", "pandas", "pysam", "numba", "matplotlib")
#: valid values of an explicit sex
SEXES = ("XX", "XY")
#: valid values of Config.het_source
HET_SOURCES = ("tumour", "normal")
#: flags of the chosen solution that end a run with a warning: on the real matched
#: mixtures of COLO829 and HG008 (wafel 0.2.0) every one of 7 wrong fits carried one of
#: them, and 11 of 43 right fits did
WARN_FIT_FLAGS = ("ambiguous", "mostly_subclonal", "alt_lower_ploidy_subclonal",
                  "alt_lower_ploidy_subclonal_x3", "alt_higher_ploidy_explains_subclonal")
#: suffixes of the output files (a contract with nextflow/modules/local/wafel/main.nf)
OUTPUT_SUFFIXES = {
    "bins": ".bins.tsv.gz",
    "hap": ".hap.tsv.gz",
    "normal_bins": ".normal.bins.tsv.gz",
    "segments": ".segments.tsv",
    "solutions": ".solutions.tsv",
    "alternatives": ".alternatives.tsv",
    "phaselets": ".phaselets.tsv.gz",
    "run_json": ".run.json",
    "profile_png": ".profile.png",
    "sunrise_png": ".sunrise.png",
    "lattice_png": ".lattice.png",
}


# --------------------------------------------------------------------------- #
# result container
# --------------------------------------------------------------------------- #
@dataclass
class RunResult:
    """Everything a run produces (tables in memory; see :func:`write_outputs`)."""

    bins: pd.DataFrame                 # normalised tumour bins (BINS + expected, ratio, mask)
    hap: pd.DataFrame                  # per (bin, phase set) haplotagged molecules
    normal_bins: pd.DataFrame | None   # matched normal's raw bins (None tumour-only)
    calls: pd.DataFrame                # SEGMENT_COLUMNS + CALL_COLUMNS of the chosen solution
    pieces: pd.DataFrame               # phaselet pieces keyed to the calls' segment ids
    solutions: pd.DataFrame            # ranked purity/ploidy solutions
    alternatives: pd.DataFrame         # other two-state fits of subclonal segments
    phaselets: pd.DataFrame            # rephase output (rephase.PHASELET_COLUMNS)
    fit: FitResult
    noise: dict
    qc: dict                           # count QC: {"tumour": {...}, "normal": {...}}
    sex: str
    info: dict = field(default_factory=dict)   # run metadata written to run.json


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
class _Timer:
    """Times and logs named steps into a dict."""

    def __init__(self, timings: dict[str, float]):
        self.timings = timings

    @contextlib.contextmanager
    def step(self, name: str, what: str) -> Iterator[None]:
        log.info("%s ...", what)
        t0 = time.perf_counter()
        yield
        dt = time.perf_counter() - t0
        self.timings[name] = round(self.timings.get(name, 0.0) + dt, 3)
        log.info("%s done in %.1f s", what, dt)


@contextlib.contextmanager
def _capture_warnings(sink: list[str]) -> Iterator[None]:
    """Record warnings raised inside the block into ``sink`` (as 'Category: message'),
    log them, and re-issue them after the block so callers still see them."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield
    for w in caught:
        text = f"{w.category.__name__}: {w.message}"
        if text not in sink:
            sink.append(text)
            log.warning("%s", w.message)
    for w in caught:
        warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)


def _versions() -> dict[str, str | None]:
    out: dict[str, str | None] = {"wafel": __version__, "python": platform.python_version()}
    for p in RECORDED_PACKAGES:
        try:
            out[p] = importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:
            out[p] = None
    return out


def _file_info(path: str | Path | None) -> dict | None:
    if path is None:
        return None
    p = Path(path)
    if not p.exists():
        return {"path": str(p), "exists": False}
    st = p.stat()
    return {"path": str(p.resolve()), "size": st.st_size,
            "mtime": _dt.datetime.fromtimestamp(st.st_mtime, _dt.timezone.utc).isoformat()}


def _config_overrides(cfg: Config) -> dict[str, dict[str, Any]]:
    """Config fields that differ from the defaults: {field: {value, default}}."""
    cur, ref = io.to_jsonable(cfg.to_dict()), io.to_jsonable(Config().to_dict())
    return {k: {"value": v, "default": ref.get(k)} for k, v in cur.items() if ref.get(k) != v}


def _clean_json(obj: Any) -> Any:
    """JSON-safe copy: NaN / inf become None (strict JSON has no NaN)."""
    obj = io.to_jsonable(obj)

    def walk(x):
        if isinstance(x, float) and not math.isfinite(x):
            return None
        if isinstance(x, dict):
            return {str(k): walk(v) for k, v in x.items()}
        if isinstance(x, list):
            return [walk(v) for v in x]
        return x
    return walk(obj)


def read_bed_intervals(path: str | Path) -> pd.DataFrame:
    """Intervals (chrom, start, end) of a BED file, plain or gzipped (e.g. a blacklist)."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"BED file not found: {path}")
    rows = []
    with io._open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                raise ValueError(f"{path}: BED line with fewer than 3 columns: {line[:80]!r}")
            rows.append((f[0], int(f[1]), int(f[2])))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    df["chrom"] = df["chrom"].astype(str)
    return df


def _as_breakpoints(x) -> tuple[pd.DataFrame | None, str | None]:
    if x is None:
        return None, None
    if isinstance(x, pd.DataFrame):
        return x, None
    return io.read_breakpoints(x), str(x)


def _as_pon(x) -> tuple[pd.DataFrame | None, str | None]:
    if x is None:
        return None, None
    if isinstance(x, pd.DataFrame):
        df = x
        src = None
    else:
        if not Path(x).exists():
            raise FileNotFoundError(f"panel of normals not found: {x}")
        df, src = io.read_table(x), str(x)
    missing = [c for c in ("chrom", "start", "end", "expected") if c not in df.columns]
    if missing:
        raise ValueError(f"panel of normals lacks columns {missing}")
    return df, src


def _as_blacklist(x) -> tuple[pd.DataFrame | None, str | None]:
    if x is None:
        return None, None
    if isinstance(x, pd.DataFrame):
        return x, None
    return read_bed_intervals(x), str(x)


def _resolve_sex(sex: str | None, cfg: Config, bins: pd.DataFrame,
                 normal_bins: pd.DataFrame | None) -> tuple[str, str]:
    """Explicit argument > cfg.sex (unless 'auto') > inferred from depth and tags."""
    if sex is not None and sex != "auto":
        if sex not in SEXES:
            raise ValueError(f"sex must be one of {SEXES} or 'auto', not {sex!r}")
        return sex, "argument"
    if cfg.sex != "auto":
        if cfg.sex not in SEXES:
            raise ValueError(f"cfg.sex must be one of {SEXES} or 'auto', not {cfg.sex!r}")
        return cfg.sex, "config"
    src = "inferred_from_normal" if normal_bins is not None else "inferred_from_tumour"
    return normalise.infer_sex(bins, normal_bins), src


def _resolve_het_source(het_source: str | None, normal_present: bool) -> tuple[str, str]:
    """Explicit argument > the mode: tumour-only -> "tumour"; with a normal -> "normal"
    (assumes the phased VCF was called in the normal, as in LRSomatic)."""
    if het_source is not None:
        if het_source not in HET_SOURCES:
            raise ValueError(f"het_source must be one of {HET_SOURCES}, not {het_source!r}")
        return het_source, "argument"
    return ("normal" if normal_present else "tumour"), "mode"


def run_warnings(fit_flags, noise: dict, cfg: Config) -> list[str]:
    """Messages for the warnings that end a run (see :data:`WARN_FIT_FLAGS`).

    One for the flags of the chosen solution that mean another listed solution may be
    the right one, and one when the raw depth overdispersion ``kappa_raw`` is below 1
    (it is floored at ``cfg.kappa_min``, 1 by default): sampling alone cannot give less than
    Poisson noise; on real data it happened when the normal shared reads with the tumour.
    """
    out = []
    hit = [f for f in WARN_FIT_FLAGS if f in set(fit_flags)]
    if hit:
        out.append(f"the chosen purity/ploidy solution is flagged {', '.join(hit)}: another listed "
                   f"solution may be the right one; compare the listed solutions in solutions.tsv "
                   f"(README: Choosing between purity/ploidy solutions)")
    fs = noise.get("flip_frac_est")
    if getattr(cfg, "systematic_allowance", False) and fs is not None and math.isfinite(float(fs)):
        from .subclonal import flip_frac_of
        setting = flip_frac_of(cfg)
        if float(fs) > 2.0 * setting:
            out.append(f"the share of tagged molecules with switched-looking labels is {float(fs):.3g}, "
                       f"more than twice flip_frac = {setting:g}: haplotype fractions may be pulled "
                       f"towards 0.5 beyond the allowance (consider switch_rate, or a larger flip_frac)")
    k = noise.get("kappa_raw")
    if k is not None and math.isfinite(float(k)) and float(k) < 1.0:
        used = noise.get("kappa", max(float(k), cfg.kappa_min))
        out.append(f"raw depth overdispersion kappa = {float(k):.3g} is below 1 (less than sampling "
                   f"noise; kappa_min = {cfg.kappa_min:g}, the fit used {float(used):.3g}); check that "
                   f"the tumour and normal BAMs do not share reads")
    return out


def _as_covariates(x) -> tuple[pd.DataFrame | None, str | None]:
    if x is None:
        return None, None
    if isinstance(x, pd.DataFrame):
        return x, None
    return io.read_covariates(x), str(x)


def segment_tables(bins: pd.DataFrame, hap: pd.DataFrame, cfg: Config, *, normal_bins=None, pon=None,
                   blacklist=None, breakpoints=None, sex: str = "XX", covariates=None,
                   timer: "_Timer | None" = None) -> tuple[pd.DataFrame, dict, pd.DataFrame, pd.DataFrame]:
    """Everything before the fit: (normalised bins, noise, segments, pieces).

    normalise -> estimate_noise -> segment; with ``cfg.covariate_refit`` then
    :func:`normalise.covariate_refit` on the first segments (GC over 1 Mb and the
    columns of ``covariates``, a (chrom, start, end, ...) table), estimate_noise and
    segment again. With ``cfg.systematic_allowance`` the noise record gets the depth
    wave estimates of :func:`normalise.estimate_waves` on the final segments.
    The benchmarks call this too, so that they fit what a run fits.
    """
    timer = timer or _Timer({})
    with timer.step("normalise", "normalising depth"):
        nbins = normalise.normalise(bins, normal_bins=normal_bins, pon=pon, cfg=cfg, blacklist=blacklist)
    with timer.step("noise", "estimating noise"):
        noise = normalise.estimate_noise(nbins, hap, cfg)
    with timer.step("segment", "segmenting"):
        segs, pieces = segment.segment(nbins, hap, cfg, breakpoints=breakpoints, noise=noise, sex=sex)
    if cfg.covariate_refit:
        cov_bins = normalise.bin_covariates(nbins, covariates) if covariates is not None else None
        with timer.step("covariates", "refitting depth covariates within segments"):
            nbins = normalise.covariate_refit(nbins, segs, cfg, cov_bins)
        c = nbins.attrs["covariates"]
        log.info("covariates within segments: %s (variance explained %s, %d windows)",
                 ", ".join(f"{k} {c['slopes'][k]:+.3g} +/- {c['se'][k]:.2g}" for k in c["names"]) or "none",
                 "n/a" if not math.isfinite(c["variance_explained"]) else f"{c['variance_explained']:.2f}",
                 c["n_windows"])
        with timer.step("noise", "estimating noise"):
            noise = normalise.estimate_noise(nbins, hap, cfg)
        with timer.step("segment", "segmenting"):
            segs, pieces = segment.segment(nbins, hap, cfg, breakpoints=breakpoints, noise=noise, sex=sex)
    elif covariates is not None:
        warnings.warn("--covariates is ignored with covariate_refit off", UserWarning, stacklevel=2)
    if cfg.systematic_allowance:
        noise = dict(noise, **normalise.estimate_waves(nbins, segs, noise, cfg.wave_lag_pairs),
                     **normalise.estimate_flip_share(nbins, hap))
    return nbins, noise, segs, pieces


def _check_bam(path, reference) -> None:
    af = count._open_alignments(str(path), None if reference is None else str(reference))
    af.close()


# --------------------------------------------------------------------------- #
# the table-level pipeline
# --------------------------------------------------------------------------- #
def _run_tables(bins, hap, *, normal_bins, cfg, breakpoints, pon, blacklist, purity, ploidy,
                sex, qc, het_source, timer: _Timer, info: dict, covariates=None) -> RunResult:
    bp_df, bp_src = _as_breakpoints(breakpoints)
    cov_df, cov_src = _as_covariates(covariates)
    pon_df, pon_src = _as_pon(pon)
    bl_df, bl_src = _as_blacklist(blacklist)
    info["mode"] = "tumour_only" if normal_bins is None else "tumour_normal"
    log.info("mode: %s", info["mode"].replace("_", "-"))
    hs, hs_src = _resolve_het_source(het_source, normal_bins is not None)
    cfg = dataclasses.replace(cfg, het_source=hs)
    info["config"] = io.to_jsonable(cfg.to_dict())
    info["het_source"] = {"value": hs, "source": hs_src}
    log.info("phased hets taken as called in the %s (%s)", hs,
             "given" if hs_src == "argument" else "from the mode")

    with timer.step("sex", "determining sex"):
        sex_val, sex_src = _resolve_sex(sex, cfg, bins, normal_bins)
    log.info("sex: %s (%s)", sex_val, sex_src.replace("_", " "))
    nbins, noise, segs, pieces = segment_tables(bins, hap, cfg, normal_bins=normal_bins, pon=pon_df,
                                                blacklist=bl_df, breakpoints=bp_df, sex=sex_val,
                                                covariates=cov_df, timer=timer)
    log.info("noise: kappa = %.3g, phi_b = %.3g (rho_bb prior %.3g)%s", noise["kappa"],
             noise.get("phi_b", float("nan")), noise["rho_bb"],
             f", sigma_wave = {noise['sigma_wave']:.3g}" if "sigma_wave" in noise else "")
    log.info("%d segments, %d pieces", len(segs), len(pieces))
    with timer.step("fit", "fitting purity/ploidy and calling"):
        res = fit.fit_and_call(segs, pieces, noise, cfg, purity=purity, ploidy=ploidy)
    log.info("purity %.3f, ploidy %.2f, psi %.2f%s", res.rho, res.ploidy, res.psi,
             f" [{';'.join(res.flags)}]" if res.flags else "")
    with timer.step("rephase", "orienting and stitching phaselets"):
        ph = rephase.rephase(res.calls, res.pieces, noise, cfg)
    log.info("%d of %d pieces confidently oriented, %d haplotype blocks",
             ph.attrs["n_confident"], ph.attrs["n_pieces"], ph.attrs["n_blocks"])

    calls = res.calls
    calls = calls[[c for c in SEGMENT_COLUMNS + CALL_COLUMNS if c in calls.columns]
                  + [c for c in calls.columns if c not in SEGMENT_COLUMNS + CALL_COLUMNS]]
    w = calls["n_bins"].to_numpy(float)
    sub = (calls["call"] == "subclonal").to_numpy()
    best = res.solutions.iloc[0].to_dict() if len(res.solutions) else {}
    overrides: dict[str, Any] = {}
    if purity is not None:
        overrides["purity"] = float(purity)
    if ploidy is not None:
        overrides["ploidy"] = float(ploidy)
    if sex_src in ("argument", "config"):
        overrides["sex"] = {"value": sex_val, "source": sex_src}
    if hs_src == "argument":
        overrides["het_source"] = hs
    cfg_over = _config_overrides(cfg)
    cfg_over.pop("het_source", None)   # reported above (argument) or set by the mode
    if cfg_over:
        overrides["config"] = cfg_over
    blocks = rephase.block_spans(ph)
    for msg in run_warnings(res.flags, noise, cfg):  # logged when the run's capture ends
        warnings.warn(msg, UserWarning, stacklevel=2)
    info.update(
        sex=sex_val, sex_source=sex_src,
        purity=res.rho, ploidy=res.ploidy, psi=res.psi, fit_flags=list(res.flags),
        solution=best, n_solutions=int(len(res.solutions)),
        n_segments=int(len(calls)),
        frac_subclonal=float(w[sub].sum() / w.sum()) if w.sum() > 0 else 0.0,
        segmentation=dict(segs.attrs),
        phasing=dict(ph.attrs, block_n50=rephase.n50(blocks["length"]),
                     piece_n50=rephase.n50((ph["end"] - ph["start"]).to_numpy())),
        overrides=overrides,
        inputs_used=dict(breakpoints=bp_src or (None if bp_df is None else "<table>"),
                         n_breakpoints=None if bp_df is None else int(len(bp_df)),
                         pon=pon_src or (None if pon_df is None else "<table>"),
                         blacklist=bl_src or (None if bl_df is None else "<table>"),
                         covariates=cov_src or (None if cov_df is None else "<table>")),
        normalisation=dict(nbins.attrs),
    )
    return RunResult(bins=nbins, hap=hap, normal_bins=normal_bins, calls=calls.reset_index(drop=True),
                     pieces=res.pieces, solutions=res.solutions, alternatives=res.alternatives,
                     phaselets=ph, fit=res, noise=noise, qc=qc or {}, sex=sex_val, info=info)


def _base_info(cfg: Config, command_line: list[str] | str | None) -> dict:
    if command_line is None:
        command_line = sys.argv
    cl = command_line if isinstance(command_line, str) else shlex.join([str(x) for x in command_line])
    return {"wafel_version": __version__, "versions": _versions(), "command_line": cl,
            "started": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
            "config": io.to_jsonable(cfg.to_dict()), "timings": {}, "warnings": []}


def run_from_tables(bins: pd.DataFrame, hap: pd.DataFrame, *, normal_bins: pd.DataFrame | None = None,
                    cfg: Config | None = None, breakpoints=None, pon=None, blacklist=None,
                    purity: float | None = None, ploidy: float | None = None,
                    sex: str | None = None, qc: dict | None = None,
                    het_source: str | None = None, covariates=None,
                    command_line: list[str] | str | None = None) -> RunResult:
    """Everything after counting: normalise, segment, fit and call, rephase.

    Parameters
    ----------
    bins, hap : count tables (``schema.BINS_COLUMNS``, ``schema.HAP_COLUMNS``).
    normal_bins : the matched normal's bins (same bins as ``bins``); None = tumour-only.
    cfg : :class:`Config`; default ``Config()``.
    breakpoints : SV breakpoints, a (chrom, pos) table or a VCF/BED path.
    pon : panel of normals, a (chrom, start, end, expected) table or a TSV path.
    blacklist : regions to mask, a (chrom, start, end) table or a BED path.
    purity, ploidy : manual overrides (either or both; see ``fit.fit_and_call``).
    sex : "XX" / "XY"; None or "auto" uses ``cfg.sex`` unless that is "auto", in which
        case it is inferred with ``normalise.infer_sex``.
    qc : count QC to carry into the result (e.g. ``{"tumour": qc_dict}``).
    het_source : "tumour" | "normal": where the phased hets were called (sets
        ``cfg.het_source``). Default from the mode: "tumour" without a normal, "normal"
        with one (LRSomatic phases the normal's germline calls).
    covariates : a (chrom, start, end, values...) table or a TSV path of depth covariates
        (for example replication timing), fitted within segments with
        ``cfg.covariate_refit`` (see :func:`segment_tables`).
    command_line : recorded in run.json (default ``sys.argv``).
    """
    cfg = cfg or Config()
    info = _base_info(cfg, command_line)
    timer = _Timer(info["timings"])
    t0 = time.perf_counter()
    with _capture_warnings(info["warnings"]):
        out = _run_tables(bins, hap, normal_bins=normal_bins, cfg=cfg, breakpoints=breakpoints,
                          pon=pon, blacklist=blacklist, purity=purity, ploidy=ploidy, sex=sex,
                          qc=qc, het_source=het_source, timer=timer, info=info, covariates=covariates)
    info["timings"]["total"] = round(time.perf_counter() - t0, 3)
    return out


def run(tumour_bam, *, reference=None, vcf=None, normal_bam=None, breakpoints=None, outdir=".",
        prefix="sample", threads=1, cfg=None, purity=None, ploidy=None, sex=None, pon=None,
        blacklist=None, plots=True, contigs=None, tag_mode="auto", het_source=None,
        vcf_pass_only=True, covariates=None, command_line: list[str] | str | None = None) -> RunResult:
    """Count BAM(s), run the table pipeline and write all outputs to ``outdir``.

    ``normal_bam=None`` is tumour-only mode. ``vcf`` is the phased VCF used to haplotag
    reads and to count phased hets (``tag_mode``: "auto" | "tags" | "vcf"; "auto" votes
    over the VCF when one is given and uses the BAM's HP/PS tags only without one); with
    ``vcf_pass_only`` only records with FILTER PASS or '.' are
    used. ``het_source`` as in :func:`run_from_tables`. All inputs are checked before
    any counting starts.
    """
    cfg = cfg or Config()
    if tag_mode not in ("auto", "tags", "vcf"):
        raise ValueError(f"tag_mode must be 'auto', 'tags' or 'vcf', not {tag_mode!r}")
    if tag_mode == "vcf" and vcf is None:
        raise ValueError("tag_mode 'vcf' needs a phased VCF (--vcf)")
    if (purity is None) != (ploidy is None):
        log.info("only one of purity/ploidy given; the other is fitted")
    for name, p in (("reference", reference), ("VCF", vcf), ("breakpoints", breakpoints),
                    ("panel of normals", pon), ("blacklist", blacklist), ("covariate table", covariates)):
        if p is not None and not isinstance(p, pd.DataFrame) and not Path(p).exists():
            raise FileNotFoundError(f"{name} not found: {p}")
    if reference is not None and not Path(str(reference) + ".fai").exists():
        raise FileNotFoundError(f"{reference}: FASTA index (.fai) missing; run `samtools faidx {reference}`")
    _check_bam(tumour_bam, reference)
    if normal_bam is not None:
        _check_bam(normal_bam, reference)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    info = _base_info(cfg, command_line)
    info["inputs"] = {k: _file_info(v) for k, v in dict(
        tumour_bam=tumour_bam, normal_bam=normal_bam, reference=reference, vcf=vcf,
        breakpoints=None if isinstance(breakpoints, pd.DataFrame) else breakpoints,
        pon=None if isinstance(pon, pd.DataFrame) else pon,
        blacklist=None if isinstance(blacklist, pd.DataFrame) else blacklist).items()}
    info["tag_mode_requested"] = tag_mode
    info["vcf_pass_only"] = bool(vcf_pass_only)
    info["threads"] = int(threads)
    timer = _Timer(info["timings"])
    t0 = time.perf_counter()
    with _capture_warnings(info["warnings"]):
        with timer.step("count_tumour", f"counting tumour {tumour_bam}"):
            bins, hap, qc_t = count.count_bam(tumour_bam, reference=reference, vcf=vcf, cfg=cfg,
                                              contigs=contigs, threads=threads, tag_mode=tag_mode,
                                              vcf_pass_only=vcf_pass_only)
        log.info("tumour: %.0f molecules, mean depth %.1f, tagged fraction %s (%s)",
                 qc_t["n_molecules"], qc_t["mean_depth"] or 0.0,
                 "n/a" if qc_t["tagged_fraction"] is None else f"{qc_t['tagged_fraction']:.2f}",
                 qc_t["tag_mode"])
        qc = {"tumour": qc_t}
        normal_bins = None
        if normal_bam is not None:
            used = list(pd.unique(bins["chrom"]))
            with timer.step("count_normal", f"counting normal {normal_bam}"):
                normal_bins, _, qc_n = count.count_bam(normal_bam, reference=reference, vcf=vcf,
                                                       cfg=cfg, contigs=used, threads=threads,
                                                       tag_mode=tag_mode, vcf_pass_only=vcf_pass_only)
            qc["normal"] = qc_n
        out = _run_tables(bins, hap, normal_bins=normal_bins, cfg=cfg, breakpoints=breakpoints,
                          pon=pon, blacklist=blacklist, purity=purity, ploidy=ploidy, sex=sex,
                          qc=qc, het_source=het_source, timer=timer, info=info, covariates=covariates)
    info["timings"]["total_before_writing"] = round(time.perf_counter() - t0, 3)
    # outside the capture: the warnings above are in info["warnings"] before run.json is
    # written (write_outputs captures the warnings of the plots itself)
    write_outputs(out, outdir, prefix, plots=plots, _timer=timer)
    return out


# --------------------------------------------------------------------------- #
# outputs
# --------------------------------------------------------------------------- #
def _plots(result: RunResult, paths: dict[str, Path], prefix: str) -> None:
    """Draw the three figures; a failing figure is logged and recorded, not fatal."""
    try:
        from . import plot  # matplotlib is imported only here
    except ImportError as e:
        warnings.warn(f"plots skipped: cannot import wafel.plot ({e})", stacklevel=2)
        return

    f = result.fit
    jobs = {
        "profile_png": lambda p: plot.plot_profile(result.bins, result.hap, result.calls, result.pieces,
                                                   result.phaselets, purity=f.rho, ploidy=f.ploidy,
                                                   title=prefix, path=p),
        "sunrise_png": lambda p: plot.plot_sunrise(f.distance, f.rho_axis, f.psi_axis, f.solutions, path=p),
        "lattice_png": lambda p: plot.plot_lattice(result.calls, f.rho, f.psi, path=p),
    }
    for key, job in jobs.items():
        try:
            job(paths[key])
        except Exception as e:  # noqa: BLE001 - a figure must not sink a finished run
            warnings.warn(f"{paths[key].name} not drawn: {type(e).__name__}: {e}", stacklevel=2)


def output_paths(outdir: str | Path, prefix: str) -> dict[str, Path]:
    """Paths of every output file for ``prefix`` in ``outdir``."""
    outdir = Path(outdir)
    return {k: outdir / f"{prefix}{s}" for k, s in OUTPUT_SUFFIXES.items()}


def write_outputs(result: RunResult, outdir: str | Path, prefix: str, plots: bool = True,
                  _timer: _Timer | None = None) -> dict[str, str]:
    """Write all tables, plots and run.json; returns {kind: path} of files written.

    Files (names are a contract with the Nextflow module): ``{prefix}.bins.tsv.gz``
    (normalised bins), ``.hap.tsv.gz``, ``.normal.bins.tsv.gz`` (with a normal),
    ``.segments.tsv`` (the calls), ``.solutions.tsv``, ``.alternatives.tsv``,
    ``.phaselets.tsv.gz``, ``.run.json`` and, with ``plots``, ``.profile.png``,
    ``.sunrise.png`` and ``.lattice.png``.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = output_paths(outdir, prefix)
    timer = _timer or _Timer(result.info.setdefault("timings", {}))
    written: dict[str, str] = {}
    with timer.step("write_tables", f"writing tables to {outdir}"):
        tables = {"bins": result.bins, "hap": result.hap, "segments": result.calls,
                  "solutions": result.solutions, "alternatives": result.alternatives,
                  "phaselets": result.phaselets}
        if result.normal_bins is not None:
            tables["normal_bins"] = result.normal_bins
        for key, df in tables.items():
            io.write_table(df, paths[key])
            written[key] = str(paths[key])
    if plots:
        with timer.step("plots", "drawing plots"):
            sink = result.info.setdefault("warnings", [])
            with _capture_warnings(sink):
                _plots(result, paths, prefix)
        for key in ("profile_png", "sunrise_png", "lattice_png"):
            if paths[key].exists():
                written[key] = str(paths[key])
    doc = dict(result.info)
    doc.update(noise=result.noise, qc=result.qc, outputs=dict(written, run_json=str(paths["run_json"])),
               finished=_dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"))
    doc["solutions"] = result.solutions[[c for c in SOLUTION_COLUMNS if c in result.solutions.columns]]
    io.write_json(_clean_json(doc), paths["run_json"])
    written["run_json"] = str(paths["run_json"])
    log.info("wrote %d files to %s", len(written), outdir)
    return written
