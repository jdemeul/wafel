"""Command-line interface: ``wafel run | count | fit | plot | simulate``.

User errors (missing files or indices, inconsistent options, bad values) end with a
one-line ``wafel: error: ...`` message on stderr and exit status 1; argparse usage
errors exit with status 2.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import logging
import sys
from pathlib import Path
from typing import Any

from . import __version__
from .schema import Config

log = logging.getLogger("wafel")

#: exit status for user errors detected after argument parsing
EXIT_USER_ERROR = 1
#: genomes with pseudo-autosomal region tables; "mini" is the simulator's test genome
GENOMES = ("hg38", "hs1", "hg19", "mini")

#: threshold flags mapped onto Config fields: (flag, field, type, help)
THRESHOLD_FLAGS = [
    ("--bin-size", "bin_size", int, "bin width in bp"),
    ("--min-mapq", "min_mapq", int, "alignments below this MAPQ count only as low-MAPQ"),
    ("--seg-penalty", "seg_penalty", float, "multiplier on the pass-2 segmentation penalty"),
    ("--margin-baf", "margin_baf", float, "equivalence margin on the haplotype fraction"),
    ("--margin-r", "margin_r", float, "relative equivalence margin on the depth ratio"),
    ("--fdr", "fdr", float, "level at which segments are called subclonal"),
    ("--tau-min", "tau_min", float, "smallest reported subclonal cell fraction"),
    ("--normal-mode", "normal_mode", str, "use of a matched normal: 'ratio' or 'mask'"),
]


#: help of --tag-mode (run and count)
TAG_MODE_HELP = ("haplotypes from the BAM's HP/PS tags ('tags'), from a vote over the phased hets of "
                 "--vcf ('vcf'), or 'auto' (default): the vote when --vcf is given, else the tags "
                 "if the BAM has them. 'tags' with --vcf restores the choice of wafel 0.2.0")


#: reasons for the Config fields that carry no docstring in schema.py
CONFIG_NOTES = {
    "purity_range": "Purity search range (ASCAT's default range).",
    "ploidy_range": "Ploidy search range; psi is searched 0.5 wider on both sides.",
    "purity_step": "Purity grid step of the ASCAT-style search (refined afterwards).",
    "psi_step": "psi grid step of the ASCAT-style search (refined afterwards).",
    "sex": "'XX', 'XY' or 'auto' (inferred from X/Y depth and haplotagging).",
    "genome": "Assembly, for pseudo-autosomal regions: 'hg38', 'hs1', 'hg19' ('mini' for simulations).",
    "seed": "Random seed (reserved; the calls are deterministic).",
    "extra": "Free-form settings recorded in run.json; not used by the model.",
}


def config_reference() -> list[tuple[str, str, str]]:
    """(field, default, reason) for every :class:`Config` field, in declaration order.

    Reasons are the attribute docstrings in ``schema.py`` (read with ``ast``, so the
    README table generated from this cannot drift from the code), or ``CONFIG_NOTES``.
    """
    import ast
    import inspect

    from . import schema
    tree = ast.parse(inspect.getsource(schema.Config))
    body = tree.body[0].body
    docs: dict[str, str] = {}
    for node, nxt in zip(body, body[1:] + [None]):
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            if isinstance(nxt, ast.Expr) and isinstance(getattr(nxt, "value", None), ast.Constant) \
                    and isinstance(nxt.value.value, str):
                docs[node.target.id] = " ".join(nxt.value.value.split())
    rows = []
    for f in dataclasses.fields(Config):
        default = getattr(Config(), f.name)
        reason = docs.get(f.name) or CONFIG_NOTES.get(f.name, "")
        rows.append((f.name, repr(default), reason))
    return rows


def config_markdown() -> str:
    """The thresholds table of the README, generated from :class:`Config`."""
    lines = ["| name | default | reason |", "|---|---|---|"]
    for name, default, reason in config_reference():
        lines.append(f"| `{name}` | `{default}` | {reason.replace('|', '/')} |")
    return "\n".join(lines)


class UserError(Exception):
    """An error caused by the command line or the inputs; reported in one line."""


# --------------------------------------------------------------------------- #
# configuration
# --------------------------------------------------------------------------- #
def _load_config_file(path: str) -> dict:
    p = Path(path)
    if not p.exists():
        raise UserError(f"config file not found: {path}")
    try:
        data = json.loads(p.read_text())
    except json.JSONDecodeError as e:
        raise UserError(f"{path}: not valid JSON ({e})") from None
    if not isinstance(data, dict):
        raise UserError(f"{path}: expected a JSON object of Config fields")
    # accept a run.json's "config" block as well as a plain object
    if "config" in data and isinstance(data["config"], dict) and "bin_size" not in data:
        data = data["config"]
    return data


def build_config(args: argparse.Namespace) -> Config:
    """Config from defaults, then --config FILE.json, then explicit flags."""
    fields = {f.name: f for f in dataclasses.fields(Config)}
    values: dict[str, Any] = {}
    if getattr(args, "config", None):
        for k, v in _load_config_file(args.config).items():
            if k not in fields:
                raise UserError(f"{args.config}: unknown Config field {k!r}")
            default = getattr(Config(), k)
            if isinstance(default, tuple) and isinstance(v, list):
                v = tuple(v)
            values[k] = v
    for _flag, name, _typ, _help in THRESHOLD_FLAGS:
        v = getattr(args, name, None)
        if v is not None:
            values[name] = v
    if getattr(args, "genome", None) is not None:
        values["genome"] = args.genome
    cfg = Config(**values)
    if cfg.normal_mode not in ("ratio", "mask"):
        raise UserError(f"--normal-mode must be 'ratio' or 'mask', not {cfg.normal_mode!r}")
    if cfg.bin_size <= 0:
        raise UserError("--bin-size must be positive")
    if not 0 < cfg.fdr < 1:
        raise UserError("--fdr must be in (0, 1)")
    if not 0 <= cfg.tau_min < 0.5:
        raise UserError("--tau-min must be in [0, 0.5)")
    if cfg.parsimony_tiebreak not in ("down", "any", "off"):
        raise UserError(f"parsimony_tiebreak must be 'down', 'any' or 'off', not {cfg.parsimony_tiebreak!r}")
    if cfg.wave_lag_pairs not in ("chromosome", "segment"):
        raise UserError(f"wave_lag_pairs must be 'chromosome' or 'segment', not {cfg.wave_lag_pairs!r}")
    if cfg.genome not in GENOMES:
        raise UserError(f"genome must be one of {GENOMES}, not {cfg.genome!r}")
    return cfg


def _sex_arg(args) -> str | None:
    s = getattr(args, "sex", None)
    return None if s in (None, "auto") else s


def _het_source_arg(args, cfg: Config) -> str | None:
    """--het-source, else a het_source set in --config, else None (decided by the mode)."""
    if getattr(args, "het_source", None):
        return args.het_source
    if getattr(args, "config", None) and "het_source" in _load_config_file(args.config):
        return cfg.het_source
    return None


def _purity_ploidy(args) -> tuple[float | None, float | None]:
    pu, pl = args.purity, args.ploidy
    if (pu is None) != (pl is None):
        raise UserError("--purity and --ploidy must be given together")
    if pu is not None and not 0 < pu <= 1:
        raise UserError(f"--purity must be in (0, 1], got {pu}")
    if pl is not None and not pl > 0:
        raise UserError(f"--ploidy must be positive, got {pl}")
    return pu, pl


def _need_file(path: str | None, what: str) -> None:
    if path is not None and not Path(path).exists():
        raise UserError(f"{what} not found: {path}")


# --------------------------------------------------------------------------- #
# sub-commands
# --------------------------------------------------------------------------- #
def cmd_run(args: argparse.Namespace, argv: list[str]) -> int:
    from . import pipeline
    cfg = build_config(args)
    purity, ploidy = _purity_ploidy(args)
    for p, what in ((args.tumour_bam, "tumour BAM"), (args.normal_bam, "normal BAM"),
                    (args.vcf, "VCF"), (args.reference, "reference"),
                    (args.breakpoints, "breakpoints file"), (args.pon, "panel of normals"),
                    (args.blacklist, "blacklist"), (args.covariates, "covariate table")):
        _need_file(p, what)
    if args.tag_mode == "vcf" and args.vcf is None:
        raise UserError("--tag-mode vcf needs --vcf")
    res = pipeline.run(args.tumour_bam, reference=args.reference, vcf=args.vcf,
                       normal_bam=args.normal_bam, breakpoints=args.breakpoints, outdir=args.outdir,
                       prefix=args.prefix, threads=args.threads, cfg=cfg, purity=purity,
                       ploidy=ploidy, sex=_sex_arg(args), pon=args.pon, blacklist=args.blacklist,
                       plots=not args.no_plots, contigs=args.contigs, tag_mode=args.tag_mode,
                       het_source=_het_source_arg(args, cfg), vcf_pass_only=not args.vcf_all_filters,
                       covariates=args.covariates, command_line=["wafel"] + argv)
    _summary(res)
    return 0


def cmd_count(args: argparse.Namespace, argv: list[str]) -> int:
    from . import count, io
    cfg = build_config(args)
    for p, what in ((args.bam, "BAM"), (args.vcf, "VCF"), (args.reference, "reference")):
        _need_file(p, what)
    if args.tag_mode == "vcf" and args.vcf is None:
        raise UserError("--tag-mode vcf needs --vcf")
    bins, hap, qc = count.count_bam(args.bam, reference=args.reference, vcf=args.vcf, cfg=cfg,
                                    contigs=args.contigs, threads=args.threads, tag_mode=args.tag_mode,
                                    vcf_pass_only=not args.vcf_all_filters)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    io.write_table(bins, out / f"{args.prefix}.bins.tsv.gz")
    io.write_table(hap, out / f"{args.prefix}.hap.tsv.gz")
    qc = dict(qc, wafel_version=__version__, command_line=" ".join(["wafel"] + argv),
              config=io.to_jsonable(cfg.to_dict()))
    io.write_json(qc, out / f"{args.prefix}.count_qc.json")
    log.info("wrote %s.{bins.tsv.gz,hap.tsv.gz,count_qc.json} to %s", args.prefix, out)
    return 0


def cmd_fit(args: argparse.Namespace, argv: list[str]) -> int:
    from . import io, pipeline
    cfg = build_config(args)
    purity, ploidy = _purity_ploidy(args)
    for p, what in ((args.bins, "bins table"), (args.hap, "hap table"),
                    (args.normal_bins, "normal bins table"), (args.qc, "count QC file"),
                    (args.normal_qc, "normal count QC file"), (args.breakpoints, "breakpoints file"),
                    (args.pon, "panel of normals"), (args.blacklist, "blacklist"),
                    (args.covariates, "covariate table")):
        _need_file(p, what)
    bins = io.read_table(args.bins)
    hap = io.read_table(args.hap)
    normal_bins = io.read_table(args.normal_bins) if args.normal_bins else None
    qc = {}
    if args.qc:
        qc["tumour"] = json.loads(Path(args.qc).read_text())
    if args.normal_qc:
        qc["normal"] = json.loads(Path(args.normal_qc).read_text())
    res = pipeline.run_from_tables(bins, hap, normal_bins=normal_bins, cfg=cfg,
                                   breakpoints=args.breakpoints, pon=args.pon,
                                   blacklist=args.blacklist, purity=purity, ploidy=ploidy,
                                   sex=_sex_arg(args), qc=qc, het_source=_het_source_arg(args, cfg),
                                   covariates=args.covariates, command_line=["wafel"] + argv)
    res.info["inputs"] = {k: pipeline._file_info(v) for k, v in dict(
        bins=args.bins, hap=args.hap, normal_bins=args.normal_bins, qc=args.qc,
        normal_qc=args.normal_qc, breakpoints=args.breakpoints, pon=args.pon,
        blacklist=args.blacklist, covariates=args.covariates).items()}
    pipeline.write_outputs(res, args.outdir, args.prefix, plots=not args.no_plots)
    _summary(res)
    return 0


def cmd_plot(args: argparse.Namespace, argv: list[str]) -> int:
    from . import fit, io, pipeline
    try:
        from . import plot
    except ImportError as e:
        raise UserError(f"plotting needs matplotlib ({e})") from None
    d, p = Path(args.outdir), args.prefix
    paths = pipeline.output_paths(d, p)
    need = ("bins", "hap", "segments", "solutions", "phaselets", "run_json")
    for k in need:
        _need_file(str(paths[k]), f"{k} output")
    run_info = json.loads(paths["run_json"].read_text())
    cfg = Config(**{k: (tuple(v) if isinstance(getattr(Config(), k), tuple) and isinstance(v, list) else v)
                    for k, v in run_info["config"].items()})
    bins = io.read_table(paths["bins"])
    hap = io.read_table(paths["hap"])
    calls = io.read_table(paths["segments"])
    solutions = io.read_table(paths["solutions"])
    phaselets = io.read_table(paths["phaselets"])
    rho, psi, ploidy = run_info.get("purity"), run_info.get("psi"), run_info.get("ploidy")
    nan = float("nan")
    rho = nan if rho is None else float(rho)
    psi = nan if psi is None else float(psi)
    ploidy = nan if ploidy is None else float(ploidy)
    target = Path(args.plot_dir) if args.plot_dir else d
    target.mkdir(parents=True, exist_ok=True)
    plot.plot_profile(bins, hap, calls, None, phaselets, purity=rho, ploidy=ploidy, title=p,
                      path=target / f"{p}.profile.png")
    # the distance surface is not stored; recompute it from the (merged) calls table
    _, dist, rho_axis, psi_axis = fit.grid_search(calls, cfg)
    plot.plot_sunrise(dist, rho_axis, psi_axis, solutions, path=target / f"{p}.sunrise.png")
    plot.plot_lattice(calls, rho, psi, path=target / f"{p}.lattice.png")
    log.info("wrote %s.{profile,sunrise,lattice}.png to %s", p, target)
    return 0


def cmd_simulate(args: argparse.Namespace, argv: list[str]) -> int:
    import numpy as np

    from . import io, simulate
    if args.normal_depth is not None and args.tumour_only:
        raise UserError("--tumour-only and --normal-depth are mutually exclusive")
    if not 0 <= args.purity <= 1:
        raise UserError(f"--purity must be in [0, 1], got {args.purity}")
    ccfs = tuple(args.ccfs)
    if any(not 0 < c < 1 for c in ccfs):
        raise UserError("--ccfs must be in (0, 1)")
    g = simulate.genome(args.genome)
    rng = np.random.default_rng(args.seed)
    prof = simulate.random_profile(rng, g, n_clonal=args.n_clonal, n_subclonal=args.n_subclonal,
                                   ccfs=ccfs, wgd=args.wgd, sex=args.sex)
    res = simulate.simulate(prof, g, purity=args.purity, depth=args.depth, seed=args.seed,
                            sex=args.sex, normal_depth=args.normal_depth,
                            tumour_only=args.normal_depth is None, bin_size=args.bin_size)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    p = args.prefix
    io.write_table(res.bins, out / f"{p}.bins.tsv.gz")
    io.write_table(res.hap, out / f"{p}.hap.tsv.gz")
    if res.normal_bins is not None:
        io.write_table(res.normal_bins, out / f"{p}.normal.bins.tsv.gz")
    io.write_table(res.truth_segments, out / f"{p}.truth_segments.tsv")
    io.write_table(res.truth_phaselets, out / f"{p}.truth_phaselets.tsv.gz")
    io.write_table(prof, out / f"{p}.truth_profile.tsv")
    io.write_json(dict(res.params, command_line=" ".join(["wafel"] + argv), wafel_version=__version__),
                  out / f"{p}.sim.json")
    log.info("simulated %s genome (purity %.2f, ploidy %.2f) -> %s", args.genome,
             res.params["purity"], res.params["ploidy"], out)
    return 0


def _summary(res) -> None:
    f = res.fit
    msg = (f"purity {f.rho:.3f}  ploidy {f.ploidy:.2f}  psi {f.psi:.2f}  "
           f"segments {len(res.calls)}  subclonal {res.info.get('frac_subclonal', 0):.1%} of genome")
    if f.flags:
        msg += f"  flags: {';'.join(f.flags)}"
    log.info("%s", msg)


# --------------------------------------------------------------------------- #
# parser
# --------------------------------------------------------------------------- #
def _add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--prefix", default="sample", help="output file prefix (default: %(default)s)")
    p.add_argument("--outdir", default=".", help="output directory (default: %(default)s)")
    p.add_argument("-v", "--verbose", action="store_true", help="debug logging")
    p.add_argument("-q", "--quiet", action="store_true", help="warnings and errors only")


def _add_thresholds(p: argparse.ArgumentParser, counting: bool = True) -> None:
    g = p.add_argument_group("thresholds (defaults and reasons: README / schema.Config)")
    for flag, name, typ, hlp in THRESHOLD_FLAGS:
        if not counting and name in ("bin_size", "min_mapq"):
            continue
        g.add_argument(flag, dest=name, type=typ, default=None,
                       help=f"{hlp} (default: {getattr(Config(), name)})")
    g.add_argument("--config", metavar="FILE.json",
                   help="JSON object of Config fields (any threshold); flags override it")
    g.add_argument("--genome", choices=GENOMES, default=None,
                   help="assembly, for pseudo-autosomal regions (default: hg38)")


def _add_fit_options(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("model options")
    g.add_argument("--breakpoints", metavar="SV.vcf|BED",
                   help="SV breakpoints (Severus/SAVANA/Sniffles VCF or BED), offered as candidates")
    g.add_argument("--sex", choices=("XX", "XY", "auto"), default="auto",
                   help="germline sex; 'auto' infers it from depth and haplotagging on X/Y")
    g.add_argument("--purity", type=float, help="fix purity (requires --ploidy)")
    g.add_argument("--ploidy", type=float, help="fix ploidy (requires --purity)")
    g.add_argument("--pon", metavar="FILE", help="panel of normals: TSV with chrom, start, end, expected")
    g.add_argument("--blacklist", metavar="BED", help="regions to mask")
    g.add_argument("--covariates", metavar="FILE",
                   help="depth covariates (for example replication timing): TSV with a header, "
                        "chrom, start, end, then one column per covariate; fitted within "
                        "segments next to GC (Config.covariate_refit)")
    g.add_argument("--het-source", dest="het_source", choices=("tumour", "normal"), default=None,
                   help="sample in which the phased hets were called; decides whether a het "
                        "desert is read as LOH (tumour) or germline homozygosity (normal). "
                        "Default: 'normal' with a matched normal (as in LRSomatic), else 'tumour'")
    g.add_argument("--no-plots", action="store_true", help="do not draw the PNG figures")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="wafel",
        description="Subclonal allele-specific copy number from bulk long-read (PacBio HiFi) "
                    "tumour sequencing, tumour-only or with a matched normal.",
        epilog="Run 'wafel <command> --help' for the options of a command. "
               "Documentation: README.md and docs/DESIGN.md.")
    ap.add_argument("--version", action="version", version=f"wafel {__version__}")
    sub = ap.add_subparsers(dest="command", metavar="command")

    p = sub.add_parser("run", help="BAM(s) -> copy-number calls, plots and run.json",
                       description="Count, normalise, segment, fit purity/ploidy, call subclonal "
                                   "copy number and write all outputs. Tumour-only unless "
                                   "--normal-bam is given.")
    io_ = p.add_argument_group("inputs")
    io_.add_argument("--tumour-bam", "--tumor-bam", dest="tumour_bam", required=True,
                     help="tumour BAM/CRAM, coordinate-sorted and indexed (its HP/PS tags are used "
                          "when no --vcf is given, see --tag-mode)")
    io_.add_argument("--normal-bam", dest="normal_bam",
                     help="matched normal BAM/CRAM (omit for tumour-only mode)")
    io_.add_argument("--vcf", help="phased VCF (GT 0|1 / 1|0, optional PS): haplotags reads by a vote "
                                   "over its phased hets (unless --tag-mode tags) and counts phased hets")
    io_.add_argument("--reference", help="reference FASTA with .fai (needed for GC correction and CRAM)")
    io_.add_argument("--threads", type=int, default=1, help="worker processes for counting")
    io_.add_argument("--tag-mode", choices=("auto", "tags", "vcf"), default="auto",
                     help=TAG_MODE_HELP)
    io_.add_argument("--vcf-all-filters", dest="vcf_all_filters", action="store_true",
                     help="use VCF records whatever their FILTER (default: PASS or '.' only; "
                          "Clair3/ClairS-TO mark RefCall and LowQual there)")
    io_.add_argument("--contigs", nargs="+", help="contigs to analyse (default: chr1-22, X, Y)")
    _add_common(p)
    _add_fit_options(p)
    _add_thresholds(p)
    p.set_defaults(func=cmd_run)

    p = sub.add_parser("count", help="BAM -> bins, hap tables and count QC",
                       description="Count one BAM/CRAM into {prefix}.bins.tsv.gz, "
                                   "{prefix}.hap.tsv.gz and {prefix}.count_qc.json. Run once "
                                   "per sample (tumour, normal) with different prefixes.")
    p.add_argument("--bam", required=True, help="BAM/CRAM, coordinate-sorted and indexed")
    p.add_argument("--vcf", help="phased VCF")
    p.add_argument("--reference", help="reference FASTA with .fai")
    p.add_argument("--threads", type=int, default=1, help="worker processes")
    p.add_argument("--tag-mode", choices=("auto", "tags", "vcf"), default="auto", help=TAG_MODE_HELP)
    p.add_argument("--vcf-all-filters", dest="vcf_all_filters", action="store_true",
                   help="use VCF records whatever their FILTER (default: PASS or '.' only; "
                        "Clair3/ClairS-TO mark RefCall and LowQual there)")
    p.add_argument("--contigs", nargs="+", help="contigs to count (default: chr1-22, X, Y)")
    _add_common(p)
    g = p.add_argument_group("thresholds")
    g.add_argument("--bin-size", dest="bin_size", type=int, default=None,
                   help=f"bin width (default: {Config().bin_size})")
    g.add_argument("--min-mapq", dest="min_mapq", type=int, default=None,
                   help=f"minimum MAPQ (default: {Config().min_mapq})")
    g.add_argument("--config", metavar="FILE.json", help="JSON object of Config fields")
    p.set_defaults(func=cmd_count)

    p = sub.add_parser("fit", help="bins + hap tables -> calls (everything after counting)",
                       description="Run normalisation, segmentation, purity/ploidy fitting, "
                                   "subclonal calling and rephasing on count tables (from "
                                   "'wafel count', 'wafel simulate' or a previous run).")
    p.add_argument("--bins", required=True, help="tumour bins table (.bins.tsv.gz)")
    p.add_argument("--hap", required=True, help="tumour hap table (.hap.tsv.gz)")
    p.add_argument("--normal-bins", dest="normal_bins", help="matched normal bins table")
    p.add_argument("--qc", help="tumour count_qc.json to carry into run.json")
    p.add_argument("--normal-qc", dest="normal_qc", help="normal count_qc.json")
    _add_common(p)
    _add_fit_options(p)
    _add_thresholds(p, counting=False)
    p.set_defaults(func=cmd_fit)

    p = sub.add_parser("plot", help="re-draw the figures from a run's outputs",
                       description="Read {prefix}.* outputs in --outdir and re-draw "
                                   "profile, sunrise and lattice plots.")
    _add_common(p)
    p.add_argument("--plot-dir", help="write the PNGs here instead of --outdir")
    p.set_defaults(func=cmd_plot)

    p = sub.add_parser("simulate", help="simulated bins/hap tables with truth (for testing)",
                       description="Draw a random copy-number profile and simulate count tables "
                                   "(no sequences). Writes {prefix}.bins.tsv.gz, .hap.tsv.gz, "
                                   ".normal.bins.tsv.gz (with --normal-depth), .truth_segments.tsv, "
                                   ".truth_phaselets.tsv.gz, .truth_profile.tsv and .sim.json. "
                                   "Analyse with 'wafel fit --genome <same genome>'.")
    p.add_argument("--genome", choices=("mini", "hg38"), default="mini",
                   help="'mini' (4 x 60 Mb, seconds) or 'hg38' (default: %(default)s)")
    p.add_argument("--purity", type=float, default=0.7)
    p.add_argument("--depth", type=float, default=30.0, help="tumour mean depth")
    p.add_argument("--normal-depth", dest="normal_depth", type=float,
                   help="also simulate a matched normal at this depth")
    p.add_argument("--tumour-only", "--tumor-only", dest="tumour_only", action="store_true",
                   help="no matched normal (the default unless --normal-depth is given)")
    p.add_argument("--n-clonal", dest="n_clonal", type=int, default=12)
    p.add_argument("--n-subclonal", dest="n_subclonal", type=int, default=2)
    p.add_argument("--ccfs", type=float, nargs="+", default=[0.3],
                   help="cancer cell fractions of subclonal events, cycled")
    p.add_argument("--wgd", action="store_true", help="include a whole-genome doubling")
    p.add_argument("--sex", choices=("XX", "XY"), default="XX")
    p.add_argument("--bin-size", dest="bin_size", type=int, default=Config().bin_size)
    p.add_argument("--seed", type=int, default=1)
    _add_common(p)
    p.set_defaults(func=cmd_simulate)
    return ap


def _setup_logging(args) -> None:
    level = logging.DEBUG if getattr(args, "verbose", False) else \
        logging.WARNING if getattr(args, "quiet", False) else logging.INFO
    root = logging.getLogger("wafel")
    root.setLevel(level)
    if not any(getattr(h, "_wafel", False) for h in root.handlers):
        h = logging.StreamHandler(sys.stderr)
        h.setFormatter(logging.Formatter("[wafel %(asctime)s] %(message)s", "%H:%M:%S"))
        h._wafel = True  # type: ignore[attr-defined]
        root.addHandler(h)
    for h in root.handlers:
        if getattr(h, "_wafel", False):
            h.setLevel(level)
    root.propagate = False


def main(argv: list[str] | None = None) -> int:
    """Entry point of the ``wafel`` command. Returns the exit status."""
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 2
    _setup_logging(args)
    try:
        return int(args.func(args, argv))
    except UserError as e:
        print(f"wafel: error: {e}", file=sys.stderr)
        return EXIT_USER_ERROR
    except (FileNotFoundError, ValueError) as e:
        if getattr(args, "verbose", False):
            raise  # full traceback with --verbose
        print(f"wafel: error: {e}", file=sys.stderr)
        return EXIT_USER_ERROR


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
