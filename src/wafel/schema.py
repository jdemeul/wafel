"""Table schemas and run configuration shared by all wafel modules.

All tables are pandas DataFrames in memory and tab-separated (gzip) on disk.
Coordinates are 0-based, half-open, in base pairs. See docs/DESIGN.md section 2.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field

# --------------------------------------------------------------------------- #
# column lists (order is the on-disk order)
# --------------------------------------------------------------------------- #
#: one row per fixed-width bin (output of ``count`` and of ``simulate``)
BINS_COLUMNS = [
    "chrom", "start", "end",
    "gc",          # GC fraction of the non-N reference bases (NaN without reference)
    "n_valid",     # non-N reference bases in the bin
    "depth",       # aligned bases of MAPQ-passing alignments overlapping the bin
    "n_reads",     # MAPQ-passing molecules whose alignment midpoint is in the bin (weighted)
    "n_lowmapq",   # alignments failing --min-mapq whose midpoint is in the bin
    "n_h1", "n_h2",  # haplotagged molecules by midpoint, summed over phase sets
    "n_het",       # phased het variants in the bin (NaN when no VCF was given)
]
#: columns added by ``normalise``
#: n_reads_normal = the matched normal's molecules in the bin (NaN without a normal)
BINS_NORM_COLUMNS = ["expected", "ratio", "mask", "n_reads_normal"]

#: one row per (bin, phase set) with at least one haplotagged molecule
HAP_COLUMNS = ["chrom", "start", "end", "ps", "n_h1", "n_h2"]

#: one row per segment (output of ``segment``)
SEGMENT_COLUMNS = [
    "segment_id", "chrom", "start", "end",
    "n_bins",        # unmasked bins
    "n_reads",       # molecules (midpoints) in unmasked bins
    "n_reads_normal",  # the matched normal's molecules in the same bins (NaN without a normal)
    "r", "se_r",     # depth ratio and its sampling standard error
    "n_tagged",      # haplotagged molecules
    "n_pieces",      # phaselet pieces
    "tag_frac",      # n_tagged / n_reads
    "phased",        # bool: enough haplotagged molecules for a BAF estimate
    "b", "se_b",     # major-haplotype fraction in [0.5, 1] (NaN if not phased)
    "lrt_balanced",  # 2 * logLR of b_hat against b = 0.5 (descriptive only, not a test)
    "p_balanced",    # calibrated p-value of b = 0.5 (lik.balanced_pvalue); 1 if not phased
    "desert",        # bool: a run of bins with almost no haplotagged molecules on a
                     # chromosome that should have hets (LOH, or germline ROH)
    "normal_cn",     # germline copies: 2, or 1 for male X/Y outside the PARs
]
#: one row per phaselet piece of a segment
PIECE_COLUMNS = ["segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"]

#: columns added by ``subclonal.call_subclones`` on top of SEGMENT_COLUMNS
CALL_COLUMNS = [
    "n_tot_raw", "n_maj_raw", "n_min_raw",   # continuous copy numbers
    "n_maj1", "n_min1", "frac1",             # state of the larger cell fraction
    "n_maj2", "n_min2", "frac2",             # second state (NaN / 0 if clonal)
    "n_tot1", "n_tot2",                      # total copies of each state; always filled, also
                                             # where the alleles cannot be told apart (then
                                             # n_maj*/n_min* are NaN)
    "frac1_se", "frac1_lo", "frac1_hi",      # uncertainty of frac1 (95% likelihood interval)
    "lrt_clonal", "p_clonal", "q_clonal",    # test of the best clonal state; q is p after the
                                             # look-elsewhere factor and Benjamini-Hochberg
    "call",                                  # "clonal" | "subclonal"
    "n_maj", "n_min",                        # fraction-weighted average copy numbers
    "flags",                                 # ';'-joined: balanced, unphased, het_desert,
                                             # roh, hemizygous, total_only, complex,
                                             # low_conf, margin, below_min_deviation,
                                             # high_cn, ambiguous_pair
]
#: one row per candidate purity/ploidy solution
SOLUTION_COLUMNS = [
    "rank", "purity", "ploidy", "psi", "distance", "goodness_of_fit",
    "frac_subclonal", "frac_homdel", "frac_loh", "n_segments", "wgd", "flags",
]


# --------------------------------------------------------------------------- #
# configuration: every threshold lives here, with its reason
# --------------------------------------------------------------------------- #
@dataclass
class Config:
    # ---- counting ---------------------------------------------------------
    bin_size: int = 10_000
    """Bin width. HiFi reads are 15-20 kb, so finer bins add no independent depth
    information; 10 kb keeps focal events of a few tens of kb visible."""
    min_mapq: int = 20
    """Alignments below this are counted in n_lowmapq only (mappability proxy)."""
    max_del_as_covered: int = 50
    """Deletions shorter than this inside an alignment count as covered bases;
    longer ones are gaps (50 bp is the usual SV size cut-off)."""

    # ---- noise model ------------------------------------------------------
    eps_tag: float = 0.005
    """Haplotagging error rate. Keeps the expected fraction off 0/1 in clonal LOH."""
    rho_bb: float = 1e-4
    """Beta-binomial intra-piece correlation, a fixed prior and not an estimate: however
    many molecules one phase-set piece has, its fraction is not trusted to better than
    0.5 * sqrt(rho_bb) = 0.005 (allelic mapping bias and the like). 0 disables it."""
    switch_rate: float = 0.0
    """Phase switch errors per Mb inside a phase set. 0 (default): the haplotype labels of
    a phase set are taken as consistent and a switch is only cut where segmentation sees
    it. Above 0 the haplotype likelihood lets the orientation change along a phase set, in
    windows of 50 kb, at this rate (lik.chains_grid): in a mixture a switch is too faint
    to be seen, and pulls the haplotype fraction towards 0.5."""
    phi_min: float = 1.0
    """Floor for the dispersion factor of the haplotype fraction between adjacent
    100 kb windows (1 = binomial molecule sampling), which IS estimated from the data
    and applied at every scale by dividing counts (lik.effective_counts)."""
    kappa_min: float = 1.0
    """Floor for the depth overdispersion (1 = Poisson molecule sampling)."""

    # ---- masking / normalisation ------------------------------------------
    max_lowmapq_frac: float = 0.25
    """Bins where more than a quarter of alignments fail MAPQ are masked."""
    min_valid_frac: float = 0.9
    """Bins with more than 10% N bases are masked."""
    covariate_refit: bool = True
    """After a first segmentation, refit the depth covariates to the residuals of log depth
    ratio from the median of their segment (segments of 3 Mb or more): the bin-scale GC
    curve, and linear terms in GC over 1 Mb and in the columns of --covariates (for example
    replication timing), fitted robustly to 1 Mb windows; then segment and estimate the
    noise again. The GC curve of normalise is fitted against a 1 Mb running median, which
    takes megabase-scale GC effects with it: in the real HG008 counts, depth followed 1 Mb
    GC within segments (r = 0.48). False restores wafel 0.2.0."""
    normal_mode: str = "ratio"
    """With a matched normal: 'ratio' divides tumour by normal depth per bin (the
    ASCAT/Battenberg convention); 'mask' only uses the normal to mask outlier bins
    and avoids adding the normal's sampling noise."""

    # ---- segmentation -----------------------------------------------------
    pcf_penalty: float = 25.0
    """Pass-1 penalty per breakpoint in chi-square units. Deliberately liberal:
    pass 1 only proposes candidates, pass 2 decides."""
    seg_penalty: float = 0.5
    """Multiplier on the pass-2 penalty beta = seg_penalty * 2 * 2 * log(n_atoms). At 1.0
    (BIC-like, two parameters per segment) an interior event must gain about 70
    chi-square units on a whole genome and weak subclonal events are never segmented;
    Battenberg's PCF at gamma = 10 charges about 20. 0.5 is the most liberal value that
    produced no false subclonal call in clonal simulations; 0.35 produced some."""
    min_bins: int = 3
    """Minimum pass-1 segment length in bins."""
    min_tagged: float = 30.0
    """Minimum haplotagged molecules for a bin run / segment to get a BAF."""
    max_gap: int = 1_000_000
    """Runs of masked bins longer than this (centromeres, gaps) split the chromosome."""
    desert_max_tag_frac: float = 0.2
    """A bin run is a het desert when under 20% of its molecules can be haplotagged
    (about 95% can where hets are called; essentially none where they are not)."""
    desert_min_bins: int = 50
    """Minimum desert length (500 kb at 10 kb bins). Shorter runs of homozygosity are
    common in the germline and are left inside their segment."""

    # ---- purity / ploidy --------------------------------------------------
    purity_range: tuple = (0.05, 1.0)
    ploidy_range: tuple = (1.1, 5.5)
    purity_step: float = 0.01
    psi_step: float = 0.02
    balanced_weight: float = 0.05
    """ASCAT down-weights balanced segments by this factor: they constrain ploidy
    but not purity."""
    min_goodness_of_fit: float = 80.0
    """ASCAT's acceptance threshold (percent of the theoretical maximum distance)."""
    max_homdel_frac: float = 0.02
    """Solutions that put more than 2% of the autosomal genome at zero copies are
    rejected. wafel's own plausibility rule (not ASCAT's): 2% is 60 Mb, far beyond
    any homozygous deletion a viable clone carries."""
    min_zero_frac: float = 0.02
    """ASCAT's MINPERCZERO: the preferred solution has at least 2% of the genome with
    zero copies of an allele (LOH). Below purity 0.5 the solution with purity
    rho / (1 - rho) and one more copy of every allele is otherwise exactly equivalent."""
    alpha_balanced: float = 0.01
    """Significance level at which a segment is called allelically imbalanced."""
    min_odd_frac: float = 0.05
    """A solution is only preferred over its ploidy / k counterpart (k = 2, 3) if at
    least 5% of the genome sits at clonal states where an allele copy number is not a
    multiple of k (for k = 2 this is ASCAT's MINPERCODDEVEN). Otherwise the
    lower-ploidy solution with subclones at 1/k steps is chosen."""
    purity_restarts: tuple = (-0.15, -0.10, -0.05, 0.0, 0.05, 0.10, 0.15)
    """Purity offsets from which the refinement of the leading solutions is restarted, at
    the same ploidy. The refinement is a local search from the grid minimum, and ASCAT's
    squared distance is pulled towards purities at which subclonal segments look more
    nearly integer; from such a start the true clonal segments fail the clonality test,
    are left out of the refit, and the refit cannot move. Every restart is refined in the
    same way; end points that need negative copy numbers are discarded and the one that
    leaves the least genome off the lattice is kept (see restart_min_gain). Each
    refinement may move purity by 0.05, so these starts cover +/- 0.20 with overlap;
    0 refines again from the first end point. An empty tuple disables restarts."""
    restart_min_gain: float = 0.05
    """A restart replaces the first refinement only if it lowers the fraction of the
    genome that differs significantly from its clonal state by at least this much (or if
    the first refinement needed negative copy numbers)."""
    parsimony_tiebreak: str = "down"
    """Which accepted solutions within 10% of the smallest distance the tie-break may move
    to the front for calling less of the genome subclonal. "down" (default): only those
    with a ploidy of at most 1.25 times the leader's, because doubling the ploidy halves
    the lattice spacing and so never leaves more genome off the lattice, which makes the
    rule favour the higher ploidy whatever the truth; on two real cell lines its 11
    harmful moves (of 29 firings) were all to about twice the ploidy. "any": all of them
    (wafel 0.2.0). "off": no tie-break, the smallest distance leads."""

    # ---- subclonal calling ------------------------------------------------
    systematic_allowance: bool = True
    """Allow for systematic error in the subclonal stage (not in the purity/ploidy fit).
    Depth: the SD of a segment's depth ratio becomes sqrt(se_r^2 + (sigma_wave r)^2), not
    shrunk by segment length (real depth waves are correlated over tens of megabases), and
    the minimum depth deviation becomes max(margin_r, floor_z sigma_wave); sigma_wave is
    estimated per sample after the covariate refit (noise record of run.json).
    Haplotypes: when a share flip_frac of the molecules carries switched labels, a
    fraction b is seen as 0.5 + (b - 0.5)(1 - 2 flip_frac); the expected fraction of a
    state may lie anywhere between that value and b (switched labels can only pull
    towards 0.5). False restores wafel 0.2.0."""
    floor_z: float = 3.0
    """With systematic_allowance, a depth deviation must exceed floor_z * sigma_wave (and
    margin_r) to count. 3 rather than 2: with Gaussian waves 4.6% of a clonal genome lies
    beyond 2 SD and would be called on depth alone, 0.3% beyond 3 SD."""
    wave_lag_pairs: str = "segment"
    """Which pairs of 1 Mb windows 5 Mb apart the lag estimate of sigma_wave uses:
    "segment" (default): only pairs inside one segment of the final segmentation;
    "chromosome" (the plan's first definition): any two on one chromosome, which a
    copy-number step between them inflates once many pairs straddle steps (0.029 on a
    simulated 240 Mb genome with five steps and no waves; V3 events found with the true
    purity 852 of 1,024 against 975 with "segment")."""
    flip_frac: float | None = None
    """Share of the tagged molecules that may carry switched labels (systematic_allowance);
    it removes twice that share of the distance of a haplotype fraction from 0.5, so the
    default allows 12% of that distance. None (default): 0.03 with switch_rate > 0 and 0.06
    without, the minority share of molecules in clonal LOH measured in the real COLO829
    and HG008 counts for pieces cut at 50 kb (1.5 and 2.2%) and uncut (3.9 and 5.6%). A
    number overrides; 0 has no allowance."""
    rank_with_allowance: bool = False
    """Whether solutions are compared (parsimony tie-break, lattice rule, the alt_* flags)
    on calls made with the systematic allowances. False (default): on calls made as in
    0.2.0, while the calls reported for the chosen solution keep the allowances. The
    allowances forgive a wrong lattice as much as the right one, and ranking as 0.2.0 did
    is the behaviour the tie-break was tested with (572 simulated genomes). On the
    benchmark genomes the two settings gave the same fits."""
    robust_pieces: bool = True
    """A subclonal call whose depth deviation is under its minimum (so it rests on the
    haplotype fraction) must keep a haplotype deviation of at least margin_baf when any
    one phase set is left out; otherwise, or with a single phase set, the segment is
    called clonal and flagged one_phase_set. False restores wafel 0.2.0."""
    clonal_rule: str = "min_deviation"
    """How the margins below enter the clonality test.
    "min_deviation" (default; Battenberg's rule): a segment is subclonal when it differs
    significantly from its best clonal state AND its estimate lies at least a margin
    away from that state (b by margin_baf, or the depth ratio by margin_r).
    "interval" (wafel 0.1.0): the clonal state may move within the margins and the
    segment must be significantly beyond them. Much less sensitive: in simulation a
    one-copy gain in 10% of cells at purity 0.7 was found in 4/30 events against 19/30."""
    margin_baf: float = 0.01
    """Minimum deviation of the major-haplotype fraction from the clonal state's value.
    Same value and role as Battenberg's `maxdist`."""
    margin_r: float = 0.03
    """Minimum relative deviation of the depth ratio. Absorbs low-frequency depth
    waviness (replication timing, residual GC) that averaging cannot remove."""
    fdr: float = 0.05
    """Level at which segments are called subclonal (see clonal_multiplicity)."""
    clonal_multiplicity: str = "scan_bh"
    """How the p-values of the clonality test are corrected before comparison with fdr.
    "scan_bh" (default): each p-value is first multiplied by (tested genome length /
    segment length), then Benjamini-Hochberg over the tested segments. The factor is a
    look-elsewhere correction: the segmentation placed a segment of this length at the
    most deviant of about that many positions, so its p-value is selected and not
    uniform under the null. Short segments need proportionally more evidence.
    "bh": Benjamini-Hochberg only (wafel 0.1.0). With seg_penalty 0.5 and the
    min_deviation rule this called 21 false subclonal segments in 72 clonal simulated
    genomes (all 0.2-4 Mb, 12 of them on depth alone) against 5 with "scan_bh", for
    1,298 against 1,275 of 1,600 simulated subclonal events found.
    "scan": the look-elsewhere factor only, compared with fdr directly (10 false
    segments, 1,285 events)."""
    scan_genome_length: float | None = None
    """Genome length (bp) used in the look-elsewhere factor. None (default): the summed
    length of the tested segments of this sample. Set it to judge a subset of a genome
    (one chromosome, a small simulated genome) as strictly as a whole genome."""
    tau_min: float = 0.05
    """Subclonal fractions below 5% (or above 95%) are reported as clonal."""
    het_source: str = "tumour"
    """Which sample the phased hets were called in: "tumour" (tumour-only) or "normal".
    Decides how a het desert is read: LOH in the tumour, or a germline run of
    homozygosity in the normal."""
    min_callable_minor_frac: float = 0.15
    """Germline callers stop calling hets when the minor haplotype falls below about
    15% of reads. In tumour-only mode a desert therefore bounds the minor copy number;
    it is reported as n_min = 0 only when that bound is below one copy."""
    max_cn: int = 12
    """Above this total copy number only total, clonal states are reported."""

    # ---- misc -------------------------------------------------------------
    sex: str = "auto"       # "XX" | "XY" | "auto"
    genome: str = "hg38"    # PAR coordinates: "hg38" | "hs1" | "hg19"
    seed: int = 1
    extra: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)
