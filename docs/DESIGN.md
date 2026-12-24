# wafel: design

Subclonal allele-specific copy number from bulk long-read tumour sequencing.
Working name (a Belgian waffle has Battenberg's grid); rename at will.

Status: 0.3.0rc1. Sections 1 to 10 are the design; section 11 records where the code
departs from it and why, and what the first test on real data changed. Results:
docs/VALIDATION.md (0.2.0, simulations), validation/real/REPORT.md (0.2.0, two cell
lines), docs/VALIDATION_0.3.md (0.3.0rc1). Where things stand: docs/REAL_DATA_VALIDATION.md.

## 1. What it is, in one paragraph

ASCAT's model and purity/ploidy search, Battenberg's idea of using phased BAF to see
subclonal copy number, and Wakhan's use of long-read phase blocks, in one small
Python package. The unit of evidence is the **molecule** (one long read = one draw
from one haplotype), not the SNP. Read-based phase sets replace Battenberg's
reference-panel phasing; the unknown relative orientation of phase sets is integrated
out in the likelihood instead of being fixed by flipping. Tumour-only and matched
tumour-normal are both first-class, because haplotagging needs only a phased VCF,
whichever sample it was called from.

| | ASCAT | Battenberg | Wakhan 0.5 | wafel |
|---|---|---|---|---|
| Evidence unit | SNP | SNP, panel-phased | binned hap coverage | haplotagged molecule |
| Phasing | none (mirrored BAF) | Beagle/IMPUTE + switch fixing | read phase sets, hard-corrected | read phase sets, orientation marginalised |
| Subclonal CN | no | yes: 2 states + fraction, t-test | fractional CN flag (fixed-SD z-score) | yes: 2 states + fraction + CI, likelihood ratio with margins |
| Purity/ploidy | grid, distance to integers | grid on clonal segments | coverage-peak optimisation | ASCAT grid, then refit on clonal segments |
| Tumour-only | limited | no | yes | yes |
| Inputs | allele counts | BAMs + 1000G panel | BAM + phased VCF (+SVs) | haplotagged BAM (or BAM + phased VCF) (+normal, +SVs) |

### What long reads change, quantitatively

At depth C with mean read length L there are C/L molecules per bp: 30x and 15 kb give
2,000 molecules per Mb, about 95% of them haplotaggable. With known phase, the standard
error of the major-haplotype fraction b of a W Mb segment would be about
0.5 / sqrt(1900 W): 0.011 at 1 Mb, 0.0036 at 10 Mb. A one-copy gain in a fraction f of
tumour cells at purity rho moves b by about rho f / 4, a copy-neutral LOH by rho f / 2.

Short reads at the same depth see about 30 reads at each of about 700 het SNPs per Mb,
all different molecules, so with perfect phasing they would have a roughly 3 times
smaller SE per Mb. Long reads do not win on counting statistics. They win because
phasing is near-complete and panel-free (any ancestry, rare variants, tumour-only),
mapping is cleaner, and breakpoints come for free.

Two things make the practical limits looser than that arithmetic, and an earlier version
of this section overstated what is detectable:

- Phase is known only within a phase set. With orientation marginalised, the information
  in a segment grows with the fourth power of each phase set's own signal-to-noise, not
  with the total molecule count, until phase sets are individually informative
  (section 11).
- The clonal test has equivalence margins (b +/- 0.01, r +/- 3%), so a subclone must move
  the segment clearly beyond them.

What the simulations show is tabulated in docs/VALIDATION.md (subclonal sensitivity by
cell fraction, length, depth and purity, with the true purity and ploidy supplied and
with fitted ones).

## 2. Data flow and tables

```
tumour BAM (+HP/PS tags, or + phased VCF) ─┐
normal BAM (optional) ─────────────────────┼─> count ─> bins.tsv.gz, hap.tsv.gz
reference FASTA ───────────────────────────┘                │
                                                    normalise (GC, mappability, normal/PoN)
SV breakpoints (optional, Severus/SAVANA VCF or BED) ──┐    │
                                                       └─> segment (pass 1 PCF -> atoms -> pass 2 exact DP)
                                                            │ segments + pieces
                                                    fit (purity/ploidy grid, refine)
                                                            │
                                                    subclonal (clonal test, 2-state fit, merge)
                                                            │
                         segments.tsv, solutions.tsv, phaselets.tsv, plots, run.json
```

Schemas are defined once in `src/wafel/schema.py` (column lists and `Config`, which
holds every threshold with its justification). Coordinates are 0-based half-open.

Definitions:

- **bin**: fixed-width window (default 10 kb).
- **phaselet**: a phase set (PS). Within it H1/H2 labels are consistent; between
  phaselets they are arbitrary.
- **atom**: a run of bins inside one phaselet (or one unphased run) between candidate
  breakpoints. Atoms are the units of the exact segmentation.
- **piece**: the part of a phaselet inside one segment; carries (n_h1, n_h2).
- **segment**: a run of atoms with one copy-number state (or one pair of states).

## 3. Model

For a segment with tumour copy numbers (n_maj, n_min), purity rho and scale psi:

    r = (N (1 - rho) + rho (n_maj + n_min)) / (2 (1 - rho) + rho psi)     N = germline copies (2; 1 on male X/Y)
    b = (1 - rho + rho n_maj) / (2 (1 - rho) + rho (n_maj + n_min))

These are the ASCAT equations with gamma = 1, in linear depth space. A subclonal
segment mixes two integer states with tumour-cell fractions tau and 1 - tau, so
n_maj and n_min are the tau-weighted averages.

**Depth.** r_hat = sum(depth) / sum(expected) over the segment's unmasked bins.
Var(r_hat) = kappa r^2 / n_reads, with kappa >= 1 estimated from the data.

**Haplotype fraction.** Each alignment is one molecule, placed at its midpoint and
weighted by the fraction of the read it covers (so split reads are not double-counted).
For piece k with a_k of n_k tagged molecules on H1:

    L_k(b) = 1/2 BB(a_k | n_k, p(b)) + 1/2 BB(a_k | n_k, 1 - p(b)),   p(b) = eps + (1 - 2 eps) b

Counts are first divided by the dispersion factor phi_b >= 1, estimated between adjacent
100 kb windows of one phase set (quasi-binomial: the same inflation at every scale). BB is
beta-binomial with a fixed intra-piece correlation rho_bb = 1e-4, a prior that no single
piece pins its fraction better than +/- 0.005; eps is the haplotagging error (default
0.005). The two terms are the two orientations of the
phaselet. The segment likelihood is the product over pieces; b in [0.5, 1].

Why a mixture and not flipping: orienting each block to its own major side estimates
E|x|, which is biased upward exactly where subclonal events live (b near 0.5).
`tests/test_lik.py` demonstrates the bias and that the mixture MLE removes most of it.
Phase-switch errors inside a phaselet need no special handling: a switch shows up as a
sign change in pass 1, splits the phaselet into two atoms, and each gets its own
orientation.

That holds where the imbalance is strong enough to see. Where it is faint (low purity,
small subclones) a switch goes unseen and pulls b towards 0.5. `Config.switch_rate` > 0
(default 0) lets the orientation change along a phaselet instead: the pieces are then its
50 kb windows, linked by a two-state chain whose switch probability follows from the
distance and the rate, and all paths are summed (`lik.chains_grid`). In that mode the
pieces and phaselets tables have one row per window, and the rho_bb prior becomes a design
effect on the phaselet's total count.

Kernel: `src/wafel/lik.py`. All modules must use it; none re-implements a likelihood.

## 4. Modules and contracts

### 4.1 `count.py` (BAM/CRAM -> bins, hap)

`count_bam(bam, reference=None, vcf=None, cfg=Config(), contigs=None, threads=1) -> (bins, hap, qc)`

- Reads: primary and supplementary alignments; skip unmapped, secondary, QC-fail,
  duplicate. MAPQ < `min_mapq` only increments `n_lowmapq` (by midpoint).
- `depth`: aligned bases per bin from the CIGAR; deletions < 50 bp count as covered,
  longer deletions and N do not.
- Molecule weight w = query_alignment_length / infer_read_length() (1 if unknown).
  `n_reads` += w at the bin of the alignment's reference midpoint.
- Haplotype: with a phased VCF, vote over the phased het SNVs the alignment covers (base
  at the site matches REF or ALT; indels ignored); assign the majority haplotype if
  votes differ, PS = phase set of the majority of informative sites. Without a VCF, use
  the HP and PS tags of the BAM (LongPhase, WhatsHap, HiPhase). `--tag-mode tags` uses
  the tags even with a VCF, which was the default of 0.2.0; the vote became the default
  in 0.3.0 because on COLO829 and HG008 it halved the 100 kb windows of clonal LOH that
  mix both haplotypes, whatever tool had tagged the BAM. Tagged molecules add w
  to `n_h1`/`n_h2` in `bins` and in the `hap` row (bin, ps).
- `gc`, `n_valid` from the reference; `n_het` from the VCF (NaN if none).
- Parallel over contigs (processes). Default contigs: autosomes, X, Y under either
  naming. Target: 30x HiFi genome in well under an hour on 8 threads with HP tags.
- `qc` dict: reads used, tagged fraction, read length mean/N50, mean depth, per-contig
  depth, sex guess (X and Y depth relative to autosomes).

`simulate_bam.py`: writes a small synthetic reference, phased VCF and coordinate-sorted,
indexed BAM (optionally with HP/PS tags) from a truth copy-number profile, for testing
both tagging paths end to end.

### 4.2 `simulate.py` (truth profile -> bins, hap) 

Read-level simulation without sequences, genome-scale in seconds: Poisson read starts
per haplotype with rate proportional to local haplotype copy number in the mixture,
lognormal read lengths, phaselets with configurable N50, het density and ROH deserts,
tag errors, switch errors, GC and low-frequency depth waves, overdispersion, optional
matched normal. Random profile generator with clonal events (arm, focal, WGD, LOH),
and subclonal events at one or more CCFs. Returns the same tables as `count` plus
truth tables (segments with states and fractions; phaselets with true orientation).

### 4.3 `normalise.py`

`normalise(bins, normal_bins=None, pon=None, cfg) -> bins + [expected, ratio, mask]`
and `estimate_noise(bins, hap, cfg) -> dict(kappa, rho_bb)`.

- Mask: N-rich bins, low-MAPQ fraction > 0.25, zero expected depth, optional BED, and
  (with a normal) bins where the normal itself is an outlier.
- Expected depth: robust GC curve (median ratio in GC quantile strata, smoothed),
  fitted on autosomes. With a normal: `ratio` mode (default; tumour/normal per bin,
  each GC-corrected) or `mask` mode. With a panel of normals: divide by its median.
- `ratio` is scaled to a genome-wide autosomal median of 1.
- Noise: kappa (depth) from robust (MAD) standardised differences of adjacent 100 kb
  super-bins, corrected for the reads the two windows share; in ratio mode the normal's
  molecules enter the standardisation, so kappa is per sample and `lik.depth_se` adds the
  normal's term separately. phi_b (haplotype fraction) likewise from adjacent super-bins
  within a phase set. Both have floors of 1.
- Covariates within segments (`covariate_refit`, since 0.3.0; `pipeline.segment_tables`
  runs it between a first and a second segmentation). The GC curve above is fitted to
  depth over a 1 Mb running median, which removes the copy-number level but also part of
  any GC effect at the megabase scale, since GC content is itself correlated over that
  distance. `covariate_refit` fits, on autosomal unmasked bins of segments of 3 Mb or
  more, (a) the bin-scale GC curve again (medians in GC strata) to the residuals of log
  depth ratio from the median of their segment, and (b) linear terms on the log scale in
  GC averaged over a centred 1 Mb window and in each column of `--covariates`, by Huber
  regression on 1 Mb window means weighted by molecules, window and covariates centred
  per segment (a within-segment regression, so the segment levels, which carry copy
  number, never enter). (a) and (b) alternate three times. The correction is applied to
  all bins, linear terms around each covariate's genome-wide mean, and the ratio is
  rescaled to an autosomal median of 1. Then noise and segmentation once more.
- Depth waves (`systematic_allowance`): after the final segmentation,
  `estimate_waves` gives `sigma_wave`, the larger of the relative SD of 1 Mb windows 5 Mb
  apart inside one segment of the final segmentation (`wave_lag_pairs = "segment"`;
  "chromosome", any two on one chromosome, was the first definition, which copy-number
  steps between the windows inflate) (MAD of the differences of their logs, variance halved) and of
  1 Mb windows around the median of their segment (segments of 10 Mb or more, MAD), each
  minus the sampling variance kappa predicts, floored at 0.
  `estimate_flip_share` is a diagnostic only (see 4.6).

### 4.4 `segment.py`

`segment(bins, hap, cfg, breakpoints=None, noise=None) -> (segments, pieces)`

Pass 1, candidates (per chromosome, split at masked runs > 1 Mb): two tracks,
sqrt(ratio) (variance-stabilised) and the signed haplotype fraction (n_h1 - n_h2) /
(2 (n_h1 + n_h2)) of each bin's dominant phaselet after orienting every phaselet to a
non-negative mean. Weighted two-track penalised least squares (exact PELT, numba),
track noise set from the long-run variance, liberal penalty. Candidates = PCF
breakpoints + phase-set span edges + supplied SV breakpoints snapped to bins + forced
boundaries: edges of het deserts (runs of at least 500 kb where under 20% of molecules
can be haplotagged, on chromosomes that should have hets) and, for XY, PAR edges. Forced
boundaries cannot be removed by pass 2; without them a copy-neutral LOH region in a pure
tumour-only sample has neither a depth step nor a BAF and disappears into its neighbours.

Pass 2, exact (per chromosome arm piece): atoms between candidates. Minimise

    sum over segments of [ -2 logL_depth(seg) - 2 max_b sum_atoms logL_k(b) ] + beta * n_segments

by optimal partitioning over atoms. The BAF term is exact and cheap: precompute each
atom's mixture log-likelihood on the 201-point b grid (`lik.pieces_grid`), cumulate
over atoms, and a candidate segment's profiled likelihood is a row difference and a
max. beta = seg_penalty * 2 * 2 * log(n_atoms). After partitioning, atoms of the same
phaselet inside a segment are re-joined into one piece unless their orientations
disagree (switch error), and b is re-estimated with `lik.baf_mle`.

Segments get `phased = n_tagged >= min_tagged`, and `normal_cn` from sex and PARs.

### 4.5 `fit.py`

`grid_search(segments, cfg) -> (solutions, distance_matrix, grid_axes)`,
`refine(segments, pieces, rho, psi, cfg) -> (rho, psi)`.

ASCAT's search: for each (rho, psi) compute continuous (n_maj, n_min) per segment and
the length-weighted squared distance to the nearest non-negative integers (both
alleles; unphased segments contribute total copy number only; segments not
significantly imbalanced are set to b = 0.5 and down-weighted by 0.05, as in ASCAT).
Local minima are candidates; ASCAT's acceptance rules apply (purity and ploidy range,
goodness of fit >= 80, at least 2% of the genome with zero copies of an allele), plus
wafel's own cap of 2% homozygous deletion, with staged relaxation when nothing passes.
Lattice jumps are the main failure mode of any such search, so the counterparts of the
leading solution at ploidy / 2 and ploidy / 3 are always evaluated and listed, and a
solution is preferred over its ploidy / k counterpart only if at least 5% of the genome
is at clonal states not divisible by k (for k = 2 this is ASCAT's MINPERCODDEVEN). Among
solutions within 10% of the best distance the one with least subclonal genome wins, but
only among those whose ploidy is at most 1.25 times that of the best
(`parsimony_tiebreak = "down"`, since 0.3.0): a doubled lattice has half the spacing, so
it never leaves more genome off the lattice than the single one, and an unrestricted
tie-break (0.2.0, `"any"`) favours the higher ploidy whatever the truth. On the two real
cell lines it fired in 29 of 495 fits, and all 11 fits it made wrong were moves to about
twice the ploidy. Because a subclonal segment pulls an ASCAT fit towards
making it integer, the best candidates are then refined: segments that are
significantly non-integer are down-weighted and (rho, psi) re-optimised on the rest by
weighted least squares in (r, b) space; repeat once.

That refit is a local search (purity may move by 0.05), and it has a blind spot. With a
large subclonal burden the grid minimum sits at a biased purity. There the truly clonal
segments, the ones that carry the purity, fail the clonality test, are left out of the
refit, and the refit stays where it started. So the refinement of the leading solutions
(the best, and the accepted ones within 10% of its distance) is restarted from purities
up to 0.15 away in steps of 0.05, at the same mean copy number, and one end point is
kept (`fit._refine_with_restarts`); this is repeated from the kept point, at most three
times, because one refinement moves purity by 0.05 at most:

1. Feasibility first. `clonal_test` marks a segment infeasible when the unconstrained
   fit beats the best non-negative copy numbers significantly and by at least a margin
   (for example more allelic imbalance than complete LOH can give at that purity). A
   subclone is a possible reading of a segment, negative copy numbers are not: end
   points that leave over 1% more of the genome infeasible than the best one are
   discarded, the first refinement included. This is the classical lower bound on
   purity from the clonal LOH segments.
2. Among the rest, the end point with the least genome significantly off the lattice,
   if it gains at least 5% of the genome over the first refinement
   (`restart_min_gain`) or the first refinement was discarded. The minimum deviations
   of the subclonal call are not applied in this count: a purity at which weak
   subclonal segments merely slip inside those margins is not a better lattice.
3. Ties (within 1%) go to the smaller ASCAT distance.

A restarted solution is flagged `purity_restart`. It is ranked and accepted on the
distance of its first refinement: ASCAT's distance chooses between lattices, but within
a lattice it is exactly what the subclonal segments bias, so the corrected purity
usually has the larger distance. Ranked candidates are returned
(`solutions`), with flags when the top two are close, and a `nonaberrant` outcome when
there is no copy-number signal to estimate purity from. `--purity/--ploidy` override.

### 4.6 `subclonal.py`

`call_subclones(segments, pieces, rho, psi, cfg) -> (calls, alternatives)`

Per segment, with l(n_maj, n_min) = depth log-lik + mixture BAF log-lik:

1. Free fit: maximise l over continuous (n_maj >= n_min >= 0).
2. Best clonal state: maximise l over integer states.
3. lrt_clonal = 2 (free - clonal), p from chi2 with 2 df (1 df for total-only
   segments). Each p is multiplied by (tested genome length / segment length), then
   Benjamini-Hochberg across segments (`clonal_multiplicity = "scan_bh"`). The factor
   is a look-elsewhere correction: the segmentation put a segment of this length at
   the most deviant of about that many positions, so its p-value is selected, not
   uniform under the null; short segments must bring proportionally more evidence.
   A segment is subclonal when q <= 0.05 AND its estimate lies at least a margin from
   the clonal state: b by 0.01 (Battenberg's `maxdist`) or the depth ratio by 3%. This
   is Battenberg's rule (`clonal_rule = "min_deviation"`): the margins are minimum
   effect sizes on the estimate. Battenberg applies it to the haplotype fraction only;
   wafel applies it to depth as well, because with read-based phase sets much of the
   evidence for a small gain or loss is in the depth.
   Version 0.1.0 instead let the clonal state move within the margins and required
   significance beyond them (`clonal_rule = "interval"`), which cost most of the
   sensitivity to subclones near 10% of cells (section 11).
4. If so: fit two states. Candidates are pairs of lattice points that differ by
   at most one copy per allele in the 3 x 3 neighbourhood of the free fit (Battenberg's
   six edge/diagonal solutions, plus neighbours when the fit is near a cell border).
   For each pair maximise l over tau; rank by likelihood; prefer a single-allele change
   unless a two-allele change is better by more than chi2(1, 0.95). Report states,
   fractions, SE and 95% likelihood interval of the fraction; other pairs go to
   `alternatives`. tau outside [0.05, 0.95] is reported clonal. If even the best pair
   fits poorly the segment is flagged `complex` (more than two populations).
5. Adjacent segments with identical calls are merged and re-fitted (as Battenberg's
   merge_segments), once.

Systematic allowances (`systematic_allowance`, since 0.3.0; `subclonal.systematic_view`).
The purity/ploidy fit and its restarts keep the model above; the calls of steps 1 to 4
use: (a) a depth SD of `sqrt(se_r^2 + (sigma_wave r)^2)` per segment, not shrunk by
length, because real depth waves are correlated over tens of megabases, and a minimum
depth deviation of `max(margin_r, floor_z sigma_wave)`; (b) for the haplotype fraction a
one-sided interval inside the likelihood: switched labels can only pull a fraction
towards 0.5, so a state or mixture with expected folded fraction b may have its expected
value anywhere in `[0.5 + (b - 0.5)(1 - 2 flip_frac), b]`, and the haplotype
log-likelihood is its maximum over that interval. The maximum is taken without assuming
a unimodal curve (end points and every local maximum of the curve, `BafCurve.max_in`).
It enters the clonal test, the two-state fit and the likelihood interval of the
fraction, which widens by itself; `dev_b` is the distance of the estimate from the
interval. `flip_frac` is 0.06, or 0.03 with the switch model (`switch_rate` > 0): the
minority share of molecules in clonal LOH of COLO829 and HG008 was 3.9 and 5.6% for
uncut pieces and 1.5 and 2.2% for pieces cut at 50 kb.

`robust_pieces`: the haplotype log-likelihood of every segment is kept per phase set
(per chain with the switch model). A subclonal call whose depth deviation is under its
minimum must keep its haplotype estimate at least `margin_baf` from the allowed fractions
of its clonal state when any one phase set is left out; otherwise, or with a single phase
set, it is reported clonal with flag `one_phase_set`. Significance is not tested again:
leaving out the most supportive phase set always lowers the likelihood ratio, so a
re-test vetoes every call near the cut-off, whole-chromosome events included.

Whether a segment is allelically balanced is decided by a calibrated score test
(`lik.balanced_pvalue`), not by the likelihood ratio, whose null is far from chi-square;
the classification only sets ASCAT's down-weighting in the grid and an informative flag,
and never restricts which state pairs are tried. Where alleles cannot be told apart only
totals are reported (`n_tot1`, `n_tot2`; alleles NaN): male X/Y are `hemizygous`
(n_min = 0); a het desert is read by where the hets were called (`het_source`): from the
normal it is a germline run of homozygosity (`roh`, total only); from the tumour it is
`het_desert`, and because germline callers stop calling hets when the minor haplotype is
under about 15% of reads, the desert bounds the minor copy number: n_min = 0 is reported
only when that bound is below one copy at the fitted purity (LOH, or indistinguishably
a germline ROH), otherwise total only (for example a high amplicon).

### 4.7 `rephase.py`, `plot.py`, `pipeline.py`, `cli.py`

- `rephase`: posterior orientation of every piece given its segment's b_hat; stitches
  confidently oriented phaselets into chromosome-scale haplotype blocks across imbalanced
  segments (union-find with parity, linking through phaselets that span a segment
  boundary). Output `phaselets.tsv`.
- `plot`: genome profile (depth ratio, oriented haplotype fraction, major/minor copy
  number with subclonal states drawn by fraction), sunrise plot, and a lattice plot of
  segments in (r, b) space over the fitted state grid.
- `pipeline.run(...)` and `cli`: `wafel count | fit | plot | run | simulate`. `run.json`
  records versions, parameters and every manual override.

## 5. Tumour-only mode

Nothing in the model needs a normal. Differences are confined to inputs:

- Phased VCF comes from the tumour (ClairS-TO germline calls phased by LongPhase in
  LRSomatic). Somatic variants that slip in are harmless: a read's haplotype is voted
  over all its sites.
- Depth is normalised by GC (and a panel of normals when available) instead of a ratio.
- In high-purity clonal LOH there are no het calls, so reads cannot be tagged. Those
  regions are found as het deserts, segmented out by forced boundaries and reported with
  n_min = 0 and flag `het_desert` when the callability bound allows (4.6). A germline run
  of homozygosity of 500 kb or more looks identical and gets the same call; only a
  normal can tell them apart.
- At moderate purity LOH regions still carry skewed het calls and are handled by the
  ordinary likelihood.

## 6. Thresholds

All in `schema.Config`, each with its reason. The ones that decide calls: BAF margin
0.01 (Battenberg `maxdist`), depth margin 3%, FDR 0.05, tau in [0.05, 0.95],
goodness of fit >= 80, zero-allele genome >= 2% and odd-state genome >= 5% (ASCAT),
homozygous deletion <= 2% (wafel), pass-2 penalty 0.5 * 2 * 2 * log(n_atoms), desert length
>= 500 kb at tagged fraction < 20%, minimum callable minor-haplotype fraction 15%.

## 7. Deliberately out of scope for v0.1

Replication-timing correction, somatic SNV VAFs as a purity cross-check, clustering
subclonal fractions into clones, multi-sample joint calling, mirrored subclonal events
(HATCHet2), ecDNA, ONT-specific tuning (should work from a haplotagged BAM; untested).

## 8. Integration

`nextflow/modules/local/wafel/` follows the LRSomatic conventions (meta maps, conda
`environment.yml` and container with pinned versions, `versions` topic, stub). Inputs
match what LRSomatic already has: LongPhase-haplotagged tumour BAM, optional normal BAM,
phased VCF, Severus breakpoints, reference.

## 9. Tests

Unit tests per module; end-to-end on simulated tables; end-to-end from a simulated BAM
through both tagging paths.

## 10. Validation plan

On simulations (this build):

1. Calibration: clonal genomes, false subclonal calls and false breakpoints.
2. Purity/ploidy recovery across purity, ploidy (incl. WGD) and subclonal burden.
3. Subclonal sensitivity and fraction accuracy vs CCF, segment length, depth, purity;
   coverage of the reported intervals.
4. Ablations: phaselet N50 from 10 kb (no phasing) to 5 Mb; folding vs marginalising.
5. BAM-level end-to-end on a small synthetic genome.

On real data: COLO829 and a second line with their normals against published copy
number; in-silico tumour/normal mixtures with a different mixing fraction on chosen
chromosomes, which creates subclonal copy number with known fractions; head-to-head with
ASCAT, Battenberg (matched short reads where available), Wakhan and SAVANA.

Done for 0.2.0 on the lab's cluster (validation/real/): COLO829 and HG008 (in place of
HCC1395), undiluted, 12 dilutions and 38 mixtures with or without planted subclones;
ASCAT, Wakhan and SAVANA on the undiluted pairs only; Battenberg not run. Not done:
a patient cohort (protocol: docs/HANDOFF_COHORT.md), the container and the Nextflow
module. 0.3.0rc1 has been run on the count
tables of the two undiluted lines only; the plan for the rest is
docs/HANDOFF_REAL_DATA_0.3.md.

## 11. As built: departures from the design, and what review and validation changed

The first implementation followed sections 1 to 10. An independent code review and an
independent simulation benchmark then found the problems below; the text above already
describes the corrected behaviour, and this section records what was wrong.

**Found by review**

- The balanced test used the mixture likelihood ratio against chi-square(1). Its true
  null tail was 4 to 14 times below nominal, and segments classed as balanced were only
  offered diagonal state pairs, so weak single-allele subclones were reported with the
  wrong states. Now a calibrated score test, and no restriction on pairs.
- Haplotype overdispersion was estimated between 100 kb windows but applied as a
  correlation over a whole piece: two different models. Now an estimated dispersion
  factor applied at every scale, plus a fixed piece-level prior.
- In tumour/normal ratio mode the normal's sampling noise was folded into kappa, which
  understated the depth SE of amplified segments by up to 1.6 times. Now carried
  separately.
- The 2% homozygous-deletion cap was attributed to ASCAT. It is wafel's own.
- Het deserts were recognised by comparing a segment's tagged fraction with the median
  over segments, which fails when more than half the segments are LOH, and applied in
  matched mode too. Now detected in segmentation and read by `het_source`.
- Section 1 claimed that a one-copy gain in 10% of cells at purity 0.7 "needs about
  3 Mb". It does not come close; see the limits below.

**Found after the first set of results (raised by J. Demeulemeester)**

- wafel 0.1.0 missed single-copy gains in about 10% of cells (4 of 30 simulated events
  at purity 0.7, 30x, 10 to 40 Mb), where a short-read caller with statistical phasing
  such as Battenberg has about ten times more allele-informative counts per Mb to work
  with and should do better. Two causes, both wafel's own:
  the "interval" form of the margins (above), and a pass-2 penalty of 2 * 2 *
  log(n_atoms), about 70 chi-square units for an interior event against about 20 for
  Battenberg's PCF at gamma = 10. With Battenberg's rule and half the penalty, 19 of
  30, with no false subclonal call in 12 clonal genomes of that experiment (the full
  benchmark then did show a cost, next point); a penalty of 0.35 found 27 of 30 but
  made 10 false segments, so 0.5 is the default.
- That change, run through the full benchmark, cost specificity: clonal genomes with a
  false subclonal segment went from 1 of 48 to 7 of 48, and false breakpoints from 0 of
  678 to 5 of 701. The two changes interact: on 72 clonal genomes (48 of V1, 24 of V6)
  the old defaults made 1 false subclonal segment, either change alone 3 or 4, both
  together 21. All 21 were short (0.2 to 4 Mb, median 1.5 Mb); 12 rested on depth
  alone, 3 straddled a true breakpoint between two clonal states. Cause: the lower
  penalty lets local depth fluctuations through as segments, the minimum-deviation rule
  accepts them, and their p-values are selected (the best of many windows), which
  Benjamini-Hochberg over the segments does not account for. Fix: the look-elsewhere
  factor of section 4.6. On the same genomes it leaves 5 false segments, and finds
  1,275 of 1,600 simulated subclonal events (true purity and ploidy supplied) against
  1,298 without it and 1,045 for 0.1.0; with the factor of a whole human genome
  (2.9 Gb; the simulated genomes are 228 and 474 Mb) 1,261. Scripts and tables:
  `benchmarks/followup/`.
- Purity was over-estimated when much of the genome was subclonal: 0.79 for a true 0.70
  with a third of the genome in subclonal copy-neutral LOH. The grid search lands there
  under every version (ASCAT's distance rewards any purity that makes subclonal segments
  look more nearly integer); wafel 0.1.0 hid it, because its refit was pulled back by
  its maximum step to 0.74, just inside the benchmark's tolerance. The refit itself is
  sound (started at 0.74 it goes to 0.70) but local: at 0.79 the clonal anchors fail the
  clonality test and are left out. Fix: restarts of the refinement, feasibility first
  (section 4.5). On the cached segments of 364 benchmark genomes, fit only: correct
  fits 13 to 24 of 24 in the phasing experiment, 99 to 124 of 160 in the stress design
  with a third of the genome at one cell fraction, 46 to 48 of 48 under added noise,
  unchanged in the clonal genomes (47 of 48 fitted) and the random hg38 tumours (53 of
  60), where one restart happened in 132 genomes. One fit got worse (purity 0.42 to
  0.47 for a true 0.40). Two earlier forms of the rule were rejected on the same
  genomes: without the feasibility step it moved to purities too low for the clonal LOH
  segments (a large subclone read as the clone), and counting segments by the subclonal
  call (with its minimum deviations) rewarded purities at which weak events slip inside
  the margins, which lost 185 of 927 detected events. On 208 held-out genomes (the
  same designs with new seeds, and V4-type genomes at two other purities and three
  other cell fractions) the restarts fixed 56 fits and broke 2: one good fit shifted
  by 0.05 (as on the benchmark), and one doubled candidate that a restart made look
  more parsimonious than the truth. A guard against restarts that raise the fraction
  called subclonal has not been tried. Script and tables:
  `benchmarks/followup/purity_restart_experiment.py`, `benchmarks/followup/README.md`.
- The same experiment tested the alternatives: segmenting on the haplotype fraction
  alone (as Battenberg does) or on depth alone is clearly worse on long reads than the
  joint segmentation (4 and 15 of 30 against 26 at 15% of cells), and BAF-only merges
  balanced gains into their neighbours. Longer, panel-scaffolded phase sets helped
  copy-neutral events but little else, because pass 2 gives every atom its own
  orientation, and wrong joins erased the benefit: the case for the orientation HMM
  under "Known limits".

**Found by validation**

- Purity/ploidy lattice jumps (x2, x3, x0.5) were the weakest point: rank 1 correct in
  39 of 60 random genomes. Now 54 of 60, with the truth at rank 1 or 2 in all 60 and
  every wrong rank 1 flagged. Five of the six remaining errors are whole-genome-doubled
  truths called at half ploidy (flag `preferred_over_x2`), one a near-diploid genome
  called doubled; docs/VALIDATION.md section 4 says which of these are identifiable.
- Tumour-only copy-neutral LOH at high purity was called 1+1. Now a forced desert
  segment with n_min = 0.
- The GC iteration could fail to converge and raised; refinement could strand a nearly
  right solution with every segment called subclonal. Both fixed.
- The simulator stacked losses into arm-level homozygous deletions, which the caller
  rightly rejects; fixed in the simulator.

The second benchmark run used the same designs and seeds that exposed these problems, so
it shows the fixes work there, not that nothing else is wrong.

**Found on real data, and changed in 0.3.0rc1**

wafel 0.2.0 on COLO829 and HG008 (validation/real/REPORT.md) had purity and ploidy right
with a matched normal and found the planted subclones, but called 336 of 2,090 Mb and 627
of 2,500 Mb of clonal genome subclonal, gave intervals that covered the planted fraction
in 107 of 152 calls, and underestimated the fraction where the call rests on haplotypes
(-0.036 in 2+0, -0.038 in 2+1). The count tables of the two undiluted lines
(benchmarks/realcounts/) showed three causes, none of which the simulator had:

- Labels are switched in stretches. In clonal LOH the minor haplotype held 3.9 and 5.6%
  of the molecules of an uncut phase-set piece, against a single-molecule error of 0.8
  and 1.1%. The excess sits in about one inverted stretch per Mb, half of them within one
  10 kb bin, a quarter at the edge of a piece. The normals' counts are binomial per phase
  set, so this is not a haplotype bias of the reference. It pulls every haplotype
  fraction towards 0.5: a clonal segment looks like a mixture with 1+1, and a real
  mixture looks smaller than it is.
- Depth has waves that the bin-scale GC curve does not remove. In HG008 depth follows GC
  over 1 Mb within segments (r = 0.48); in COLO829 it does not (r = -0.15). The 3% margin
  was the only protection, and the sampling SD of a 1 Mb window was already 0.03.
- Some of the calls are real. COLO829 chr18 (65 Mb) and the 1p, 10p and 18 group behave
  as one subclone, as the report found.

Changes, each with a setting that restores 0.2.0 (sections 3, 4.3, 4.5 and 4.6):

- `covariate_refit`: after a first segmentation the GC curve, GC over 1 Mb and any
  column of `--covariates` are fitted within segments, and segmentation is repeated.
- `systematic_allowance`: the sample's own depth wave (`sigma_wave`, from pairs of 1 Mb
  windows inside segments) enters the subclonal test as variance and as a minimum
  deviation of `floor_z` = 3 SD; and the haplotype fraction may lie anywhere between its
  state and a point `2 * flip_frac` of the way to 0.5 (`flip_frac` 0.06).
- `robust_pieces`: a call made by the haplotypes alone must survive leaving out any one
  phase set (flag `one_phase_set`).
- `parsimony_tiebreak: "down"`: the tie-break for fewer subclones no longer moves to a
  higher ploidy (the report's count: it had harmed 11 real fits and helped 8). Exact
  ties of the distance go to the lower ploidy.
- `--tag-mode auto` uses wafel's own read vote when a phased VCF is given.

Four of my own design choices were wrong on first test and are corrected in the code:
`flip_frac` was first taken from 500 kb pieces (uncut pieces lose twice as much); the
wave was first estimated from neighbouring windows along a chromosome, which copy-number
steps inflate; the first form of `robust_pieces` repeated the significance test and
vetoed weak whole-chromosome events; and the losses in the subclonal benchmark came
from exact distance ties and the refit, not from ranking with the allowances as I had
assumed. The record is docs/dev/PLAN_0.3.md with its dated amendments.

Result on simulated genomes built to fail like the real ones (the simulator now has the
measured stretches and megabase GC; benchmarks/realike/): megabases falsely called
subclonal 5,009 to 0.8 over 24 clonal genomes (2,155 to 5.0 in a holdout set), interval
coverage 73 to 96.0% (63 to 96.5%); the standard benchmark's right fits changed by at
most one per design. On the two real count tables
purity and ploidy are unchanged, subclonal segments go from 206 to 29 and from 467 to
138, and every region the report judged real is kept. Those tables were development
data, so that is not a test.

What it costs, and what failed its gate (docs/VALIDATION_0.3.md):

- A whole-chromosome event in under about 12% of all cells that 0.2.0 found on depth
  alone is no longer called without haplotype support: 16 of 48 simulated events at 10%
  of tumour cells, against 22.
- With megabase GC in the simulation, the refit lost 2 of 34 right fits in the holdout
  set (both fitted at three times the ploidy). It is on by default on the strength of
  HG008 and is the first thing the next real-data round decides.
- `sigma_wave` does not estimate the planted wave well (within 30% in 11 of 24 genomes).
  It is used as an allowance, not as a measurement.
- The chain model for phase switches (`switch_rate`, written during the real-data test)
  failed its gate there and in simulation and is off.
- `wafel fit` takes 1.3 to 1.4 times as long on the real tables.

**Other departures**

- chrY is excluded from segmentation when sex is XX. In ratio mode the normal is put on
  a diploid scale, so male X keeps r = 0.5 and `normal_cn = 1` means the same everywhere.
- Pass-1 and phase-set candidates within 2 bins of a supplied SV breakpoint are dropped
  in its favour. Supplied breakpoints remain candidates only.
- Two-state candidates come from the 3 x 3 neighbourhood of the rounded, not floored,
  raw copy numbers. Flag `ambiguous_pair` marks pairs that fit equally well; 50%
  (1,1)+(2,0) is exactly 50% (1,0)+(2,1).
- Departures from ASCAT's search: purity lower bound 0.05 (ASCAT 0.2); a solution at
  purity 1 is always allowed; ploidy is computed from called, not continuous, states.
- Intervals on subclonal fractions are statistical and conditional on purity and ploidy.

**Known limits**

- Unknown orientation. A phase set whose own signal-to-noise is below about 1.5 says
  little about which side of 0.5 it is on, and the mixture likelihood is nearly flat
  (quartic) around b = 0.5. Subclonal events that change depth are found and localised
  through depth; copy-neutral ones on a balanced background are detected as "not
  balanced" before their edges can be placed, so the call spreads over the flanks, the
  fraction is diluted and its interval under-covers.
- A large subclonal burden at one cell fraction near 1/2 or 1/3 is, on distance alone,
  as well explained by a doubled or tripled clonal genome. The 5% rule decides; both
  solutions are listed and flagged.
- Pieces are joined across an undetected phase switch, which biases b towards 0.5.
  Since 0.3.0rc1 the likelihood allows for it with a fixed one-sided interval
  (`flip_frac`); a chain model with a switch probability exists (`switch_rate`) and is
  off, because it did not pass its gates. The allowance is one number for all samples:
  where labels are cleaner than assumed, fractions run high by about 0.015.
- Depth below about 20x: fits become unreliable. On real mixtures all four wrong fits
  with planted subclones were at 20x.
- Replication timing is corrected only as far as it follows GC over 1 Mb, or through a
  track given with `--covariates`. The rest is allowed for, not removed, which is why
  small subclones now need their haplotypes.
- Tumour-only at low purity failed on real data (purity 0.74 and ploidy 5.0 for COLO829
  at a tumour fraction of 0.4) and nothing has been changed for it.
- 0.3.0rc1 has not been run on any real sample other than the two it was built on.
