# wafel 0.3.0, caller branch: decisions the plan did not make

Branch `dev-0.3-caller`. One entry per decision, dated, with the reason. The plan is
`docs/dev/PLAN_0.3.md`.

## 23 December 2026

**WP2, the ploidy bound is a module constant.** `fit.PARSIMONY_MAX_PLOIDY_RATIO = 1.25`
sits next to the other constants of the ranking (`AMBIGUOUS_REL`, `PARSIMONY_MIN_DIFF`)
rather than in `Config`; the `Config` field is the mode (`parsimony_tiebreak`). The
bound is inclusive (a ploidy of exactly 1.25 times the leader's may move). The leader is
the first accepted solution after the purity restarts, the same solution whose distance
defines the 10% window. With "down", the tie-break chooses the least subclonal solution
among the admissible ones; it does not fall back to an inadmissible one.

**WP2, the experiment writes extra columns.** `ranking_rule.csv` has the columns of
`purity_restarts.csv` plus `tiebreak_fired` (any listed solution carries
`fewer_subclonal`), `frac_subclonal_hat` and `fit_seconds`. "Fired" is counted on any
listed solution and not only rank 1, because the lattice rule runs after the tie-break
and can move another solution in front of the one it chose.

**WP5, `tag_mode="auto"` has no `Config` field.** The plan asks for every change of
behaviour to sit behind a `Config` field whose other value restores 0.2.0. Haplotagging
is chosen by `--tag-mode`, not by `Config`. The only input that changes behaviour is a
tagged BAM with a VCF (0.2.0: tags; now: the vote), and `--tag-mode tags` restores 0.2.0
there. An untagged BAM with a VCF is voted on and a BAM without a VCF uses its tags in
both versions. So no field was added.

**WP5, warnings: one line for all flags.** When the chosen solution carries several of
the five flags, one warning names all of them. The warning is raised at the end of the
table pipeline (after rephasing), so it is logged after every warning of the earlier
steps; `write_outputs` then logs the files it wrote. The kappa warning follows the flag
warning. `kappa_raw` was already in the noise record of `run.json` in 0.2.0; nothing
was added there.

**WP5, a bug found on the way: `wafel run` lost its warnings from `run.json`.**
`pipeline.run` wrote the outputs inside the block that collects warnings, and the block
adds them to `info["warnings"]` only when it ends, so `run.json` of a BAM run held at
most the warnings of the plots (`wafel fit` was not affected). This may be why the real
data runs reported "Warnings: none". `write_outputs` now runs after the block; a test
covers it.

**WP5, lattice plot: the 99.5th percentile is an observed value.** `np.percentile(...,
method="lower")`. With linear interpolation and fewer than 200 phased segments, one
extreme segment pulls the cut most of the way towards itself and nothing is cut; with
"lower" the cut is an observed depth ratio. The axis keeps its margin of 12% of the span
beyond the cut, and only segments beyond the axis are counted as not shown. With fewer
than 200 phased segments the highest segment is therefore hidden whenever it lies more
than that margin above the next one (an amplification, say); the plot says so.

## 23 December 2026, phase 2 (after the plan's amendments of the night)

**P0.** `dev-0.3` (9878b92) and `real-data` (bb57e79) merged without conflicts. The tests
that relied on `tag_mode="auto"` choosing tags with a VCF were already changed in
ca61792.

**WP4 (`covariate_refit`), choices the plan left open.**
- Where: `pipeline.segment_tables`, used by `wafel run`, `wafel fit` and the benchmark
  chain (`benchmarks/wbench/evaluate.run_chain` now calls it, so that the benchmark fits
  what a run fits; `run_chain_variant` of V8 is unchanged and so has no refit).
- What is fitted: the log depth ratio (tumour/normal in matched mode) after the first
  normalisation, so the refit corrects what the first GC curve left.
- Bin-scale GC curve: the strata medians of `normalise._fit_curve` on the bin residuals
  from the median of their segment; linear terms: 1 Mb windows (aligned to the
  chromosome, a window enters with at least half its bins in one segment), weighted by
  molecules, response and covariates centred per segment by weighted means (a
  within-segment regression). Huber regression, k = 1.345 robust SDs (MAD), by
  iteratively reweighted least squares; SEs from the last weighted step. The bin curve
  and the linear terms alternate three times. At least 20 windows for a linear fit.
- `gc_1mb`: the n_valid-weighted mean GC of a centred 1 Mb window of bins.
- Covariate tables are mapped to bins by the overlap-weighted mean of overlapping rows;
  bins without a value are not corrected for that covariate and windows without one are
  left out of the fit.
- Applied to all bins (masked ones too), linear terms around the genome-wide mean of the
  covariate over unmasked bins; then `expected` is rescaled to an unmasked autosomal
  median ratio of 1.
- Recorded in run.json `normalisation.covariates`: names, slopes and SEs (log scale, per
  unit of the covariate), covariate means, variance explained (weighted R^2 of the
  centred window values) and the window count.
- On the real counts (D1, after P1): slope of `gc_1mb` -0.30 +/- 0.023 (COLO829) and
  0.96 +/- 0.030 (HG008), against the reference -0.15 and 0.69 measured on 0.2.0
  segments without the bin curve refitted; variance explained 0.07 and 0.33.

**WP3 (P2 depth, P3 haplotypes, `robust_pieces`), one commit.** Depth and haplotype
allowances share the switch `systematic_allowance` and one function
(`subclonal.systematic_view`), so they were not split into two commits; D1 was run for
P2 alone with `flip_frac` 0 and `robust_pieces` off.
- The allowances live in a shallow copy of the prepared segments that only the calling
  stage sees (`call_prepared`); the refinement, the restarts and `_off_lattice` keep the
  0.2.0 model, as the plan asks. The ranking (tie-break, lattice rule, flags) reads the
  calls, so it sees the calls made with the allowances.
- `sigma_wave * r` uses the observed ratio r of the segment.
- `sigma_wave` windows: 1 Mb aligned to the chromosome, unmasked autosomal bins, at
  least half the bins present; sampling variance per window kappa (1/n + 1/m) with m the
  normal's molecules in ratio mode; the median over the windows used is subtracted. Lag
  pairs are windows exactly five apart. Recorded in the noise record of run.json:
  `sigma_wave_lag`, `sigma_wave_seg`, `sigma_wave`, window counts, and as a diagnostic
  only the lag estimate over pairs inside one segment (now `sigma_wave_lag_segment`,
  see below).
  Reason for the diagnostic: on the 240 Mb mini genome with five copy-number steps the
  lag estimate was 0.029 with no simulated waves at all, because about 17% of the 147
  pairs straddle a step and the MAD does not absorb that share; within segments it was 0.
  This bears on gate F5 (V1 under 0.01); the estimate was not changed, since the plan
  defines it and the real reference numbers were computed that way.
- The maximum of the haplotype curve over the allowance interval is exact without a
  shape assumption: the curve's interior local maxima are located once per curve (grid
  B_MLE_FINE, polished), and the maximum over an interval is the largest of the two end
  values and the local maxima inside. Tested against a dense brute force on a curve from
  pieces and a bimodal one. A first version with a range-maximum table cost 33% more fit
  time; this one 9% on the 400-segment test.
- The free fit is unchanged (it reaches any b anyway); on the boundary n_min = 0 it uses
  the interval too, so the free fit is never below the clonal one.
- `flip_frac` None resolves to 0.03 / 0.06 by `switch_rate` (`subclonal.flip_frac_of`);
  values outside [0, 0.5) are refused.
- Diagnostic `flip_frac_est` (the name `d1_check.py` reads): 100 kb windows of one phase
  set with at least 20 tagged molecules, oriented when one haplotype leads by 2.576
  binomial SDs; phase sets with at least 3 oriented windows; share of molecules in
  windows against the majority orientation of their phase set. Warning above twice
  `flip_frac`. D1: 0.038 (COLO829) and 0.042 (HG008).
- `robust_pieces`: checked only for calls whose depth deviation is under its minimum.
  Leaving out a phase set re-derives the raw copy numbers from the new haplotype
  estimate, takes the best clonal state among the same neighbourhood, refits free, and
  asks for both p_adj <= k fdr / m (the Benjamini-Hochberg cut-off of the whole test, k
  significant of m tested, with the segment's own look-elsewhere factor) and a distance
  of at least `margin_baf` from the allowed fractions. A first version took the largest
  p_adj called significant as the cut-off; with a single significant segment that is
  the segment's own p, so any leave-one-out failed (found by the switch-rate test of
  b527b40, a 60 Mb subclonal LOH with 239 phase sets).
- Per phase set rows: pieces of one phase set in one segment are summed; with the switch
  model the chain rows are per phase set already. The segment's curve is still the sum
  in piece order (as 0.2.0), so the reproduction is exact.
- Regression test: `tests/data/v020_mini_*.tsv`, written by the clean 0.2.0 tree
  (/home/claude/wafel_020, 827e594) from a simulated mini genome after a TSV round trip;
  with `parsimony_tiebreak="any"`, `covariate_refit`, `systematic_allowance` and
  `robust_pieces` off the calls and solutions agree to 1e-9 relative.

**`Config.wave_lag_pairs` (asked for by the lead, 23 December).** "chromosome" (default,
the plan's definition) or "segment" (pairs of windows 5 Mb apart only inside one segment
of the final segmentation). Both lag estimates are always written to the noise record
(`sigma_wave_lag_chromosome`, `sigma_wave_lag_segment`); `sigma_wave_lag` is the one in
force. F5, F1, F2 and D1 are run for both; the lead decides the default.

**Exact distance ties (24 December).** The two V1 genomes lost with the covariate refit
(tumour-only, purity 0.3, aberrant; fitted 0.44 / 4.14 and 0.43 / 4.34) are not a defect
of the refit: in both the two leading solutions are the exact equivalence of ASCAT below
purity 0.5 (purity rho / (1 - rho) with one more copy of every allele), with distances
equal to six digits (0.002199 and 0.002199; 0.001444 and 0.001444), and their order was
set by rounding noise. Refit variants changed depth by at most 0.02% (linear part only)
and still flipped the order. Fix: distances equal to 6 significant digits are a tie,
broken by the lower ploidy (`fit.DISTANCE_TIE_DIGITS`, `fit._rank_key`). No `Config`
field: the order of such ties in 0.2.0 depended on the last digits, so there is no 0.2.0
behaviour to restore. The regression test against 0.2.0 still passes. With it both V1
genomes and one of the three lost V3 genomes (cnloh, CCF 0.1, purity 0.4) are right
again.

**The two other V3 genomes lost with P3 (24 December).** cnloh, CCF 0.3, purity 0.4 at
30x and 0.7 at 60x: the covariate refit causes both (all other switches off: right;
refit alone: wrong). It finds a real megabase GC effect that the first GC curve left in
these tumour-only genomes (`gc_1mb` slope 0.26 +/- 0.037 and 0.16 +/- 0.034; median
ratio by bin-GC fifth 0.990 to 1.011 before, 0.996 to 1.003 after) and moves segment
ratios by at most 1%; that is enough to reorder these two genomes, which 0.2.0 already
flagged `ambiguous;alt_higher_ploidy_explains_subclonal`. Not a defect; no restriction
of the refit was made, since the slopes are 5 to 7 SE from zero and correct a residual
GC effect. The new first solutions carry `mostly_subclonal` and `alt_higher_*`.

**`Config.rank_with_allowance` (asked for by the lead, 24 December).** Default False:
each evaluated solution is called twice, once with the allowances (the calls reported)
and once as in 0.2.0 (`systematic_allowance` and `robust_pieces` off), and the second
gives the subclonal fraction and the clonal states that the parsimony tie-break, the
lattice rule (odd fraction, clonal homozygous deletions) and the comparing flags
(`alt_*`) use. `mostly_subclonal` and the `frac_subclonal` column stay on the reported
calls. The plain call is a full call (two-state fits included), because a segment with a
fraction outside `tau_min` is reported clonal, which only the two-state fit can tell.
On the three V3 genomes it was asked for it changes nothing: of the three, one was an
exact distance tie (fixed in 4576acb) and two come from the covariate refit (above).

**`robust_pieces`: the significance re-test is dropped (asked for by the lead, 24
December).** In the V9b dev refit four whole-chromosome events (34 to 93 Mb, dozens of
phase sets) were vetoed as `one_phase_set`: leaving out the most supportive phase set
always lowers the likelihood ratio, so a call near the cut-off failed the re-test
whatever its size. The rule is now the plan's: a call that rests on haplotypes fails
only with a single phase set, or when leaving out one phase set brings the deviation of
the haplotype estimate from the allowed fractions of its clonal state under `margin_baf`.

**`wave_lag_pairs` default "segment" (the lead's decision, 24 December).** On the
standard benchmark V3 events found with the true purity were 852 of 1,024 with
"chromosome" and 975 with "segment" (results_030_p3, results_030_p3seg); D1 target
megabases still called 0 of 183 and 4.5 of 192 with "chromosome", 0 and 5.0 with
"segment".
