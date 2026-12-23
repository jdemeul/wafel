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
