# Handoff: confirming wafel 0.3.0 on real data

For the agent (or person) on the cluster who ran `validation/real` for wafel 0.2.0. The
rules of `docs/HANDOFF_REAL_DATA.md` hold unchanged: patient data stays on the cluster,
nothing unpublished goes into the repository, stop points as written there.

## Why this run is needed

0.3.0 was developed on simulations and on the count tables of the two undiluted lines
(COLO829 and HG008, tumour and normal). Those two tables are therefore development data:
that 0.3.0 does well on them shows only that the changes do what they were built for.
What 0.3.0 has never seen: the dilutions (stage 2), the planted mixtures (stage 3), any
tumour-only run, and any other sample. Those are the test.

## What changed, in one table

Every row has a `Config` field (set with `--config FILE.json`) whose other value restores
0.2.0. With all of them at their 0.2.0 value, `wafel fit` reproduces the 0.2.0 segment
tables of both lines exactly.

| Change | Field and default | 0.2.0 value |
|---|---|---|
| Megabase GC and optional covariates fitted within segments, then a second segmentation | `covariate_refit: true`; `--covariates FILE` | `false` |
| The sample's own depth wave enters the subclonal test as variance and as a minimum effect of 3 SD | `systematic_allowance: true`, `floor_z: 3`, `wave_lag_pairs: "segment"` | `false` |
| A haplotype fraction may sit up to 12% of its distance closer to 0.5 than its state | `flip_frac: null` (0.06; 0.03 with `switch_rate` > 0) | `systematic_allowance: false` |
| A haplotype-only call must not hang on one phase set | `robust_pieces: true` | `false` |
| The tie-break for fewer subclones may not raise the ploidy | `parsimony_tiebreak: "down"` | `"any"` |
| Exact ties of the distance go to the lower ploidy | no field | order was arbitrary |
| Read vote instead of BAM tags whenever a phased VCF is given | `--tag-mode auto` | `--tag-mode tags` |
| Phase switches inside phase sets | `switch_rate: 0` (off, as before) | `0` |

Not changed: the tumour-only model, the purity restarts, segmentation.

## Runs

Use the commit of the tag `v0.3.0` (or the head of `main` after the merge) and record it.

**A. From the stored count tables, no recount** (`wafel fit`). All fits of stages 1 to 3
that `validation/real/results` holds for 0.2.0, with these named variants:

| Variant | Config |
|---|---|
| `default` | none |
| `v020` | `{"covariate_refit": false, "systematic_allowance": false, "robust_pieces": false, "parsimony_tiebreak": "any"}` (must reproduce the stored 0.2.0 rows; check this first) |
| `no_refit` | `{"covariate_refit": false}` |
| `no_allowance` | `{"systematic_allowance": false, "robust_pieces": false}` |
| `switch` | `{"switch_rate": 0.15}` (then `flip_frac` is 0.03 by itself) |
| `timing` | `default` plus `--covariates` with the replication-timing track of the report (ENCODE, mean of 15 lines) as a table `chrom, start, end, timing` |

**B. With the read vote.** The stage 3 mixtures built with wafel's own tags
(`vote_fits.tsv`) again with `default`. From 0.3.0 a tagged BAM with a VCF is voted on by
default, so new counts differ from the stored BAM-tag counts.

**C. Samples that were not used so far.** At least one matched pair that is neither
COLO829 nor HG008, through stages 1 and, if a truth exists, 3. HCC1395 with its normal
was the first choice before HG008 replaced it and would do. Lab cohorts (stage 4) stay
local and are optional.

## Gates, fixed here before any of these runs

Right fit: purity within 0.05 and ploidy within 0.2. "0.2.0" is the stored row of the
same sample.

| Gate | Condition | 0.2.0 |
|---|---|---|
| G0 | Variant `v020` reproduces the stored 0.2.0 purity, ploidy and subclonal megabases | by construction |
| G1 | Right fits with `default`: undiluted 2 of 2; dilutions at 30x at least 11 of 12; stage 3 mixtures at least as many as 0.2.0 | 2 of 2; 11 of 12; 32 of 38 (BAM tags) |
| G2 | Stage 3, fits right in both versions: megabases called subclonal on clonal truth outside the planted events at most half of 0.2.0 on average | 339 Mb |
| G3 | Stage 3, right fits: planted events at f of 0.2 or more found, as a count, at least 95% of 0.2.0; f = 0.1 reported, not gated | 133 of 134; 27 of 40 |
| G4 | Stage 3, right fits: the interval covers the planted fraction in at least 85% | 70% |
| G5 | Stage 3, purity and ploidy given: mean error of the fraction in 2+0 and 2+1 at most half of 0.2.0 in size | -0.036, -0.038 |
| G6 | Controls of stage 3: no planted-chromosome event called subclonal where none was planted | 0 of 40 |
| G7 | `timing` against `default`, HG008 fits: `sigma_wave` (noise record of `run.json`) at least 20% lower and no right fit lost | not run |

Expected weak points, from the simulations (docs/VALIDATION.md, section on 0.3.0):

- G3 at purity 0.4. A planted event in under about 12% of all cells (f times purity)
  that 0.2.0 found on depth alone is now called only when the haplotypes show it.
- The estimate of the fraction assumes label errors of the measured size. Where labels
  are clean it runs high by about 0.015.
- `switch`: on the two undiluted lines it called slightly more of the unsupported
  megabases than `default` (3.0 against 0.8 of 183 Mb, 10.6 against 6.9 of 192 Mb), so it
  is off. Its strength, the fractions in mixtures, could only be tested in simulation.

## What to report

One table per gate with the counts for every variant, the list of fits that changed
between 0.2.0 and `default` in either direction, and for the undiluted lines the
megabases still called subclonal by class of `benchmarks/realcounts/d1_targets.tsv`
(`depth_only`, `towards_half`, `other`). For every `default` run also the noise record
(`sigma_wave`, both legs, `flip_frac_est`) and the covariate slopes from `run.json`.
If G0 fails, stop and report: everything else depends on it.

## Not asked

Tumour-only at low purity (no change was made for it), other callers, and containers.
