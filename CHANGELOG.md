# Changelog

Calls change between these versions. Every result records its version and settings in
`run.json`.

## 0.3.0rc1 (24 December 2026, branch `dev-0.3`, release candidate)

Written against the first test on real data (`validation/real/REPORT.md`). Tested on
simulations and on the count tables of the two undiluted lines of that test; not yet on
other real data (`docs/HANDOFF_REAL_DATA_0.3.md`). Details and every gate:
`docs/VALIDATION_0.3.md`.

**Changed defaults.** Each has a setting that restores 0.2.0; all of them together are
`validation/real/config/0.3/v020.json`, which reproduced the 0.2.0 segment tables of
both real lines exactly.

| Change | Setting, default | 0.2.0 |
|---|---|---|
| Depth covariates are fitted within segments after a first segmentation (the GC curve, GC over 1 Mb, columns of `--covariates`), then segmentation is repeated | `covariate_refit: true` | `false` |
| The sample's own depth wave enters the subclonal test as variance and as a minimum deviation of 3 SD | `systematic_allowance: true`, `floor_z: 3`, `wave_lag_pairs: "segment"` | `systematic_allowance: false` |
| A haplotype fraction may lie up to 12% of its distance closer to 0.5 than its state, for switched labels | `flip_frac: null` (0.06; 0.03 with `switch_rate` above 0) | `systematic_allowance: false` |
| A call made by the haplotypes alone must survive leaving out any one phase set | `robust_pieces: true` | `false` |
| The tie-break for fewer subclones may not move to a higher ploidy | `parsimony_tiebreak: "down"` | `"any"` |
| Solutions whose distances agree to six significant digits go to the lower ploidy | none | order of the grid |
| `--tag-mode auto` uses wafel's own read vote whenever a phased VCF is given | `--tag-mode tags` for the BAM's tags | BAM tags when present |

**Added**

- `--covariates FILE` for `wafel fit` and `wafel run`: a table `chrom start end` with one
  numeric column per covariate, for example replication timing.
- `switch_rate`: phase switches inside a phase set, as a chain over windows of 50 kb.
  Off by default: it did not pass its gates on real mixtures or in simulation.
- `run.json`: `sigma_wave` with both of its estimates and `flip_frac_est` in the noise
  record; fitted covariates with slopes and SE under `normalisation.covariates`.
- Segment flag `one_phase_set`. Warnings at the end of a run for ambiguity flags
  (`ambiguous`, `mostly_subclonal`, `alt_lower_ploidy_subclonal` and relatives) and for a
  raw `kappa` below 1.
- Simulator: label errors in stretches as measured in real LOH (profiles `real_tags`,
  `real_vote`), a depth field correlated with GC over 1 Mb, covariate tracks.
- Benchmarks V9a, V9b and V10 on real-like genomes, with development and holdout sets
  (`benchmarks/realike/`), and the diagnosis of the real count tables
  (`benchmarks/realcounts/`).
- `validation/real/`: report, log, result tables and Nextflow workflow of the real-data
  test of 0.2.0, written on the lab's cluster.
- `validation/cohort/` and `docs/HANDOFF_COHORT.md`: protocol and tools for running wafel
  on a patient cohort where the data are held, with a fixed aggregate report as the only
  thing that leaves. Not run.

**Fixed**

- `wafel count` stopped on the string tags `HP:Z:1-1` and `HP:Z:2-1` that LongPhase-S
  and LongPhase-TO write.
- One extreme segment made the lattice plot unreadable; the depth axis is cut at the
  99.5th percentile of the segments.

**What to expect when moving from 0.2.0**

- Far fewer subclonal calls on real data: 206 to 29 and 467 to 138 segments in the two
  undiluted lines, with purity and ploidy unchanged.
- Wider intervals on the cell fraction (median width 0.055 to 0.091 in simulation), which
  now cover the truth at about the stated rate there.
- A whole-chromosome event in under about 12% of all cells is no longer called on depth
  alone.
- `wafel fit` takes 1.3 to 1.4 times as long.
- Not changed: tumour-only, the purity restarts, the segmentation penalty.

**Open before 0.3.0** (decided by the next real-data round): whether `covariate_refit`
stays on, whether `switch_rate` stays off, and whether `--tag-mode auto` keeps the read
vote.

## 0.2.0 (21 December 2026, `main`, commit 827e594)

First version in this repository: matched and tumour-only modes, the commands `run`,
`count`, `fit`, `plot` and `simulate`, a Nextflow module and a Dockerfile (neither run),
and 412 simulated genomes (`docs/VALIDATION.md`). Changed against 0.1.0:

- Subclonal test with Battenberg's rule (deviation from the nearest clonal state beyond
  a margin, and significant) in place of the interval rule; segmentation penalty halved
  (`seg_penalty: 0.5`); a look-elsewhere factor in the test. The settings of
  0.1.0 remain as `{"clonal_rule": "interval", "clonal_multiplicity": "bh",
  "seg_penalty": 1.0}`.
- Purity restarts: the refit of the leading solutions starts from several purities
  (flag `purity_restart`; `purity_restarts: []` switches them off).
- Homozygous deletions tested (benchmark V8).

## 0.1.0 (December 2026, not published)

The first build: counting, normalisation, joint segmentation, ASCAT-type fit, two-state
subclonal calls with intervals. What review and the first benchmark changed is in
`docs/DESIGN.md`, section 11.
