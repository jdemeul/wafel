# Calibration of the real-like simulator (WP1 of wafel 0.3.0)

Acceptance of the simulator with the caller of wafel 0.2.0 (this tree's caller modules are
those of 827e594) on the V9 `dev` genomes, against the targets of `docs/dev/PLAN_0.3.md`
section 2 and its amendments of 23 December (night and late night). Every number below is
read from `baseline_0.2.0/summary/*.tsv`, which `wbench/realike_summary.py` computes from the
per-genome and per-event tables next to it. How the settings were reached: `docs/dev/LOG_0.3_sim.md`.

## Settings

- `real_tags`: switch rate 0.15 per Mb, `eps_tag` 0.010, inverted stretches (flip 1) with
  the measured length classes and rates (`simulate.STRETCH_CLASSES`) times 0.85, 0.891 per Mb
  in all.
- `real_vote`: switch rate 0.15 per Mb, `eps_tag` 0.003, the stretches of 40 kb or more as
  for `real_tags`, none shorter (0.198 per Mb).
- Timing field: SD 0.008 (`tri`, COLO829-like) or 0.027 (`hypo`, HG008-like), correlation
  lengths 1.5 and 20 Mb; `timing_gc_corr` 0.85 for `hypo` at 0.027, else 0.
- Matched normal 30x throughout; tumour 30x (V9b also 20x).

## Targets

Denominators: the clonal truth of a V9a genome is 2,864 Mb; V9 `dev` has 24 V9a and 40 V9b genomes.

| Target | Condition | Achieved | Met |
|---|---|---|---|
| T1 (amended) | V9a, purity 1, `real_tags`, per genome: clonal truth called subclonal on depth alone 0.5 to 3% (timing 0.008) or 4 to 9% (0.027); on a haplotype fraction pulled towards 0.5 on an imbalanced state 1 to 8% | tri/0.008: depth 0.00% (0.0 Mb), towards 0.5 0.56% (16.0 Mb); tri/0.027: 4.72% (135.1 Mb), 2.54% (72.7 Mb); hypo/0.008: 0.00% (0.0 Mb), 0.78% (22.5 Mb); hypo/0.027: 1.02% (29.1 Mb), 1.34% (38.4 Mb). 1 of 4 genomes meets both | no |
| T2 | V9b, purity and ploidy given: mean error of the fraction -0.06 to -0.02 in 2+0 and 2+1 | 2+0: -0.0234 over 68 events; 2+1: -0.0231 over 52 events (real -0.036, -0.038) | yes |
| T3 | V9b, right fits: 95% intervals cover the planted fraction in 55 to 80% | 120 of 165 (73%) (real 70%) | yes |
| T4 | `kappa` 1.05 to 1.3 and `phi_b` 1.0 to 1.4 in at least 90% of the 64 matched V9 genomes | both in 50 of 64 (78%); `kappa` in 51, median 1.068 (1.028 to 1.124); `phi_b` in 62, median 1.141 (1.000 to 1.442) (real 1.14 and 1.19) | no |
| P1 | V9a, purity 1, `real_tags`: minority share in clonal LOH, uncut pieces 3 to 6.5%, 50 kb 1.2 to 2.8%, 10 kb 0.7 to 1.8% (mean of 4 genomes weighted by LOH segment Mb) | uncut 4.73%, 50 kb 2.28%, 10 kb 1.41% (500 kb 3.57 to 4.24% by genome). Real COLO829 / HG008: 3.9 / 5.6, 1.5 / 2.2, 0.9 / 1.4% | yes |
| P2 | Same genomes: mixed 100 kb windows 5 to 7%; pieces of 500 molecules or more above 10% minority 6 to 14% (pooled) | mixed 6.52%; pieces above 10% 13.02% (per genome 12.6 to 14.2%) | yes |
| P3 | V9a, purity 1, `real_vote`: mixed 100 kb windows 2 to 3% (pooled) | 2.79% (2.51 to 2.92% by genome) | yes |
| G1 | V9a, `hypo`, purity 1, timing 0.027: r between 1 Mb log depth ratio and 1 Mb GC within segments of 5 Mb or more, 0.38 to 0.58 in each | `real_tags` r 0.448 (slope 0.67, 2,307 windows); `real_vote` r 0.434 (slope 0.66, 2,687 windows). Real HG008 0.48, slope 0.69 | yes |

Definition of a mixed window (fixed before calibration, `wbench/phasing_stats.py`): a 100 kb
window of one phase set with 20 or more tagged molecules in clonal LOH, in which the minority
label holds more than 10% of them.

Further phasing statistics of `real_tags` at purity 1 (`v9a_genomes.tsv`, columns `st_*` and
`ph_*`; tri 0.008 / tri 0.027 / hypo 0.008 / hypo 0.027; real COLO829 / HG008 in brackets):
inverted stretches 0.96 / 0.83 / 0.83 / 0.82 per Mb (1.05 / 1.05) holding 4.39 / 3.54 / 3.80 /
4.04% of the molecules (3.3 / 4.6), 27 / 29 / 32 / 30% at a piece edge (22 / 25); molecules
against their own 10 kb bin 1.45 / 1.35 / 1.36 / 1.35% (0.77 / 1.07).

## Why the missed targets are missed

- **T1, depth alone.** At timing 0.008 no clonal truth is called subclonal on depth alone
  (0 of 2,864 Mb in both genomes; target at least 14 Mb, real COLO829 1.3%). A field of SD
  0.8% stays under the 3% margin. At 0.027 the `hypo` genome, whose field follows GC
  (G1), gives 1.02%. In iteration 1 (LOG; earlier label-error model, no GC coupling) the
  same genome had 95.7 Mb (3.34%) on depth alone, so the coupling appears to have lowered
  it; that was not tested separately.
- **T1, towards 0.5.** 0.56 and 0.78% at timing 0.008 against a floor of 1%; the measured
  label errors pull fractions towards 0.5 in fewer segments than in COLO829 (7.5%, of which
  5 points are one 106 Mb segment).
- **T4.** `kappa` of the simulator's depth is 1.03 to 1.12 whatever the settings (the
  sampling of molecules plus `fixed_pattern_sd`); none of the parameters allowed to change
  moves it. The two `phi_b` values above 1.4 are the `hypo` genomes at purity 1 with
  `real_tags` (1.442 and 1.439).

As instructed, nothing was tuned after the measured stretch structure was in place.

## Baseline results with the 0.2.0 caller (`dev`)

**V9a** (24 genomes): right fits 23 of 24 (wrong: `hypo`, purity 0.4, `real_tags`, timing
0.027, fitted 0.484 / 1.600, with 1,926 Mb called subclonal). Mean Mb of clonal truth called
subclonal per genome (of 2,864), by factor (`v9a_by_factor.tsv`): `tri` 234.7, `hypo` 182.8;
purity 1.0 70.2, 0.7 221.7, 0.4 334.3; `real_tags` 347.0, `real_vote` 70.5; timing 0.008 6.3,
0.027 411.2. Of the total, depth alone carries 311.6 of 347.0 Mb (`real_tags`) and 67.0 of
70.5 (`real_vote`).

**V9b** (40 genomes): right fits 33 of 40 (`tri` 20 of 20; `hypo` 13 of 20, wrong: purity
0.4 f 0.5 at 20x and 30x, 0.24 / 3.05 and 0.24 / 3.01; purity 0.7: f 0.5 at both depths
(0.52 / 3.02 and 0.52 / 3.05), f 0.7 at both depths (0.42 / 4.47 and 0.42 / 4.52), f 0.3 at
20x (0.42 / 4.57); truth ploidy about 1.5). Events found in right
fits (subclonal calls over half the event), by f: 0.1 22 of 48, 0.2 46 of 48, 0.3 42 of 42,
0.5 24 of 24, 0.7 36 of 36. Fraction error with purity and ploidy given (exact state pairs):
1+0 -0.018 (72 events), 2+0 -0.023 (68), 2+1 -0.023 (52), 2+2 -0.006 (19). Interval coverage:
right fits 120 of 165 (73%); with purity and ploidy given 115 of 211 (55%).

**V10** (48 genomes): doubled genomes right in 20 of 24 (10 of 12 with default noise, 10 of
12 with `real_tags`; the 4 wrong are halved fits at 5% odd genome, 3 of them at purity 0.7);
near-diploid genomes with a subclone in 45 to 55% of the cells right in 1 of 24 (1 of 12
default, 0 of 12 `real_tags`), the other 23 fitted as doubled with the truth at rank 2 (19)
or 3 (4).

## Data and how to fit them again

- Cached count tables: `benchmarks/cache/realike/dev/` (112 genomes, git-ignored; one
  `<key>.pkl.gz` with tumour and normal bins, hap, truth, events, covariate tracks
  `rt_0.5`, `rt_0.9` and the realised timing factor; a `<key>.json` with the simulator
  settings) and `benchmarks/cache/realike/holdout/` (built with the same settings, not fitted).
- Refit with another source tree and settings, never simulating:

      PYTHONPATH=/path/to/clone/src python benchmarks/realike/fit_cached.py \
          --only v9a,v9b,v10 --set dev --jobs 1 --outdir OUTDIR [--config field=value ...]

  It writes the same tables, `run_info.json` (path of the wafel used) and `OUTDIR/summary/`
  with this file's targets.
- Run time with one worker: 1,723 s for the 112 `dev` genomes; an hg38 genome took a median
  24.5 s (simulation 6.1, segmentation 8.4, fit 4.6 s). Building the 112 holdout genomes
  took 470 s with one worker. A refit of the 48 V10 `dev` genomes with the tree of 827e594 on
  PYTHONPATH reproduced the baseline exactly (purity, ploidy, false subclonal Mb, kappa,
  phi_b; 105 s).
