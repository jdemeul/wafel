# wafel: validation on simulated data

<!-- GENERATED FILE. Edit benchmarks/VALIDATION.template.md and run
     python3 benchmarks/make_report.py ; every number below comes from the TSVs in
     benchmarks/results via benchmarks/wbench/summarise.py. -->

> **This report is for wafel 0.2.0** and is kept as the record of that version. What
> changed in 0.3.0rc1, and how the same benchmarks came out with it, is in
> `docs/VALIDATION_0.3.md` (tables in `benchmarks/results_0.3/`). wafel 0.2.0 on real
> data is in `validation/real/REPORT.md`.

Results of the following runs (412 simulated genomes, 2952
CPU seconds in total):

| experiment | finished | simulated genomes | CPU seconds (sum over tasks) | workers | quick |
|---|---|---|---|---|---|
| v1 | 2026-12-21T16:18:27 | 72 | 107 | 2 | False |
| v2 | 2026-12-21T16:18:27 | 60 | 1295 | 2 | False |
| v3 | 2026-12-21T16:18:27 | 160 | 656 | 2 | False |
| v4 | 2026-12-21T16:18:27 | 24 | 226 | 2 | False |
| v5 | 2026-12-21T16:18:27 | 18 | 42.5 | 2 | False |
| v6 | 2026-12-21T16:18:27 | 48 | 102 | 2 | False |
| v7 | 2026-12-21T16:18:27 | 6 | 44 | 2 | False |
| v8 | 2026-12-21T16:18:27 | 24 | 480 | 2 | False |

Regenerate everything with

    python3 benchmarks/run_benchmarks.py [--jobs N] [--quick] [--only v1,v3] --report

Rates are given as k/n (percentage, Wilson 95% interval). The prose was written against
the fifth run (21 December 2026, wafel 0.2.0 with purity restarts); tables and quoted numbers are regenerated
with every run, but after any code change the qualitative statements must be re-read
against the new tables.

## 0. Read this first

All of this is simulation. The simulator (`wafel.simulate`) and the caller were written
together and share a generative model: the ASCAT equations, Poisson molecule sampling,
binomial haplotype counts, phaselets with random orientation. Agreement here shows that
the implementation does what the model says and where the model itself runs out of
information. It cannot show that the model fits real PacBio data. Section 9 lists the
assumptions the simulator shares with the caller.

**History of this benchmark.** All runs use the same designs and seeds.

1. Run 1 found crashes, unflagged ploidy errors and missed tumour-only LOH; the code was
   fixed (list (c)).
2. Run 2 (wafel 0.1.0) passed most of those designs, but its sensitivity to low-fraction
   subclones was judged too low: a gain at CCF 0.1 was almost never called.
3. The clonality rule (Battenberg's minimum-deviation rule) and the segmentation penalty
   (0.5) were changed. Run 3 (not kept) showed the specificity cost: on the 72 clonal
   genomes of V1 and V6, 21 false subclonal segments (V1: 7/48 genomes with one; V6: 14
   segments in 8/24 genomes), against 1 under 0.1.0, and 10 false subclonal segments in
   correct V2 fits.
4. A look-elsewhere correction was added (each clonality p-value multiplied by tested
   genome length / segment length before Benjamini-Hochberg). Run 4 used all three changes
   (wafel 0.2.0). It showed that the purity/ploidy fit stayed at a biased purity when a
   large share of the genome is subclonal (V4 copy-neutral LOH genomes: 0.74-0.81 for a
   true 0.70; V3: 59/160 genomes with a purity error above 0.05).
5. The refinement of the leading solutions was given restarts from purity offsets (list
   (c)). Run 5, this report, is wafel 0.2.0 with the restarts.

Two caveats follow from this history:

- The look-elsewhere correction, and the choice between its variants, were selected on
  exactly the V1 and V6 clonal genomes and the V3 events. The run-4 V1, V3 and V6 numbers
  are therefore optimistic for that choice. V2, V4, V5, V7 and V8 were not used to choose
  it. The fixes of run 1 were likewise made to pass these designs, and the restart rule and
  its two constants were chosen on V1, V2, V3, V4 and V6 genomes (section 9). Real data
  remain the only independent test.
- The factor uses the tested length of the sample. The simulated genomes of V1/V6 (228 Mb)
  and V3 (474 Mb) are smaller than a human genome. In the follow-up experiment
  (`benchmarks/followup/`), using the factor for 2.9 Gb instead found 1261 instead of 1275
  of 1600 V3 events (true purity/ploidy) and 1 instead of 5 false segments on the 72 clonal
  genomes.

### (a) What still fails or is weak, most serious first

1. **Doubled solutions in the CCF 0.5 designs.** In V3 about a third of each genome is
   subclonal at a single CCF (a stress design). Fits correct: 124/160 (78%, 95% CI 70-83%); of the wrong
   fits, 27/36 (75%, 95% CI 59-86%) are in the CCF 0.5 designs. A subclone in exactly half of
   the cells gives the same depth and haplotype fractions as a doubled genome with those
   segments clonal, so copy number alone cannot tell the two apart; wafel reports the
   doubled one and flags it. For gain, loss and CN-LOH (24 genomes) the doubled solution is
   chosen (for example gain, purity 0.4: fitted purity 0.25, ploidy 4.49, against 0.40 and
   2.25), flagged `alt_lower_ploidy_subclonal`, with the truth listed at rank 2 (all 8
   CN-LOH genomes) or 4-6 (gain, loss). This is a known ambiguity of copy-number data, not
   a bug. The events of those genomes are then called clonal: fitted detection at
   CCF 0.5 by type cnloh: 0/80 (0%, 95% CI 0-5%), gain: 0/80 (0%, 95% CI 0-5%), gain_imb: 80/80 (100%, 95% CI 95-100%), loss: 0/80 (0%, 95% CI 0-5%). The gain on a 2+1 background escapes,
   because its doubled solution lies above the ploidy cap of 5.5; 3 of its 8 genomes (all at
   purity 0.4) are still fitted wrongly (purity 0.66, ploidy 4.79 against 2.78, flagged
   `purity_restart`), but its events are detected. The 5 correct fits at CCF 0.5 are all of
   this type. Overall detection with
   the fitted purity/ploidy 999/1600 (62%, 95% CI 60-65%), with the true values supplied
   1275/1600 (80%, 95% CI 78-82%); in correctly fitted genomes 938/1240 (76%, 95% CI 73-78%)
   against 947/1240 (76%, 95% CI 74-79%) with the true values. The other wrong
   V3 fits, all at purity 0.4, are scattered: five doubled fits at CCF 0.2-0.7 and a gain on a
   2+1 background at CCF 0.1 fitted at ploidy 4.6 (flagged `ambiguous` or `purity_restart`),
   two CN-LOH genomes at CCF 0.3 fitted at ploidy x1.5 (flagged `mostly_subclonal`), and task
   261 (item 2).
   Rank-1 flags of all wrong fits: alt_lower_ploidy_subclonal: 24, ambiguous: 4, purity_restart: 4, purity_restart;alt_higher_ploidy_explains_subclonal: 2, mostly_subclonal: 1, purity_restart;mostly_subclonal: 1.
   Rank of the truth among the listed solutions, all wrong fits: 2: 15, 3: 3, 4: 11, 5: 2, 6: 4, missing: 1.
2. **One fit made worse by the restarts** (V3 task 261: gain on a 2+1 background, CCF 0.2,
   30x, purity 0.4): purity 0.416 before, 0.466 after a restart (flags `purity_restart`,
   `alt_higher_ploidy_explains_subclonal`), now outside the 0.05 tolerance. The restarts
   fixed 26 V3 fits and broke this one. In V4 one event fewer is detected with the fitted
   purity/ploidy (CN-LOH, CCF 0.1, N50 50 kb), so the fitted result there now equals the
   true-purity one. Fit time grew: median per hg38-size genome (V2) 3.3 s,
   maximum 12.7 s, against 1.9 and 6.4 s in run 4; this run shared its two
   cores with a test suite for about six minutes, so these times are upper bounds.
3. **False subclonal calls on clonal genomes.** V1: 3 segment(s)
   (5.66 Mb) in 3/48 (6%, 95% CI 2-17%) genomes; V6: 2 segments in 2/24 clonal genomes;
   V2 (random hg38, correct fits only): 2 segments in 2/53 correct fits. In this run two
   of the three V1 segments (0.3 and 1.9 Mb) straddle a true breakpoint that the
   segmentation did not place, so they mix two adjacent clonal states. The third (3.4 Mb,
   tumour-only, purity 0.9, 60x) is a correctly delimited clonal 2+0 segment whose depth
   ratio is 5% low: its raw depth is about 30% below its neighbours and the GC correction
   removes most but not all of that (with the noise redrawn under five other seeds its
   ratio was 0.99-1.01). Of the two V6 segments, one
   (0.4 Mb) sits at a chromosome end under switch errors x10 and one (1.8 Mb) is a
   balanced depth-only call (1+1 mixed with 2+2) under depth waves x3. Short segments
   driven by depth alone are the main specificity risk on real data (section 9).
4. **Sensitivity at CCF 0.1** (true purity/ploidy): 100/320 (31%, 95% CI 26-37%) of V3
   events at CCF 0.1; by type cnloh: 46/80 (57%, 95% CI 47-68%), gain: 25/80 (31%, 95% CI 22-42%), gain_imb: 8/80 (10%, 95% CI 5-19%), loss: 21/80 (26%, 95% CI 18-37%); at 40 Mb
   cnloh: 16/16 (100%, 95% CI 81-100%), gain: 10/16 (62%, 95% CI 39-82%), gain_imb: 3/16 (19%, 95% CI 7-43%), loss: 8/16 (50%, 95% CI 28-72%). Copy-neutral LOH is found from about 10 Mb; single-copy
   gains and losses in about half of 40 Mb events; a gain on a 2+1 background rarely.
5. **Fraction intervals are too narrow.** Coverage of the 95% interval with the true
   purity/ploidy: 1091/1220 (89%, 95% CI 88-91%); at CCF 0.1 it is well below 95% (section 5).
   With the fitted purity/ploidy: 803/929 (86%, 95% CI 84-88%).
6. **Homozygous deletions (V8):** found as zero copies 462/792 (58%, 95% CI 55-62%) overall; at
   purity 0.3 only from about 500 kb (balanced background) or 1 Mb (LOH background); a
   matched normal does worse than tumour-only for small deletions (section 8b).
7. **Robustness**: detection held under every perturbation of V6
   (18/18 (100%, 95% CI 82-100%) under switch errors x10). False subclonal sequence in the
   event genomes is now small under switch errors x10 (6.2 Mb;
   116 Mb in run 4) and lower at depth 10x (44.2 Mb; 154 Mb in
   run 4), because those fits are no longer purity-shifted.
8. **Tumour-only: germline runs of homozygosity are reported as copy-neutral LOH** (2+0,
   flag `het_desert`), 3.16 Mb per 400 Mb genome on average
   (the simulator places 1% of the genome in ROH). Documented limitation; the flag is the
   only warning.
9. **Random hg38 tumours (V2)**: rank 1 correct 53/60 (88%, 95% CI 78-94%), truth at rank <= 2
   60/60 (100%, 95% CI 94-100%). The wrong fits are WGD tumours with under 5% of the genome at odd
   clonal states (halved by design, flagged `preferred_over_x2`) and one near-diploid tumour
   fitted at double ploidy (flagged).

### (b) Before and after

First-run values were copied from the first run's report (those TSVs were overwritten);
run-2 and run-4 values are constants computed from their TSVs; this-run values are
generated. `random_profile` changed between runs 1 and 2, so the V1 and V2 genomes of
run 1 differ; the designed genomes are identical throughout. A dash means not measured in
that run.

| metric | run 1 (pre-fix) | run 2 (0.1.0) | run 4 (0.2.0) | this run (0.2.0 + restarts) |
|---|---|---|---|---|
| crashed genomes (all experiments) | 7/388 | 0/388 | 0/412 | 0/412 (0%, 95% CI 0-1%) |
| V1 fits correct | 43/48 | 46/48 | 47/48 | 47/48 (98%, 95% CI 89-100%) |
| V1 subclonal segments on clonal genomes | 1 | 1 | 3 | 3 |
| V1 false / called breakpoints (desert edges separate from run 2) | 1/600 | 0/678 | 2/697 | 2/697 |
| V2 rank 1 correct | 39/60 | 54/60 | 53/60 | 53/60 (88%, 95% CI 78-94%) |
| V2 truth at rank <= 2 | 45/60 | 60/60 | 60/60 | 60/60 (100%, 95% CI 94-100%) |
| V2 wrong fits carrying any flag | 14/21 | 6/6 | 7/7 | 7/7 (100%, 95% CI 65-100%) |
| V2 false subclonal segments in correct fits | - | 0 in 0/54 | 3 in 3/53 | 2 segments in 2/53 correct fits |
| V3 genome fits correct | - | 102/160 | 99/160 | 124/160 (78%, 95% CI 70-83%) |
| V3 genomes with purity error > 0.05 | - | - | 59/160 | 35/160 (22%, 95% CI 16-29%) |
| V3 detected, fitted purity/ploidy | 412/1600 | 597/1600 | 927/1600 | 999/1600 (62%, 95% CI 60-65%) |
| V3 detected, true purity/ploidy | 1001/1600 | 1045/1600 | 1275/1600 | 1275/1600 (80%, 95% CI 78-82%) |
| V3 at CCF 0.1, true purity/ploidy | - | 36/320 | 100/320 | 100/320 (31%, 95% CI 26-37%) |
| V3 exact pair (of detected), fitted / true | 404/412 / 941/1001 | 579/597 / 998/1045 | 867/927 / 1220/1275 | 929/999 (93%, 95% CI 91-94%) / 1220/1275 (96%, 95% CI 94-97%) |
| V3 interval coverage, fitted / true | 203/404 / 836/941 | 298/579 / 892/998 | 523/867 / 1091/1220 | 803/929 (86%, 95% CI 84-88%) / 1091/1220 (89%, 95% CI 88-91%) |
| V3 false subclonal Mb, fitted purity/ploidy | - | - | 5187 | 1523 |
| V4 genome fits correct | - | 18/24 | 13/24 | 24/24 (100%, 95% CI 86-100%) |
| V5 tumour-only, purity 0.95, CN-LOH exact (2+0) | 0/165 Mb | 165/165 Mb | 165/165 Mb | 165/165 Mb |
| V6 genome fits correct | - | 47/48 | 46/48 | 48/48 (100%, 95% CI 93-100%) |
| V6 false subclonal segments, clonal genomes | - | 0 in 0/24 | 2 in 2/24 | 2 segments in 2/24 clonal genomes |

Run 3 (rule and penalty without the look-elsewhere factor, not kept) had 7/48 V1 genomes
with a false subclonal segment, 14 false segments in 8/24 V6 clonal genomes and 1298/1600
V3 events detected with the true purity/ploidy. V5, V7 and V8 tables are identical in runs
4 and 5; V1 differs only in run times and the number of solutions listed.

### (c) What was changed

After run 1 (wafel 0.1.0):

- `normalise`: damped GC-curve iteration with a robust stopping rule (the crash).
- `normalise`: per-sample depth noise in ratio mode, the normal's molecules carried separately.
- `normalise`/`lik`: haplotype overdispersion as an estimated dispersion factor `phi_b`.
- `lik`: calibrated score test for b = 0.5 replaces the likelihood-ratio cut-off.
- `segment`: het deserts detected and their edges forced as boundaries (tumour-only CN-LOH).
- `subclonal`: all one-step state pairs fitted for every phased segment; deserts read by
  `het_source` (tumour: `het_desert`, n_min = 0 only where callability forces it; normal:
  `roh`, total only); `n_tot1`/`n_tot2`; no merging across centromeres.
- `fit`: odd-state rule generalised to x2 and x3, with the /2 and /3 counterparts always
  evaluated; parsimony tie-break; refinement no longer strands when no segment is clonal
  (flag `mostly_subclonal`); ploidy cap 5.5.
- `simulate`: `random_profile` no longer stacks losses into arm-level homozygous deletions.
- Harness: `run_chain` sets `het_source` from the mode as `pipeline.py` does;
  het-desert edges counted separately from false breakpoints; total copy number read from
  `n_tot1`.

After run 2 (wafel 0.2.0):

- `Config.clonal_rule = "min_deviation"` (Battenberg's rule): subclonal only if
  significantly different from the best clonal state and at least a margin away (b by
  0.01 or depth by 3%); was `"interval"`.
- `Config.seg_penalty = 0.5` (was 1.0).
- `Config.clonal_multiplicity = "scan_bh"`: look-elsewhere factor (tested genome length /
  segment length) on each clonality p-value before Benjamini-Hochberg; new field
  `scan_genome_length`.
- Harness: experiment V8 (homozygous deletions).

After run 4:

- `fit`: the refinement of the leading solutions is restarted from purity offsets
  (`Config.purity_restarts`, -0.15 to +0.15 in steps of 0.05, same raw ploidy; up to 3
  rounds). Selection: feasibility first (no end point needing more negative copy number
  than the best by more than 1% of the genome), then least genome significantly off the
  lattice if the gain is at least `Config.restart_min_gain` (0.05), ties by ASCAT
  distance. A restarted solution carries flag `purity_restart` and is ranked and accepted
  on the distance of its first refinement. Reason: ASCAT's distance is lowest at a biased
  purity when a large share of the genome is subclonal, and the single local refit could
  not leave it.
- `subclonal`: `ClonalTest` reports `significant` and `infeasible`; the subclonal call
  itself is unchanged.

## 1. How truth is matched to calls

All metrics are computed by `benchmarks/wbench/evaluate.py`.

**Purity/ploidy.** Truth: the simulated purity and the length-weighted mean tumour copy
number (`res.params`). A fit is **correct** when |purity error| <= 0.05 and |ploidy error|
<= 0.2 (ploidy of the caller = n_bins-weighted mean of the final calls). Wrong fits are
classed by the ratio of fitted to true ploidy: x2 (`doubled`), x0.5 (`halved`), x3
(`tripled`), x1.5, each within 10%; `ploidy_ok_purity_off`; `other`; `nonaberrant`. A
halved fit of a WGD truth with less than 5% of the genome at odd clonal states is
`halved_unidentifiable`: the halved solution then explains the data with integer states,
and preferring it is the documented rule (`Config.min_odd_frac`). Genomes whose simulated
truth has more than 2% homozygous deletion would break wafel's own cap
(`Config.max_homdel_frac`; ASCAT has no such rule) and are counted in a column of their
own; after the simulator fix there are none. **Truth rank** is the
rank of the first solution in `fr.solutions` that meets the tolerances.

**Genome-wide state.** Truth and calls are compared on a 10 kb grid over non-gap
sequence present in the germline (chrY of a female is left out). *Correct clonal state*:
truth clonal, call clonal and (n_maj1, n_min1) equal to the truth; denominator = all
truth-clonal grid points (uncalled points count as wrong; total-only calls, whose alleles
are NaN, count as wrong here). *Correct total*: as above with the total copy number
(`n_tot1`) only. With a matched normal the harness sets `het_source = "normal"`, as
`pipeline.py` does; tumour-only runs use `"tumour"`.

**Breakpoints.** True boundaries: positions where the haplotype-specific state changes
between contiguous truth rows (gap edges excluded). Called boundaries: midpoints between
adjacent called segments not separated by more than `max_gap` (1 Mb). A called boundary
with no true boundary within 1 Mb is **false**, unless one of the two segments is a
het-desert segment, in which case it is counted separately as a *desert edge*. Both
numbers are reported. Desert edges are real features of the data (the edges of a
stretch without heterozygous sites, here simulated germline ROH), not segmentation noise,
which is why they are not lumped with false breakpoints; but in tumour-only mode they
delimit a false copy-neutral LOH call (section 7), so they are not harmless either.
*True breakpoints found*: true boundaries with a called boundary within 1 Mb.

**False subclonal calls.** Clonal genomes: every segment called subclonal (count and Mb).
Genomes with designed events: Mb of subclonal calls on truth-clonal sequence outside the
designed events.

**Designed events** (V3, V4, V6, V7):

- *Detected*: subclonal calls cover at least 50% of the event (union of overlaps).
- *State pair*: taken from the subclonal call with the largest overlap. **Exact**: the
  unordered pair {(n_maj1, n_min1), (n_maj2, n_min2)} equals the truth's (background,
  derived) pair in the truth's major/minor orientation. **Equivalent**: a different pair
  whose fraction-weighted average can equal the truth's average exactly (the documented
  case: 50% (1,1)+(2,0) versus 50% (1,0)+(2,1)). **Wrong**: anything else (including a
  total-only pair). Rates of exact, equivalent and wrong pairs are over detected events.
- *Fraction*: reported fraction of tumour cells carrying the derived state (exact pairs
  only); *error* = reported minus true CCF; *coverage*: the true CCF lies inside the
  reported 95% likelihood interval.
- *Boundary error*: mean absolute distance of the start and end of the union of
  overlapping subclonal calls from the true event edges (detected events).
- *Edges found*: true event edges (0 to 2) with any called boundary within 1 Mb,
  whatever the call (localisation, as opposed to subclonality).
- Every event-level metric is computed twice: with the fitted purity/ploidy ("fitted")
  and with the true purity and ploidy passed to `fit.fit_and_call(purity=, ploidy=)`
  ("true p/p"), which separates the caller's power from fit errors.

## 2. Simulation designs

Simulator defaults throughout unless stated: HiFi-like reads (mean 15 kb), phaselet N50
400 kb, het spacing 1.2 kb, 1% germline ROH, tag error 0.5%, switch errors 0.02 per Mb,
fixed-pattern depth noise (log-sd 0.03), depth waves (amplitude 0.01), GC bias, 1%
low-mappability bins, female (XX). Caller: `schema.Config()` defaults of wafel 0.2.0 (`clonal_rule = "min_deviation"`,
`seg_penalty = 0.5`, `clonal_multiplicity = "scan_bh"`), except V7 (penalty sweep) and the
V8 segmentation variants.

- **Random genomes** (V1, V2, V6, V7): `simulate.random_profile` on the simulator's
  `mini` genome (chr1-3 and chrX, 60 Mb each; 8 clonal events) or on hg38 (20 clonal
  events, 2 focal amplifications, 1 homozygous deletion; WGD at a random point of the
  event sequence when requested; 6 subclonal events at CCFs drawn uniformly from
  0.15-0.85 for "moderate" burden).
- **Designed-event genomes** (V3, V4, V6, V7; `benchmarks/wbench/designs.py`): three
  clonal anchor chromosomes (220 Mb, half aberrant: 1+0, 2+1, 2+0 and 2+2 regions, so
  purity and ploidy are identifiable without the events) plus one chromosome per event,
  the event in the middle with 5 Mb of clonal background on each side. In V3 each genome
  carries one event type at one CCF, at all five lengths, twice (10 events); about a
  third of the genome is then subclonal at that CCF. This is deliberately demanding for
  the purity/ploidy fit (it is what exposes failure 2) and is the reason every event
  metric is also reported with the true purity and ploidy.
- **LOH genome** (V5): six chromosomes (400 Mb) with clonal 1+0, 2+0 and 3+0 regions of
  5-40 Mb, gains and a diploid chromosome.

Grids (full mode; `--quick` uses a subset, see `benchmarks/wbench/experiments.py`):

| exp | genome | grid | replicates | genomes |
|---|---|---|---|---|
| V1 | mini, clonal random + flat | purity {0.3, 0.6, 0.9} x depth {30, 60} x {tumour-only, matched normal 30x} | 4 random + 2 flat per cell | 72 |
| V2 | hg38 random | purity {0.2, 0.4, 0.6, 0.8, 0.95} x depth {15, 30, 60} x WGD {no, yes} x burden {none, moderate}; tumour-only | 1 per cell (each a new random tumour) | 60 |
| V3 | designed | type {gain 1+1>2+1, loss 1+1>1+0, CN-LOH 1+1>2+0, gain 2+1>3+1} x CCF {0.1, 0.2, 0.3, 0.5, 0.7} x length {2, 5, 10, 20, 40 Mb} x depth {30, 60} x purity {0.4, 0.7}; tumour-only | 2 genomes per (type, CCF, depth, purity), 2 copies of each length per genome: 4 events per cell | 160 |
| V4 | designed | phaselet N50 {10, 50, 150, 400, 1000, 5000 kb} x type {gain, CN-LOH} x CCF {0.1, 0.2, 0.3}; 20 Mb, 30x, purity 0.7 | 2 genomes x 3 copies: 6 events per point | 24 |
| V5 | LOH | purity {0.5, 0.7, 0.95} x {tumour-only, matched normal 30x}; 30x | 3 | 18 |
| V6 | mini clonal random (purity 0.6) + designed (gain, loss, CN-LOH at CCF 0.2 and 0.3, 20 Mb, purity 0.7) | 8 conditions (below) | 3 + 3 per condition, same seeds across conditions | 48 |
| V7 | mini clonal random (purity 0.6, 0.9) + designed (gain, CN-LOH at CCF 0.1, 0.2, 0.3, 20 Mb) | seg_penalty {0.5, 0.75, 1.0} on the same simulated data | 2 | 6 (x3 penalties) |
| V8 | homozygous-deletion genome (section 8b) | purity {0.3, 0.6, 0.9} x {tumour-only, matched normal 30x}; 30x; 3 segmentations on the same data | 4 | 24 (x3 segmentations) |

Crashed runs per experiment:

| experiment | simulated genomes (tasks) | crashed |
|---|---|---|
| v1 | 72 | 0/72 (0%, 0-5) |
| v2 | 60 | 0/60 (0%, 0-6) |
| v3 | 160 | 0/160 (0%, 0-2) |
| v4 | 24 | 0/24 (0%, 0-14) |
| v5 | 18 | 0/18 (0%, 0-18) |
| v6 | 48 | 0/48 (0%, 0-7) |
| v7 | 6 | 0/6 (0%, 0-39) |
| v8 | 24 | 0/24 (0%, 0-14) |

## 3. V1: calibration on clonal genomes

| profile | mode | purity | depth | genomes | errors | nonaberrant | genomes with any subclonal call | subclonal segments (Mb) | false / called breakpoints | het-desert edges without a true boundary | true breakpoints found | correct clonal state, median (min) | fit ok | truth homdel > 2% | median abs purity / ploidy error |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| aberrant | matched | 0.3 | 30 | 4 | 0 | 0/4 | 1/4 | 1 (1.9) | 2/41 | 2 | 40/52 | 0.989 (0.972) | 4/4 | 0 | 0.004 / 0.002 |
| aberrant | matched | 0.3 | 60 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/64 | 6 | 57/62 | 0.992 (0.987) | 4/4 | 0 | 0.001 / 0.002 |
| aberrant | matched | 0.6 | 30 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/48 | 2 | 47/50 | 1.000 (0.973) | 4/4 | 0 | 0.001 / 0.001 |
| aberrant | matched | 0.6 | 60 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/64 | 2 | 62/62 | 0.999 (0.995) | 4/4 | 0 | 0.001 / 0.000 |
| aberrant | matched | 0.9 | 30 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/47 | 8 | 38/40 | 0.991 (0.952) | 4/4 | 0 | 0.001 / 0.000 |
| aberrant | matched | 0.9 | 60 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/67 | 13 | 54/56 | 0.996 (0.973) | 4/4 | 0 | 0.001 / 0.000 |
| aberrant | tumour_only | 0.3 | 30 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/60 | 12 | 47/50 | 0.989 (0.968) | 4/4 | 0 | 0.002 / 0.002 |
| aberrant | tumour_only | 0.3 | 60 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/64 | 7 | 57/58 | 0.966 (0.000) | 3/4 | 0 | 0.001 / 0.003 |
| aberrant | tumour_only | 0.6 | 30 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/66 | 5 | 62/62 | 0.996 (0.975) | 4/4 | 0 | 0.001 / 0.001 |
| aberrant | tumour_only | 0.6 | 60 | 4 | 0 | 0/4 | 0/4 | 0 (0.0) | 0/62 | 3 | 58/58 | 0.996 (0.988) | 4/4 | 0 | 0.002 / 0.001 |
| aberrant | tumour_only | 0.9 | 30 | 4 | 0 | 0/4 | 1/4 | 1 (0.3) | 0/60 | 2 | 58/60 | 0.990 (0.983) | 4/4 | 0 | 0.005 / 0.001 |
| aberrant | tumour_only | 0.9 | 60 | 4 | 0 | 0/4 | 1/4 | 1 (3.4) | 0/54 | 6 | 48/52 | 0.988 (0.983) | 4/4 | 0 | 0.003 / 0.001 |
| flat | matched | 0.3 | 30 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/4 | 4 | 0/0 | NA | NA | 0 | NA |
| flat | matched | 0.3 | 60 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/6 | 6 | 0/0 | NA | NA | 0 | NA |
| flat | matched | 0.6 | 30 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/3 | 3 | 0/0 | NA | NA | 0 | NA |
| flat | matched | 0.6 | 60 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/2 | 2 | 0/0 | NA | NA | 0 | NA |
| flat | matched | 0.9 | 30 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 1/3 | 2 | 0/0 | NA | NA | 0 | NA |
| flat | matched | 0.9 | 60 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/2 | 2 | 0/0 | NA | NA | 0 | NA |
| flat | tumour_only | 0.3 | 30 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/2 | 2 | 0/0 | NA | NA | 0 | NA |
| flat | tumour_only | 0.3 | 60 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/8 | 8 | 0/0 | NA | NA | 0 | NA |
| flat | tumour_only | 0.6 | 30 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/2 | 2 | 0/0 | NA | NA | 0 | NA |
| flat | tumour_only | 0.6 | 60 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 1/3 | 2 | 0/0 | NA | NA | 0 | NA |
| flat | tumour_only | 0.9 | 30 | 2 | 0 | 1/2 | 0/2 | 0 (0.0) | 0/4 | 4 | 0/0 | NA | NA | 0 | NA |
| flat | tumour_only | 0.9 | 60 | 2 | 0 | 2/2 | 0/2 | 0 (0.0) | 0/2 | 2 | 0/0 | NA | NA | 0 | NA |

Over 48 clonal random genomes (10944 Mb in total),
3 segment(s) (5.66 Mb) were called subclonal; genomes with
any subclonal call: 3/48 (6%, 95% CI 2-17%). False breakpoints: 2 of
697 called, plus 68 het-desert edges without a true
boundary (section 1; `benchmarks/check_desert_boundaries.py` confirms that every unmatched
boundary on these genomes is such an edge). Correct fits: 47/48 (98%, 95% CI 89-100%); the
genome-wide fraction of correct clonal states has median 0.994,
minimum 0.000132 (a wrong fit sets it to near zero). Flat genomes:
`nonaberrant` raised in 23/24 (96%, 95% CI 80-99%), any subclonal call in
0/24 (0%, 95% CI 0-14%); `nonaberrant` was never raised on an aberrant genome
(0/48 (0%, 95% CI 0-7%)). Genomes whose truth exceeds wafel's 2% homozygous-deletion
cap: 0.

Lowest genome-wide correctness (seed and factors to reproduce):

- purity 0.3; depth 60; mode tumour_only; seed 153073258; frac_correct_as 0.000132; fit_class doubled; d_purity 0.124; d_ploidy 2; n_subclonal 0
- purity 0.3; depth 60; mode tumour_only; seed 1729222470; frac_correct_as 0.934; fit_class ok; d_purity -0.000529; d_ploidy 6.15e-05; n_subclonal 0
- purity 0.9; depth 30; mode matched; seed 743046997; frac_correct_as 0.952; fit_class ok; d_purity 0.00168; d_ploidy -0.000472; n_subclonal 0

Reading: false subclonal calls and false breakpoints remain rare on clonal genomes, but
are no longer zero. Two of the three false subclonal segments of this run straddle a true
breakpoint that the segmentation did not place, so the segment really is a mixture of two
adjacent clonal states; the third is a clonal LOH segment with a 5% residual depth bias
after GC correction (section 0(a)3). The one wrong fit is a tumour-only genome at purity 0.3 and 60x fitted at double
ploidy, flagged `ambiguous` and `alt_lower_ploidy_subclonal`, truth at rank 2. One flat
genome (tumour-only, purity 0.9, 30x) was fitted rather than reported `nonaberrant`; it
received no subclonal call.

## 4. V2: purity and ploidy on random hg38 tumours

![V2](../benchmarks/figures/v2_purity_ploidy.png)

By purity:

| purity | runs | errors | rank 1 correct | truth at rank <= 2 | median abs purity error | median abs ploidy error |
|---|---|---|---|---|---|---|
| 0.2 | 12 | 0 | 10/12 (83%, 55-95) | 12/12 (100%, 76-100) | 0.00185 | 0.00138 |
| 0.4 | 12 | 0 | 11/12 (92%, 65-99) | 12/12 (100%, 76-100) | 0.00108 | 0.000883 |
| 0.6 | 12 | 0 | 10/12 (83%, 55-95) | 12/12 (100%, 76-100) | 0.00254 | 0.000341 |
| 0.8 | 12 | 0 | 10/12 (83%, 55-95) | 12/12 (100%, 76-100) | 0.000974 | 0.000184 |
| 0.95 | 12 | 0 | 12/12 (100%, 76-100) | 12/12 (100%, 76-100) | 0.00407 | 0.00014 |

By depth:

| depth | runs | errors | rank 1 correct | truth at rank <= 2 | median abs purity error | median abs ploidy error |
|---|---|---|---|---|---|---|
| 15 | 20 | 0 | 19/20 (95%, 76-99) | 20/20 (100%, 84-100) | 0.00214 | 0.000325 |
| 30 | 20 | 0 | 18/20 (90%, 70-97) | 20/20 (100%, 84-100) | 0.00212 | 0.000465 |
| 60 | 20 | 0 | 16/20 (80%, 58-92) | 20/20 (100%, 84-100) | 0.00137 | 0.000239 |

By whole-genome doubling and by subclonal burden:

| wgd | runs | errors | rank 1 correct | truth at rank <= 2 | median abs purity error | median abs ploidy error |
|---|---|---|---|---|---|---|
| False | 30 | 0 | 29/30 (97%, 83-99) | 30/30 (100%, 89-100) | 0.00139 | 0.00022 |
| True | 30 | 0 | 24/30 (80%, 63-90) | 30/30 (100%, 89-100) | 0.00333 | 0.000487 |

| burden | runs | errors | rank 1 correct | truth at rank <= 2 | median abs purity error | median abs ploidy error |
|---|---|---|---|---|---|---|
| moderate | 30 | 0 | 27/30 (90%, 74-97) | 30/30 (100%, 89-100) | 0.00175 | 0.000487 |
| none | 30 | 0 | 26/30 (87%, 70-95) | 30/30 (100%, 89-100) | 0.00183 | 0.000225 |

Outcome classes (the 50%-subclone versus WGD ambiguity is the `doubled` / `halved`
columns; `halved_unidentifiable` are WGD truths without odd clonal states, for which the
halved answer is the documented and defensible choice):

| true WGD | subclonal burden | runs | ok | ploidy_ok_purity_off | doubled | halved | halved_unidentifiable | tripled | x1.5 | other | nonaberrant | error | truth homdel > 2% | truth < 5% odd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| no | moderate | 15 | 14 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| no | none | 15 | 15 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| yes | moderate | 15 | 13 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| yes | none | 15 | 11 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |

Correct among identifiable runs (not an all-even WGD truth): 53/54 (98%, 95% CI 90-100%); by depth
15: 19/19 (100%, 95% CI 83-100%), 30: 18/18 (100%, 95% CI 82-100%), 60: 16/17 (94%, 95% CI 73-99%); by purity 0.2: 10/10 (100%, 95% CI 72-100%), 0.4: 11/11 (100%, 95% CI 74-100%), 0.6: 10/11 (91%, 95% CI 62-98%), 0.8: 10/10 (100%, 95% CI 72-100%), 0.95: 12/12 (100%, 95% CI 76-100%).

Flags on the chosen solution and how often they accompany a wrong fit:

| flag on chosen solution | runs | of | runs with wrong fit carrying it | wrong fits |
|---|---|---|---|---|
| alt_lower_ploidy_subclonal | 25 | 60 | 1 | 7 |
| preferred_over_x2 | 8 | 60 | 6 | 7 |
| ambiguous | 3 | 60 | 2 | 7 |
| purity_restart | 1 | 60 | 0 | 7 |
| alt_higher_ploidy_explains_subclonal | 1 | 60 | 1 | 7 |

Wrong fits (seed and design factors to reproduce; the harness's `_run_v2` builds the
profile from the seed):

- purity 0.2; depth 30; wgd True; burden moderate; seed 835172267; true_ploidy 4.04; purity_hat 0.337; ploidy_hat 2.02; fit_class halved_unidentifiable; truth_rank 2; fit_flags preferred_over_x2; true_frac_homdel 0.00011; true_frac_odd 0
- purity 0.2; depth 60; wgd True; burden none; seed 1096809901; true_ploidy 3.88; purity_hat 0.334; ploidy_hat 1.94; fit_class halved_unidentifiable; truth_rank 2; fit_flags preferred_over_x2; true_frac_homdel 5.03e-05; true_frac_odd 0.0496
- purity 0.4; depth 15; wgd True; burden none; seed 1781304730; true_ploidy 3.94; purity_hat 0.572; ploidy_hat 1.97; fit_class halved_unidentifiable; truth_rank 2; fit_flags preferred_over_x2; true_frac_homdel 4.58e-05; true_frac_odd 0.0226
- purity 0.6; depth 60; wgd False; burden moderate; seed 1843748740; true_ploidy 2; purity_hat 0.429; ploidy_hat 4.01; fit_class doubled; truth_rank 2; fit_flags alt_lower_ploidy_subclonal; true_frac_homdel 4.22e-05; true_frac_odd 0.889
- purity 0.6; depth 60; wgd True; burden none; seed 359575850; true_ploidy 4.18; purity_hat 0.75; ploidy_hat 2.09; fit_class halved_unidentifiable; truth_rank 2; fit_flags preferred_over_x2;ambiguous;alt_higher_ploidy_explains_subclonal; true_frac_homdel 5.49e-05; true_frac_odd 0.0417
- purity 0.8; depth 30; wgd True; burden none; seed 827271660; true_ploidy 3.82; purity_hat 0.885; ploidy_hat 1.91; fit_class halved_unidentifiable; truth_rank 2; fit_flags preferred_over_x2;ambiguous; true_frac_homdel 7.76e-05; true_frac_odd 0.0374
- purity 0.8; depth 60; wgd True; burden moderate; seed 36206194; true_ploidy 3.87; purity_hat 0.893; ploidy_hat 1.94; fit_class halved_unidentifiable; truth_rank 2; fit_flags preferred_over_x2; true_frac_homdel 0.000123; true_frac_odd 0.0349

Reading: every halved fit is a WGD truth with under 5% of the genome at odd clonal states
(column "truth < 5% odd"), flagged `preferred_over_x2`, truth at rank 2; the halved solution
explains the data with integer states and is the documented choice, so these count as
wrong only against the simulator's truth. The one other wrong fit is a near-diploid tumour
with moderate subclonal burden fitted at double ploidy at 60x, flagged
`alt_lower_ploidy_subclonal`, truth at rank 2. Every wrong fit carries a flag;
`preferred_over_x2` also fires on correct fits, so it marks the WGD ambiguity, not an
error. Among correct fits, false subclonal segments: 2 segments in 2/53 correct fits;
correct fits with more than 5 Mb of subclonal calls on truth-clonal sequence:
4/53 (8%, 95% CI 3-18%) (this counts any subclonal call on truth-clonal sequence,
including calls that extend past a true subclonal event).
These are 60 tumours, one per cell: the rates per factor level rest on 12 or 20 runs.

## 5. V3: subclonal sensitivity and accuracy

![V3 fitted](../benchmarks/figures/v3_detection.png)

![V3 true purity/ploidy](../benchmarks/figures/v3_detection_oracle.png)

Detection with the fitted purity/ploidy (pooled over depth and purity; k/n events):

| event | CCF | 2 Mb | 5 Mb | 10 Mb | 20 Mb | 40 Mb |
|---|---|---|---|---|---|---|
| cnloh | 0.1 | 1/16 | 4/16 | 11/16 | 14/16 | 16/16 |
| cnloh | 0.2 | 8/16 | 14/16 | 16/16 | 16/16 | 16/16 |
| cnloh | 0.3 | 10/16 | 13/16 | 13/16 | 14/16 | 14/16 |
| cnloh | 0.5 | 0/16 | 0/16 | 0/16 | 0/16 | 0/16 |
| cnloh | 0.7 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| gain | 0.1 | 0/16 | 1/16 | 6/16 | 6/16 | 9/16 |
| gain | 0.2 | 4/16 | 10/16 | 13/16 | 16/16 | 16/16 |
| gain | 0.3 | 11/16 | 15/16 | 16/16 | 16/16 | 16/16 |
| gain | 0.5 | 0/16 | 0/16 | 0/16 | 0/16 | 0/16 |
| gain | 0.7 | 11/16 | 14/16 | 14/16 | 14/16 | 14/16 |
| gain_imb | 0.1 | 0/16 | 0/16 | 1/16 | 2/16 | 3/16 |
| gain_imb | 0.2 | 3/16 | 8/16 | 12/16 | 13/16 | 14/16 |
| gain_imb | 0.3 | 8/16 | 13/16 | 16/16 | 16/16 | 16/16 |
| gain_imb | 0.5 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| gain_imb | 0.7 | 11/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| loss | 0.1 | 0/16 | 1/16 | 4/16 | 7/16 | 8/16 |
| loss | 0.2 | 4/16 | 11/16 | 15/16 | 16/16 | 16/16 |
| loss | 0.3 | 11/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| loss | 0.5 | 0/16 | 0/16 | 0/16 | 0/16 | 0/16 |
| loss | 0.7 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |

Detection with the true purity and ploidy supplied:

| event | CCF | 2 Mb | 5 Mb | 10 Mb | 20 Mb | 40 Mb |
|---|---|---|---|---|---|---|
| cnloh | 0.1 | 1/16 | 4/16 | 11/16 | 14/16 | 16/16 |
| cnloh | 0.2 | 8/16 | 14/16 | 16/16 | 16/16 | 16/16 |
| cnloh | 0.3 | 14/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| cnloh | 0.5 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| cnloh | 0.7 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| gain | 0.1 | 0/16 | 1/16 | 7/16 | 7/16 | 10/16 |
| gain | 0.2 | 4/16 | 11/16 | 15/16 | 16/16 | 16/16 |
| gain | 0.3 | 11/16 | 15/16 | 16/16 | 16/16 | 16/16 |
| gain | 0.5 | 15/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| gain | 0.7 | 13/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| gain_imb | 0.1 | 0/16 | 1/16 | 1/16 | 3/16 | 3/16 |
| gain_imb | 0.2 | 3/16 | 8/16 | 13/16 | 14/16 | 16/16 |
| gain_imb | 0.3 | 8/16 | 13/16 | 16/16 | 16/16 | 16/16 |
| gain_imb | 0.5 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| gain_imb | 0.7 | 11/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| loss | 0.1 | 0/16 | 1/16 | 5/16 | 7/16 | 8/16 |
| loss | 0.2 | 4/16 | 11/16 | 15/16 | 16/16 | 16/16 |
| loss | 0.3 | 11/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| loss | 0.5 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |
| loss | 0.7 | 16/16 | 16/16 | 16/16 | 16/16 | 16/16 |

Overall detection: fitted 999/1600 (62%, 95% CI 60-65%); true p/p 1275/1600 (80%, 95% CI 78-82%). Of
detected events, exact state pair: fitted 929/999 (93%, 95% CI 91-94%), true p/p
1220/1275 (96%, 95% CI 94-97%); equivalent pair (fitted) 0/999 (0%, 95% CI 0-0%). Coverage of the
95% interval: fitted 803/929 (86%, 95% CI 84-88%), true p/p 1091/1220 (89%, 95% CI 88-91%).

Fit outcome by event type and CCF (each genome carries ten events at that CCF):

| event | CCF | genomes | errors | fit ok | fit classes | median fitted ploidy (true) |
|---|---|---|---|---|---|---|
| cnloh | 0.1 | 8 | 0 | 8/8 | ok 8 | 2.08 (2.08) |
| cnloh | 0.2 | 8 | 0 | 8/8 | ok 8 | 2.08 (2.08) |
| cnloh | 0.3 | 8 | 0 | 6/8 | ok 6, x1.5 2 | 2.08 (2.08) |
| cnloh | 0.5 | 8 | 0 | 0/8 | doubled 8 | 4.17 (2.08) |
| cnloh | 0.7 | 8 | 0 | 8/8 | ok 8 | 2.08 (2.08) |
| gain | 0.1 | 8 | 0 | 8/8 | ok 8 | 2.10 (2.12) |
| gain | 0.2 | 8 | 0 | 6/8 | ok 6, doubled 2 | 2.15 (2.15) |
| gain | 0.3 | 8 | 0 | 8/8 | ok 8 | 2.18 (2.18) |
| gain | 0.5 | 8 | 0 | 0/8 | doubled 8 | 4.49 (2.25) |
| gain | 0.7 | 8 | 0 | 7/8 | ok 7, doubled 1 | 2.31 (2.31) |
| gain_imb | 0.1 | 8 | 0 | 7/8 | ok 7, other 1 | 2.63 (2.65) |
| gain_imb | 0.2 | 8 | 0 | 7/8 | ok 7, ploidy_ok_purity_off 1 | 2.68 (2.69) |
| gain_imb | 0.3 | 8 | 0 | 8/8 | ok 8 | 2.72 (2.72) |
| gain_imb | 0.5 | 8 | 0 | 5/8 | ok 5, other 3 | 2.79 (2.78) |
| gain_imb | 0.7 | 8 | 0 | 8/8 | ok 8 | 2.85 (2.85) |
| loss | 0.1 | 8 | 0 | 8/8 | ok 8 | 2.07 (2.05) |
| loss | 0.2 | 8 | 0 | 7/8 | ok 7, doubled 1 | 2.02 (2.02) |
| loss | 0.3 | 8 | 0 | 7/8 | ok 7, doubled 1 | 1.99 (1.99) |
| loss | 0.5 | 8 | 0 | 0/8 | doubled 8 | 3.84 (1.92) |
| loss | 0.7 | 8 | 0 | 8/8 | ok 8 | 1.86 (1.86) |

Per type, depth and purity, with both fits:

| event | depth | purity | purity/ploidy | events | detected | pair exact (of detected) | equivalent pair | wrong pair | median fraction error | 95% interval coverage | median boundary error (kb) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cnloh | 30 | 0.4 | fitted | 100 | 50/100 (50%, 40-60) | 49/50 | 0/50 | 1/50 | -0.004 | 40/49 (82%, 69-90) | 112 |
| cnloh | 30 | 0.4 | true purity/ploidy | 100 | 80/100 (80%, 71-87) | 69/80 | 11/80 | 0/80 | +0.002 | 58/69 (84%, 74-91) | 85 |
| cnloh | 30 | 0.7 | fitted | 100 | 72/100 (72%, 63-80) | 72/72 | 0/72 | 0/72 | -0.001 | 59/72 (82%, 72-89) | 65 |
| cnloh | 30 | 0.7 | true purity/ploidy | 100 | 92/100 (92%, 85-96) | 84/92 | 8/92 | 0/92 | -0.001 | 69/84 (82%, 73-89) | 28 |
| cnloh | 60 | 0.4 | fitted | 100 | 63/100 (63%, 53-72) | 55/63 | 0/63 | 8/63 | -0.003 | 47/55 (85%, 74-92) | 110 |
| cnloh | 60 | 0.4 | true purity/ploidy | 100 | 87/100 (87%, 79-92) | 71/87 | 14/87 | 2/87 | -0.002 | 62/71 (87%, 78-93) | 25 |
| cnloh | 60 | 0.7 | fitted | 100 | 75/100 (75%, 66-82) | 75/75 | 0/75 | 0/75 | -0.001 | 72/75 (96%, 89-99) | 25 |
| cnloh | 60 | 0.7 | true purity/ploidy | 100 | 95/100 (95%, 89-98) | 84/95 | 11/95 | 0/95 | -0.000 | 82/84 (98%, 92-99) | 15 |
| gain | 30 | 0.4 | fitted | 100 | 45/100 (45%, 36-55) | 39/45 | 0/45 | 6/45 | +0.007 | 27/39 (69%, 54-81) | 455 |
| gain | 30 | 0.4 | true purity/ploidy | 100 | 68/100 (68%, 58-76) | 66/68 | 0/68 | 2/68 | -0.005 | 59/66 (89%, 80-95) | 308 |
| gain | 30 | 0.7 | fitted | 100 | 64/100 (64%, 54-73) | 63/64 | 0/64 | 1/64 | +0.001 | 50/63 (79%, 68-88) | 108 |
| gain | 30 | 0.7 | true purity/ploidy | 100 | 86/100 (86%, 78-91) | 84/86 | 0/86 | 2/86 | -0.001 | 68/84 (81%, 71-88) | 52 |
| gain | 60 | 0.4 | fitted | 100 | 41/100 (41%, 32-51) | 34/41 | 0/41 | 7/41 | +0.010 | 29/34 (85%, 70-94) | 195 |
| gain | 60 | 0.4 | true purity/ploidy | 100 | 71/100 (71%, 61-79) | 70/71 | 0/71 | 1/71 | +0.007 | 63/70 (90%, 81-95) | 75 |
| gain | 60 | 0.7 | fitted | 100 | 72/100 (72%, 63-80) | 72/72 | 0/72 | 0/72 | +0.002 | 65/72 (90%, 81-95) | 52 |
| gain | 60 | 0.7 | true purity/ploidy | 100 | 92/100 (92%, 85-96) | 92/92 | 0/92 | 0/92 | -0.000 | 85/92 (92%, 85-96) | 30 |
| gain_imb | 30 | 0.4 | fitted | 100 | 56/100 (56%, 46-65) | 46/56 | 0/56 | 10/56 | +0.001 | 40/46 (87%, 74-94) | 98 |
| gain_imb | 30 | 0.4 | true purity/ploidy | 100 | 60/100 (60%, 50-69) | 60/60 | 0/60 | 0/60 | -0.005 | 54/60 (90%, 80-95) | 105 |
| gain_imb | 30 | 0.7 | fitted | 100 | 75/100 (75%, 66-82) | 72/75 | 0/75 | 3/75 | -0.001 | 65/72 (90%, 81-95) | 60 |
| gain_imb | 30 | 0.7 | true purity/ploidy | 100 | 75/100 (75%, 66-82) | 72/75 | 0/75 | 3/75 | +0.006 | 64/72 (89%, 80-94) | 60 |
| gain_imb | 60 | 0.4 | fitted | 100 | 69/100 (69%, 59-77) | 49/69 | 0/69 | 20/69 | +0.009 | 40/49 (82%, 69-90) | 105 |
| gain_imb | 60 | 0.4 | true purity/ploidy | 100 | 70/100 (70%, 60-78) | 70/70 | 0/70 | 0/70 | +0.007 | 65/70 (93%, 84-97) | 105 |
| gain_imb | 60 | 0.7 | fitted | 100 | 80/100 (80%, 71-87) | 80/80 | 0/80 | 0/80 | +0.004 | 68/80 (85%, 76-91) | 45 |
| gain_imb | 60 | 0.7 | true purity/ploidy | 100 | 81/100 (81%, 72-87) | 81/81 | 0/81 | 0/81 | +0.002 | 74/81 (91%, 83-96) | 45 |
| loss | 30 | 0.4 | fitted | 100 | 49/100 (49%, 39-59) | 44/49 | 0/49 | 5/49 | +0.003 | 41/44 (93%, 82-98) | 120 |
| loss | 30 | 0.4 | true purity/ploidy | 100 | 69/100 (69%, 59-77) | 69/69 | 0/69 | 0/69 | +0.004 | 60/69 (87%, 77-93) | 90 |
| loss | 30 | 0.7 | fitted | 100 | 64/100 (64%, 54-73) | 64/64 | 0/64 | 0/64 | +0.001 | 57/64 (89%, 79-95) | 62 |
| loss | 30 | 0.7 | true purity/ploidy | 100 | 85/100 (85%, 77-91) | 85/85 | 0/85 | 0/85 | -0.001 | 75/85 (88%, 80-93) | 30 |
| loss | 60 | 0.4 | fitted | 100 | 52/100 (52%, 42-62) | 43/52 | 0/52 | 9/52 | +0.001 | 39/43 (91%, 78-96) | 85 |
| loss | 60 | 0.4 | true purity/ploidy | 100 | 72/100 (72%, 63-80) | 71/72 | 0/72 | 1/72 | +0.002 | 66/71 (93%, 85-97) | 58 |
| loss | 60 | 0.7 | fitted | 100 | 72/100 (72%, 63-80) | 72/72 | 0/72 | 0/72 | -0.000 | 64/72 (89%, 80-94) | 38 |
| loss | 60 | 0.7 | true purity/ploidy | 100 | 92/100 (92%, 85-96) | 92/92 | 0/92 | 0/92 | -0.002 | 87/92 (95%, 88-98) | 15 |

Fraction accuracy for events of 10 Mb or more:

![V3 fraction](../benchmarks/figures/v3_fraction.png)

(Figure: true purity/ploidy supplied, so it shows the caller's own calibration; the table gives both.)

| event | CCF | events (>= 10 Mb) | detected | median fraction error | median abs error | median 95% width | coverage | coverage (true purity/ploidy) | equivalent pair |
|---|---|---|---|---|---|---|---|---|---|
| cnloh | 0.1 | 48 | 41/48 | -0.013 | 0.015 | 0.031 | 22/38 (58%, 42-72) | 24/39 (62%, 46-75) | 0/41 |
| cnloh | 0.2 | 48 | 48/48 | +0.003 | 0.005 | 0.036 | 45/48 (94%, 83-98) | 45/48 (94%, 83-98) | 0/48 |
| cnloh | 0.3 | 48 | 41/48 | -0.003 | 0.006 | 0.031 | 33/36 (92%, 78-97) | 44/48 (92%, 80-97) | 0/41 |
| cnloh | 0.5 | 48 | 0/48 | NA | NA | NA | 0/0 | 23/24 (96%, 80-99) | 0/0 |
| cnloh | 0.7 | 48 | 48/48 | -0.001 | 0.006 | 0.032 | 45/48 (94%, 83-98) | 47/48 (98%, 89-100) | 0/48 |
| gain | 0.1 | 48 | 21/48 | -0.018 | 0.019 | 0.037 | 10/21 (48%, 28-68) | 11/24 (46%, 28-65) | 0/21 |
| gain | 0.2 | 48 | 45/48 | +0.001 | 0.008 | 0.048 | 29/34 (85%, 70-94) | 41/47 (87%, 75-94) | 0/45 |
| gain | 0.3 | 48 | 48/48 | -0.001 | 0.010 | 0.057 | 45/48 (94%, 83-98) | 45/48 (94%, 83-98) | 0/48 |
| gain | 0.5 | 48 | 0/48 | NA | NA | NA | 0/0 | 47/48 (98%, 89-100) | 0/0 |
| gain | 0.7 | 48 | 42/48 | +0.007 | 0.011 | 0.056 | 33/42 (79%, 64-88) | 45/48 (94%, 83-98) | 0/42 |
| gain_imb | 0.1 | 48 | 6/48 | +0.003 | 0.009 | 0.047 | 6/6 (100%, 61-100) | 5/7 (71%, 36-92) | 0/6 |
| gain_imb | 0.2 | 48 | 39/48 | -0.003 | 0.010 | 0.066 | 35/39 (90%, 76-96) | 40/43 (93%, 81-98) | 0/39 |
| gain_imb | 0.3 | 48 | 48/48 | +0.003 | 0.008 | 0.067 | 46/48 (96%, 86-99) | 46/48 (96%, 86-99) | 0/48 |
| gain_imb | 0.5 | 48 | 48/48 | +0.002 | 0.016 | 0.068 | 23/30 (77%, 59-88) | 44/48 (92%, 80-97) | 0/48 |
| gain_imb | 0.7 | 48 | 48/48 | +0.016 | 0.019 | 0.074 | 33/47 (70%, 56-81) | 44/47 (94%, 83-98) | 0/48 |
| loss | 0.1 | 48 | 19/48 | -0.006 | 0.008 | 0.033 | 14/19 (74%, 51-88) | 16/20 (80%, 58-92) | 0/19 |
| loss | 0.2 | 48 | 47/48 | -0.001 | 0.011 | 0.041 | 34/42 (81%, 67-90) | 35/47 (74%, 60-85) | 0/47 |
| loss | 0.3 | 48 | 48/48 | -0.001 | 0.007 | 0.039 | 40/42 (95%, 84-99) | 46/48 (96%, 86-99) | 0/48 |
| loss | 0.5 | 48 | 0/48 | NA | NA | NA | 0/0 | 47/48 (98%, 89-100) | 0/0 |
| loss | 0.7 | 48 | 48/48 | +0.002 | 0.006 | 0.041 | 45/48 (94%, 83-98) | 46/48 (96%, 86-99) | 0/48 |

Genome-level fit and false subclonal Mb (outside the designed events):

| event | depth | purity | genomes | errors | fit ok | fit classes | false subclonal Mb (fitted) | false subclonal Mb (true p/p) | genome Mb |
|---|---|---|---|---|---|---|---|---|---|
| cnloh | 30 | 0.4 | 10 | 0 | 7/10 | ok 7, doubled 2, x1.5 1 | 358.4 | 90.8 | 4740 |
| cnloh | 30 | 0.7 | 10 | 0 | 8/10 | ok 8, doubled 2 | 70.1 | 70.2 | 4740 |
| cnloh | 60 | 0.4 | 10 | 0 | 7/10 | ok 7, doubled 2, x1.5 1 | 402.2 | 107.7 | 4740 |
| cnloh | 60 | 0.7 | 10 | 0 | 8/10 | ok 8, doubled 2 | 13.8 | 13.9 | 4740 |
| gain | 30 | 0.4 | 10 | 0 | 7/10 | ok 7, doubled 3 | 84.0 | 124.4 | 4740 |
| gain | 30 | 0.7 | 10 | 0 | 8/10 | ok 8, doubled 2 | 73.8 | 94.0 | 4740 |
| gain | 60 | 0.4 | 10 | 0 | 6/10 | ok 6, doubled 4 | 133.2 | 27.8 | 4740 |
| gain | 60 | 0.7 | 10 | 0 | 8/10 | ok 8, doubled 2 | 40.0 | 40.3 | 4740 |
| gain_imb | 30 | 0.4 | 10 | 0 | 7/10 | ok 7, other 2, ploidy_ok_purity_off 1 | 157.9 | 43.0 | 4740 |
| gain_imb | 30 | 0.7 | 10 | 0 | 10/10 | ok 10 | 19.4 | 19.4 | 4740 |
| gain_imb | 60 | 0.4 | 10 | 0 | 8/10 | ok 8, other 2 | 13.5 | 13.5 | 4740 |
| gain_imb | 60 | 0.7 | 10 | 0 | 10/10 | ok 10 | 10.7 | 10.8 | 4740 |
| loss | 30 | 0.4 | 10 | 0 | 7/10 | ok 7, doubled 3 | 57.8 | 59.2 | 4740 |
| loss | 30 | 0.7 | 10 | 0 | 8/10 | ok 8, doubled 2 | 31.1 | 41.5 | 4740 |
| loss | 60 | 0.4 | 10 | 0 | 7/10 | ok 7, doubled 3 | 21.3 | 22.7 | 4740 |
| loss | 60 | 0.7 | 10 | 0 | 8/10 | ok 8, doubled 2 | 35.8 | 36.0 | 4740 |

Fits counted correct by the tolerances whose calls nonetheless put more than 10% of the
genome in false subclonal calls (failure 5): 1/124 (1%, 95% CI 0-4%).

- type cnloh; ccf 0.1; depth 60; purity 0.4; rep 0; seed 1531631959; purity_hat 0.397; psi_hat 2.01; true_psi 2; ploidy_hat 2.08; true_ploidy 2.08; mb_subclonal_fp 57; or_mb_subclonal_fp 57

Reading:

- With the true purity/ploidy: a single-copy change at CCF 0.3 or above is mostly found
  from 5 Mb; CCF 0.2 from about 10 Mb; at CCF 0.1 copy-neutral LOH (the largest BAF shift)
  is found from about 10 Mb, single-copy gains and losses in about half of the 20-40 Mb
  events, gains on a 2+1 background rarely (their BAF and depth shifts are the smallest).
- With the fitted purity/ploidy the CCF 0.5 rows of gain, loss and CN-LOH collapse to
  zero: their genomes are fitted as doubled (exactly unidentifiable, flagged; section
  0(a)1), and the events become clonal. Elsewhere fitted detection is close to the
  true-purity result. In run 4 the CN-LOH rows at CCF 0.3 and 0.7 and the gain rows at 0.7
  also lost events, because purity had been shifted to make the dominant subclonal block
  read as clonal; the purity restarts removed most of that (55/160 (34%, 95% CI 27-42%) genomes
  restarted, 48/55 (87%, 95% CI 76-94%) of them now correct; genomes with purity error above
  0.05: 35/160 (22%, 95% CI 16-29%), median error 0.00214).
- False subclonal sequence outside the events, fitted purity/ploidy: 1523
  Mb (5187 Mb in run 4); with the true purity/ploidy 815 Mb.
- With the fitted purity/ploidy, coverage of the 95% interval rose from 523/867 in run 4
  to 803/929 (86%, 95% CI 84-88%), because fewer fits are purity-shifted. The interval covers the
  truth slightly less often than nominal with the true purity/ploidy at CCF 0.2 and above, and much less often at CCF 0.1 (CN-LOH and
  single-copy gains around one half; table above).
- Events at CCF 0.1 that are detected are poorly localised: the median boundary error is
  of the order of 1-3 Mb, often because the call extends into the 5 Mb flanks; their
  fraction is then biased low and the interval coverage is poor.

## 6. V4: what phasing buys

![V4](../benchmarks/figures/v4_phasing.png)

| phaselet N50 (kb) | event | CCF | observed N50 (kb) | detected (fitted) | detected (true p/p) | pair exact (true p/p) | median SE | median 95% width | median fraction error |
|---|---|---|---|---|---|---|---|---|---|
| 10 | cnloh | 0.1 | 10 | 0/6 (0%, 0-39) | 0/6 (0%, 0-39) | 0/0 | NA | NA | NA |
| 10 | cnloh | 0.2 | 10 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.053 | -0.065 |
| 10 | cnloh | 0.3 | 10 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.010 | 0.037 | -0.011 |
| 10 | gain | 0.1 | 10 | 1/6 (17%, 3-56) | 1/6 (17%, 3-56) | 1/1 | 0.014 | 0.054 | -0.007 |
| 10 | gain | 0.2 | 10 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 2/6 | 0.015 | 0.059 | +0.018 |
| 10 | gain | 0.3 | 10 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 3/6 | 0.015 | 0.057 | +0.011 |
| 50 | cnloh | 0.1 | 50 | 4/6 (67%, 30-90) | 4/6 (67%, 30-90) | 4/4 | 0.010 | 0.040 | -0.018 |
| 50 | cnloh | 0.2 | 50 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.032 | +0.002 |
| 50 | cnloh | 0.3 | 50 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.007 | 0.029 | -0.001 |
| 50 | gain | 0.1 | 50 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 5/6 | 0.012 | 0.048 | -0.035 |
| 50 | gain | 0.2 | 50 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.053 | +0.007 |
| 50 | gain | 0.3 | 50 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.051 | -0.008 |
| 150 | cnloh | 0.1 | 150 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.032 | -0.020 |
| 150 | cnloh | 0.2 | 150 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.030 | -0.003 |
| 150 | cnloh | 0.3 | 150 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.029 | -0.005 |
| 150 | gain | 0.1 | 146 | 4/6 (67%, 30-90) | 4/6 (67%, 30-90) | 4/4 | 0.012 | 0.046 | -0.033 |
| 150 | gain | 0.2 | 146 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.049 | +0.002 |
| 150 | gain | 0.3 | 146 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.049 | -0.000 |
| 400 | cnloh | 0.1 | 384 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.030 | -0.017 |
| 400 | cnloh | 0.2 | 384 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.031 | +0.005 |
| 400 | cnloh | 0.3 | 384 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.030 | +0.003 |
| 400 | gain | 0.1 | 401 | 4/6 (67%, 30-90) | 4/6 (67%, 30-90) | 4/4 | 0.011 | 0.045 | -0.005 |
| 400 | gain | 0.2 | 401 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.012 | 0.047 | +0.001 |
| 400 | gain | 0.3 | 401 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.012 | 0.048 | +0.012 |
| 1000 | cnloh | 0.1 | 943 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.033 | -0.012 |
| 1000 | cnloh | 0.2 | 943 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.032 | -0.001 |
| 1000 | cnloh | 0.3 | 943 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.008 | 0.031 | +0.003 |
| 1000 | gain | 0.1 | 940 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.010 | 0.041 | -0.020 |
| 1000 | gain | 0.2 | 940 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.012 | 0.049 | +0.000 |
| 1000 | gain | 0.3 | 940 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.049 | -0.012 |
| 5000 | cnloh | 0.1 | 4089 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.009 | 0.035 | -0.020 |
| 5000 | cnloh | 0.2 | 4089 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.009 | 0.037 | +0.003 |
| 5000 | cnloh | 0.3 | 4089 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.010 | 0.038 | -0.005 |
| 5000 | gain | 0.1 | 4490 | 4/6 (67%, 30-90) | 4/6 (67%, 30-90) | 4/4 | 0.012 | 0.048 | -0.005 |
| 5000 | gain | 0.2 | 4490 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.013 | 0.052 | +0.004 |
| 5000 | gain | 0.3 | 4490 | 6/6 (100%, 61-100) | 6/6 (100%, 61-100) | 6/6 | 0.014 | 0.053 | +0.004 |

| phaselet N50 (kb) | genomes | fit ok | false subclonal Mb | errors |
|---|---|---|---|---|
| 10 | 4 | 4/4 | 55.7 | 0 |
| 50 | 4 | 4/4 | 79.8 | 0 |
| 150 | 4 | 4/4 | 83.5 | 0 |
| 400 | 4 | 4/4 | 74.2 | 0 |
| 1000 | 4 | 4/4 | 58.3 | 0 |
| 5000 | 4 | 4/4 | 58.8 | 0 |

Detection with true p/p by N50, CN-LOH at CCF 0.1: 10000: 0/6 (0%, 95% CI 0-39%), 50000: 4/6 (67%, 95% CI 30-90%), 150000: 6/6 (100%, 95% CI 61-100%), 400000: 6/6 (100%, 95% CI 61-100%), 1000000: 6/6 (100%, 95% CI 61-100%), 5000000: 6/6 (100%, 95% CI 61-100%);
gain at CCF 0.1: 10000: 1/6 (17%, 95% CI 3-56%), 50000: 6/6 (100%, 95% CI 61-100%), 150000: 4/6 (67%, 95% CI 30-90%), 400000: 4/6 (67%, 95% CI 30-90%), 1000000: 6/6 (100%, 95% CI 61-100%), 5000000: 4/6 (67%, 95% CI 30-90%); CN-LOH at CCF 0.2:
10000: 6/6 (100%, 95% CI 61-100%), 50000: 6/6 (100%, 95% CI 61-100%), 150000: 6/6 (100%, 95% CI 61-100%), 400000: 6/6 (100%, 95% CI 61-100%), 1000000: 6/6 (100%, 95% CI 61-100%), 5000000: 6/6 (100%, 95% CI 61-100%).

Reading: at 10 kb (phaselets no longer than a read: effectively unphased) a subclonal gain
at CCF 0.2-0.3 is still detected from depth, but in about half the cases as a balanced pair
((1,1)+(2,2)), so the state is wrong; copy-neutral events at CCF 0.2-0.3 keep their power
through the excess variance of per-phaselet counts. The phasing limit of DESIGN section 11
shows for the weakest events: CN-LOH at CCF 0.1 (a BAF shift of 0.035) is lost without
phasing and recovered from N50 of about 50-150 kb; a gain at CCF 0.1, now called under the
0.2.0 rule, is detected in at most one of six events at 10 kb and in four to six of six
from 50 kb. Beyond about 150 kb longer phase sets do not improve detection, and the
fraction interval is narrowest between about 150 kb and 1 Mb and slightly wider at 5 Mb
(not investigated). The fraction of CN-LOH at CCF 0.1 is biased low at every N50. The claim
that long phase sets are what make wafel sensitive is therefore only partly supported:
phase sets longer than a few reads are essential, very long ones add little at 30x for
events of this size.

Genome-level fits: all genomes are now fitted correctly (24/24 (100%, 95% CI 86-100%); copy-neutral LOH
genomes 12/12 (100%, 95% CI 76-100%), purity 0.70-0.71 against 0.7, flagged
`mostly_subclonal` 0/12 (0%, 95% CI 0-24%)). In run 4 these 12 genomes were fitted
at purity 0.74-0.81 (1/12 correct, 9/12 flagged `mostly_subclonal`): ASCAT's distance is
lowest at a biased purity when a third of the genome is subclonal, and the single local
refinement could not leave it. The purity restarts did (12/24 (50%, 95% CI 31-69%) genomes
restarted). False subclonal Mb in these genomes 410 (1638 in run 4).
Events detected with the fitted purity/ploidy 197/216 (91%, 95% CI 87-94%) (198/216 in run 4):
one CN-LOH event at CCF 0.1, N50 50 kb, is no longer detected, so the fitted result now
equals the true-purity one there.

## 7. V5: tumour-only versus matched normal, and LOH

| purity | mode | genomes | errors | fit ok | median abs purity / ploidy error | LOH regions | LOH Mb flagged het_desert | LOH Mb total CN correct | LOH Mb exact (n, 0) | LOH Mb called subclonal | non-LOH Mb flagged het_desert (of which n_min = 0) | non-LOH Mb flagged roh |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | matched | 3 | 0 | 3/3 | 0.000 / 0.000 | 18 | 0/345 | 345/345 | 336/345 | 0/345 | 0.0 (0.0) / 855 | 2.7 |
| 0.5 | tumour_only | 3 | 0 | 3/3 | 0.003 / 0.001 | 18 | 3/345 | 345/345 | 345/345 | 0/345 | 11.1 (11.1) / 855 | 0.0 |
| 0.7 | matched | 3 | 0 | 3/3 | 0.001 / 0.000 | 18 | 0/345 | 345/345 | 344/345 | 0/345 | 0.0 (0.0) / 855 | 0.9 |
| 0.7 | tumour_only | 3 | 0 | 3/3 | 0.001 / 0.000 | 18 | 63/345 | 345/345 | 345/345 | 0/345 | 11.9 (11.9) / 855 | 0.0 |
| 0.95 | matched | 3 | 0 | 3/3 | 0.001 / 0.001 | 18 | 0/345 | 345/345 | 334/345 | 0/345 | 0.0 (0.0) / 855 | 15.3 |
| 0.95 | tumour_only | 3 | 0 | 3/3 | 0.002 / 0.000 | 18 | 345/345 | 345/345 | 345/345 | 0/345 | 5.5 (5.5) / 855 | 0.0 |

By true state:

| purity | mode | true state | regions | Mb het_desert | Mb roh (total only) | Mb total correct | Mb exact |
|---|---|---|---|---|---|---|---|
| 0.5 | matched | 1+0 | 6 | 0/120 | 4/120 | 120/120 | 116/120 |
| 0.5 | matched | 2+0 | 9 | 0/165 | 4/165 | 165/165 | 161/165 |
| 0.5 | matched | 3+0 | 3 | 0/60 | 1/60 | 60/60 | 59/60 |
| 0.5 | tumour_only | 1+0 | 6 | 0/120 | 0/120 | 120/120 | 120/120 |
| 0.5 | tumour_only | 2+0 | 9 | 1/165 | 0/165 | 165/165 | 165/165 |
| 0.5 | tumour_only | 3+0 | 3 | 2/60 | 0/60 | 60/60 | 60/60 |
| 0.7 | matched | 1+0 | 6 | 0/120 | 0/120 | 120/120 | 120/120 |
| 0.7 | matched | 2+0 | 9 | 0/165 | 1/165 | 165/165 | 164/165 |
| 0.7 | matched | 3+0 | 3 | 0/60 | 0/60 | 60/60 | 60/60 |
| 0.7 | tumour_only | 1+0 | 6 | 0/120 | 0/120 | 120/120 | 120/120 |
| 0.7 | tumour_only | 2+0 | 9 | 3/165 | 0/165 | 165/165 | 165/165 |
| 0.7 | tumour_only | 3+0 | 3 | 60/60 | 0/60 | 60/60 | 60/60 |
| 0.95 | matched | 1+0 | 6 | 0/120 | 3/120 | 120/120 | 117/120 |
| 0.95 | matched | 2+0 | 9 | 0/165 | 7/165 | 165/165 | 158/165 |
| 0.95 | matched | 3+0 | 3 | 0/60 | 0/60 | 60/60 | 60/60 |
| 0.95 | tumour_only | 1+0 | 6 | 120/120 | 0/120 | 120/120 | 120/120 |
| 0.95 | tumour_only | 2+0 | 9 | 165/165 | 0/165 | 165/165 | 165/165 |
| 0.95 | tumour_only | 3+0 | 3 | 60/60 | 0/60 | 60/60 | 60/60 |

Reading: unchanged from run 2. The tumour-only failure of the first run is fixed. At purity 0.95 tumour-only,
copy-neutral LOH (2+0) is now segmented out, called with n_min = 0 and flagged `het_desert`
(165/165 Mb exact, 165/165 Mb
flagged); deletion and amplified LOH were and are found. At purity 0.5 and 0.7 the tumour
still carries enough minor-allele reads for het calls (the simulator's het-calling threshold
is 15% minor-allele fraction, the same bound the caller assumes), so LOH is called from the
ordinary likelihood. With a matched normal, the few Mb of LOH that overlap a simulated
germline ROH are reported total-only with flag `roh` (correct total, no allele split),
which is why "exact" falls just short of the total there.

The cost of the tumour-only rule: germline ROH outside LOH is reported as 2+0 with
`het_desert`, on average 3.16 Mb per 400 Mb genome (by
purity: 0.5: 3.7, 0.7: 3.96, 0.95: 1.82); the simulator places 1% of each
genome in ROH, and real genomes can carry far more (consanguinity, some populations). With
a matched normal the same regions are reported total-only (`roh`), which is correct.

## 8. V6 robustness and V7 segmentation penalty

![V6](../benchmarks/figures/v6_robustness.png)

| condition | clonal genomes: any subclonal call | subclonal segments (Mb) | false / called bp (+ desert edges) | fit ok (all genomes) | event genomes: false subclonal Mb | events detected (fitted) | events detected (true p/p) | pair exact (true p/p) | kappa / rho_bb (median) | errors |
|---|---|---|---|---|---|---|---|---|---|---|
| simulator defaults | 0/3 | 0 (0.0) | 0/49 (+0) | 6/6 | 1.3 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.04 / 0.0001 | 0 |
| phase switch errors x10 (0.2 per Mb) | 1/3 | 1 (0.4) | 1/51 (+1) | 6/6 | 6.2 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.07 / 0.0001 | 0 |
| fixed-pattern depth noise x3 (log-sd 0.09) | 0/3 | 0 (0.0) | 0/53 (+2) | 6/6 | 2.0 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.26 / 0.0001 | 0 |
| depth wave amplitude x3 (0.03) | 1/3 | 1 (1.8) | 2/53 (+1) | 6/6 | 6.8 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.10 / 0.0001 | 0 |
| depth wave amplitude x5 (0.05) | 0/3 | 0 (0.0) | 0/55 (+5) | 6/6 | 9.8 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.11 / 0.0001 | 0 |
| extra per-bin gamma depth noise (variance 0.05) | 0/3 | 0 (0.0) | 0/51 (+2) | 6/6 | 4.9 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 2.04 / 0.0001 | 0 |
| tumour depth 10x | 0/3 | 0 (0.0) | 0/47 (+0) | 6/6 | 44.2 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.08 / 0.0001 | 0 |
| haplotag error 2% (caller assumes 0.5%) | 0/3 | 0 (0.0) | 0/49 (+0) | 6/6 | 1.6 | 18/18 (100%, 82-100) | 18/18 (100%, 82-100) | 18/18 | 1.04 / 0.0001 | 0 |

Reading: no condition cost sensitivity on these 20 Mb events (all 18/18). On the clonal
genomes, switch errors x10 and depth waves x3 each produced one false subclonal segment
(a 0.4 Mb segment at a chromosome end and a 1.8 Mb balanced depth-only call; the larger
waves x5 produced none, so this is chance at this sample size, not a dose response). In the
event genomes all fits are now correct (48/48 (100%, 95% CI 93-100%) over all V6 genomes); in run 4
switch errors x10 and depth 10x each cost one wrong fit and left 116 and 154 Mb of false
subclonal sequence, now 6.2 and 44.2 Mb. Fixed-pattern
noise, extra per-bin depth noise and a 2% tag error (the caller assumes 0.5%) were benign.
With 3 + 3 genomes per condition these are coarse checks only.

V7, `seg_penalty` (same simulated data at each value):

| metric | seg_penalty 0.5 | seg_penalty 0.75 | seg_penalty 1 |
|---|---|---|---|
| clonal genomes: false / called bp | 0/62 | 0/62 | 0/62 |
| clonal genomes: desert edges without a true boundary | 11 | 11 | 11 |
| clonal genomes: subclonal segments (Mb) | 0 (0.0) | 0 (0.0) | 0 (0.0) |
| event genomes: false bp | 3/42 | 0/36 | 0/35 |
| event genomes: false subclonal Mb | 10.8 | 40.5 | 40.5 |
| cnloh CCF 0.1: detected (true p/p) | 2/2 | 2/2 | 2/2 |
| cnloh CCF 0.1: edges found | 3/4 | 0/4 | 0/4 |
| cnloh CCF 0.2: detected (true p/p) | 2/2 | 2/2 | 2/2 |
| cnloh CCF 0.2: edges found | 4/4 | 4/4 | 4/4 |
| cnloh CCF 0.3: detected (true p/p) | 2/2 | 2/2 | 2/2 |
| cnloh CCF 0.3: edges found | 4/4 | 4/4 | 4/4 |
| gain CCF 0.1: detected (true p/p) | 1/2 | 2/2 | 2/2 |
| gain CCF 0.1: edges found | 0/4 | 0/4 | 0/4 |
| gain CCF 0.2: detected (true p/p) | 2/2 | 2/2 | 2/2 |
| gain CCF 0.2: edges found | 4/4 | 4/4 | 4/4 |
| gain CCF 0.3: detected (true p/p) | 2/2 | 2/2 | 2/2 |
| gain CCF 0.3: edges found | 4/4 | 4/4 | 4/4 |

Reading: the default is now 0.5, the lowest value tested. On the clonal genomes the
penalty made no difference (no false breakpoints or subclonal calls at any value). In the
event genomes 0.5 places most edges of CN-LOH at CCF 0.1 (none at 0.75 or 1.0), which cuts
the false subclonal Mb in their flanks to about a quarter, at the cost of a few false
breakpoints; one gain at CCF 0.1 was detected at 0.75 and 1.0 but not at 0.5. The
follow-up experiment found that 0.35 gave many false segments, hence 0.5. The evidence here
(two genomes per design) is thin.

## 8b. V8: homozygous deletions

The question: a segmentation driven mainly by the BAF track (as in Battenberg's public
code, which segments the phased BAF) is blind to a homozygous deletion on a balanced
background, where the haplotype fraction stays 0.5 inside and outside and only depth
changes. Does wafel's joint depth + haplotype segmentation find such deletions, down to
what size and purity, and what would a BAF-decides partition have missed on the same
data?

Design (`designs.homdel_genome`, `experiments._run_v8`): every genome carries clonal 0+0
deletions of 30, 50, 100, 250 and 500 kb, three of each on a 1+1 background and three on a
1+0 (LOH) background, a 1 Mb deletion on each background and a 3 Mb deletion on one of
them (alternating between replicates); each deletion sits in the middle of its own
chromosome with 4 Mb of background on each side. Clonal anchors (2+1, 2+2) keep purity
identifiable; a diploid filler keeps clonal homozygous deletion at about 1% of the genome
(largest: 0.011), well below the 2% acceptance cap
(`Config.max_homdel_frac`), so that cap is not what is tested. A 1+0 arm carries subclonal
deletions of the last copy (1+0 to 0+0) of 1 and 3 Mb at CCF 0.3 and 0.6. Grid: purity
{0.3, 0.6, 0.9} x {tumour-only, matched normal 30x} x 4 replicates, 30x tumour
(24 genomes). Cells of up to 500 kb hold 12 deletions per background,
purity and mode; the 1 and 3 Mb deletions are fewer per cell and are pooled in the tables.
60x was left out to stay within the time budget.

Three segmentations of the same simulated data, each followed by the full fit:

- **defaults**;
- **true edges supplied**: the true deletion edges passed to `segment(..., breakpoints=)`
  as candidates, as long-read SV callers would supply them for real deletions;
- **BAF-decides partition**: an emulation inside wafel of a BAF-first segmentation, NOT
  Battenberg. The depth noise passed to `segment()` is inflated 1e4-fold so depth carries
  no weight in the partition; the depth standard errors are then recomputed with the true
  noise before fitting, so only the partition differs.

Metrics per deletion (fitted purity/ploidy and true values supplied): **found as 0
copies** if calls whose total copy number (the clonal state, or the larger-fraction state
of a subclonal call; `n_tot1`) is 0 cover at least half the deletion; **found as a loss,
not 0** if calls below the background total cover at least half; otherwise **missed**.
Edge error: mean distance of the ends of the overlapping 0-copy calls from the true edges.
Per genome: Mb called 0 copies outside any true deletion (including overshoot at the
edges of true deletions), and isolated false 0-copy calls (overlapping no true deletion).

![V8](../benchmarks/figures/v8_homdel.png)

Found as 0 copies, by size (purity and mode pooled; k/n deletions):

| segmentation | background | 30 kb | 50 kb | 100 kb | 250 kb | 500 kb | 1000 kb | 3000 kb |
|---|---|---|---|---|---|---|---|---|
| default | 1+1 | 23/72 | 34/72 | 43/72 | 56/72 | 70/72 | 24/24 | 12/12 |
| default | 1+0 | 12/72 | 16/72 | 32/72 | 49/72 | 55/72 | 24/24 | 12/12 |
| breakpoints | 1+1 | 40/72 | 48/72 | 54/72 | 66/72 | 72/72 | 24/24 | 12/12 |
| breakpoints | 1+0 | 27/72 | 31/72 | 47/72 | 50/72 | 59/72 | 24/24 | 12/12 |
| baf_decides | 1+1 | 0/72 | 0/72 | 0/72 | 0/72 | 0/72 | 0/24 | 0/12 |
| baf_decides | 1+0 | 10/72 | 12/72 | 12/72 | 32/72 | 46/72 | 21/24 | 12/12 |

Defaults, by background, purity and mode:

| background | purity | mode | 30 kb | 50 kb | 100 kb | 250 kb | 500 kb | 1000 kb | 3000 kb |
|---|---|---|---|---|---|---|---|---|---|
| 1+0 | 0.3 | matched | 0/12 | 0/12 | 0/12 | 0/12 | 0/12 | 4/4 | 2/2 |
| 1+0 | 0.3 | tumour_only | 0/12 | 0/12 | 0/12 | 1/12 | 7/12 | 4/4 | 2/2 |
| 1+0 | 0.6 | matched | 0/12 | 1/12 | 2/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+0 | 0.6 | tumour_only | 0/12 | 1/12 | 6/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+0 | 0.9 | matched | 1/12 | 2/12 | 12/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+0 | 0.9 | tumour_only | 11/12 | 12/12 | 12/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+1 | 0.3 | matched | 0/12 | 0/12 | 0/12 | 0/12 | 10/12 | 4/4 | 2/2 |
| 1+1 | 0.3 | tumour_only | 0/12 | 0/12 | 0/12 | 8/12 | 12/12 | 4/4 | 2/2 |
| 1+1 | 0.6 | matched | 0/12 | 0/12 | 7/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+1 | 0.6 | tumour_only | 1/12 | 10/12 | 12/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+1 | 0.9 | matched | 10/12 | 12/12 | 12/12 | 12/12 | 12/12 | 4/4 | 2/2 |
| 1+1 | 0.9 | tumour_only | 12/12 | 12/12 | 12/12 | 12/12 | 12/12 | 4/4 | 2/2 |

Summary per segmentation:

| segmentation | deletions | found as 0 copies (fitted) | found as 0 copies (true p/p) | found as a loss, not 0 | missed | median (max) edge error, kb | fit ok | 0-copy Mb outside true deletions (genomes with any) | isolated false 0-copy calls (Mb) | false / called bp | errors |
|---|---|---|---|---|---|---|---|---|---|---|---|
| defaults | 792 | 462/792 (58%, 55-62) | 462/792 (58%, 55-62) | 1/792 | 329/792 | 0 (255) | 24/24 | 4.66 (18/24) | 1 (0.06) | 2/1207 | 0 |
| true deletion edges supplied as candidate breakpoints | 792 | 566/792 (71%, 68-75) | 566/792 (71%, 68-75) | 0/792 | 226/792 | 0 (240) | 24/24 | 2.96 (14/24) | 1 (0.06) | 2/1416 | 0 |
| BAF-decides partition (emulation inside wafel, not Battenberg) | 792 | 145/792 (18%, 16-21) | 145/792 (18%, 16-21) | 16/792 | 631/792 | 0 (535) | 24/24 | 2.15 (13/24) | 0 (0.00) | 0/483 | 0 |

Subclonal deletions of the last copy:

| segmentation | size (Mb) | CCF | detected (fitted) | detected (true p/p) | exact pair (true p/p) | median fraction error | interval coverage |
|---|---|---|---|---|---|---|---|
| baf_decides | 1 | 0.3 | 0/12 | 0/12 | 0/0 | NA | 0/0 |
| baf_decides | 1 | 0.6 | 5/12 | 5/12 | 5/5 | +0.020 | 5/5 |
| baf_decides | 3 | 0.3 | 8/12 | 8/12 | 8/8 | -0.233 | 2/8 |
| baf_decides | 3 | 0.6 | 9/12 | 9/12 | 9/9 | -0.006 | 7/9 |
| breakpoints | 1 | 0.3 | 6/12 | 6/12 | 6/6 | +0.033 | 6/6 |
| breakpoints | 1 | 0.6 | 8/12 | 8/12 | 8/8 | +0.009 | 8/8 |
| breakpoints | 3 | 0.3 | 9/12 | 9/12 | 9/9 | +0.011 | 9/9 |
| breakpoints | 3 | 0.6 | 11/12 | 11/12 | 11/11 | -0.013 | 9/11 |
| default | 1 | 0.3 | 6/12 | 6/12 | 6/6 | +0.024 | 6/6 |
| default | 1 | 0.6 | 9/12 | 8/12 | 8/8 | +0.009 | 8/8 |
| default | 3 | 0.3 | 9/12 | 9/12 | 9/9 | +0.011 | 9/9 |
| default | 3 | 0.6 | 10/12 | 10/12 | 10/10 | -0.010 | 8/10 |

Overall found as 0 copies: defaults 462/792 (58%, 95% CI 55-62%); true edges supplied
566/792 (71%, 95% CI 68-75%); BAF-decides 145/792 (18%, 95% CI 16-21%), of which on the 1+1
background 0/396 (0%, 95% CI 0-1%).

Reading:

- A partition decided by the haplotype fraction alone misses every homozygous deletion on a
  balanced background, at every size and purity, and finds fewer on the LOH background
  than the default; the default joint depth + haplotype segmentation finds deletions on the
  balanced background from about 500 kb at purity 0.3, 100-250 kb at purity 0.6 and
  30-50 kb at purity 0.9.
- The LOH background is harder than the balanced one at low purity (smaller relative
  depth drop): at purity 0.3 only the 1 and 3 Mb deletions are found reliably.
- Supplying the true deletion edges (as long-read SV calls would) raises detection for
  deletions of 30-250 kb on the balanced background and 30-100 kb on the LOH background.
- Calls of 0 copies outside true deletions are almost all overshoot at the edges of true
  deletions; isolated false 0-copy calls: 1 in
  24 genomes. All fits were correct (24/24 (100%, 95% CI 86-100%)).
- Tumour-only does better than matched normal for small deletions. On the LOH background at
  high purity this is a simulator artefact (next list). On the balanced background the
  likely cause is the matched normal's sampling noise in ratio mode (the normal is also at
  30x); not verified.
- Subclonal deletions of the last copy: 3 Mb at CCF 0.6 is found in most genomes, 1 Mb at
  CCF 0.3 in about half; the BAF-decides partition misses the 1 Mb deletion at CCF 0.3
  entirely.

What the simulator does not model here, and why some cells are optimistic:

- In tumour-only mode, het callability ignores depth: inside a deletion only normal cells
  contribute reads, the minor-haplotype fraction is 0.5, so the simulator calls hets and
  tags reads there. In a real pure tumour a homozygous deletion has almost no reads, so no
  het calls and no tags. On the 1+0 background at high purity this creates a tagged island
  inside a het desert, whose forced desert edges outline the deletion. The tumour-only
  results on the LOH background at purity 0.9 therefore overstate what real data will give.
- No reads are mis-mapped into deleted sequence (real deletions collect some mismapped
  reads, which raises their apparent depth).
- Deletion breakpoints are clean (no microhomology, inversions or nearby complex events).

## 9. What this does not show

- **The simulator and the caller share a model.** Assumptions of the caller that the
  simulator honours exactly: Poisson molecule arrival given copy number; the ASCAT
  equations with gamma = 1; phaselets with independent random orientation; at most two
  populations per segment; female genomes with no germline CNVs. From the independent code
  review, further shared assumptions that make these results optimistic:
  - no allelic or reference-bias overdispersion is simulated (haplotype counts are
    binomial), so the estimated dispersion factor `phi_b` is always about 1 and its
    estimation is not tested;
  - the haplotag error is uniform across the genome and equal to the caller's default
    (except the 2% condition in V6);
  - phase sets never interleave, and switch errors are clean flips (no flip blocks, no
    partially mis-phased reads);
  - read lengths are lognormal;
  - the GC effect has exactly the functional form the normaliser fits;
  - tumour and normal share an identical fixed depth pattern, which ratio mode then
    cancels exactly;
  - depth waves have 3-9 Mb periods, with no chromosome-scale or arm-scale bias;
  - there are no duplicates, chimeric reads or collapsed repeats;
  - het callability in tumour-only mode is a hard cut at 15% minor-allele fraction, the
    same bound the caller uses to decide when a desert forces n_min = 0.
- Assumptions the simulator violates, in a controlled way: GC bias of a different shape
  in tumour and normal, fixed-pattern and wave-like depth artefacts, low-mappability bins,
  switch errors, ROH deserts, het-calling drop-out in tumour-only mode, 2% tag error and
  gamma per-bin depth noise (V6). Each was benign at the tested strength except low depth.
- Not simulated at all, so untested: reference-allele bias in haplotagging; mapping
  artefacts in segmental duplications and other repeats; real replication-timing
  profiles; read-length distributions with long tails; correlated errors in LongPhase
  phasing (long flip blocks); germline CNVs and tumour-in-normal contamination; three or
  more populations in one segment, nested subclones, focal events below 2 Mb at
  subclonal fractions; male genomes (chrX/chrY hemizygosity); ONT data.
- The purity/ploidy experiment uses one random profile per cell; rates per cell rest on
  12 or 20 runs and their intervals are wide.
- The fixes listed in 0(c) were made in response to the first run on these same designs
  and seeds, so their success here is not independent evidence.
- The purity-restart rule and its two constants (`purity_restarts`, `restart_min_gain`)
  were chosen on V1, V2, V3, V4 and V6 genomes themselves, so this benchmark cannot show that
  the rule holds on other genomes. A held-out check on 208 other simulated genomes (same
  simulator; new seeds, and two other purities with three other cell fractions) is
  reported in `benchmarks/followup/README.md`: the restarts fixed 56 fits there and
  broke 2 (constants from `purity_restarts_holdout.csv`).
- V3 genomes place about a third of the genome at one CCF. That stresses the fit beyond
  what most tumours do; the true-p/p columns are the measure of caller power, the fitted
  columns a worst case for fit robustness.
- Nothing here compares wafel with ASCAT, Battenberg or Wakhan; that needs real data
  (COLO829, HCC1395, in-silico mixtures; DESIGN section 10).
- Runtime of the library on real BAMs (`count`) is not measured here.
- Depth waves and local depth noise in real data are the main untested risk for false
  subclonal calls on short segments: under 0.2.0 a segment can be called subclonal from
  depth alone, and the simulated waves (periods 3-9 Mb, amplitude up to 0.05) are milder and
  simpler than real ones. The simulator has no replication-timing signal at all.

## 10. Files

- `benchmarks/run_benchmarks.py`: the harness (`--quick`, `--jobs`, `--only`, `--report`).
- `benchmarks/wbench/`: `designs.py` (designed genomes), `evaluate.py` (all metrics),
  `experiments.py` (grids and runners), `summarise.py` (tables), `figures.py`.
- `benchmarks/make_report.py` and `benchmarks/VALIDATION.template.md`: this report.
- `benchmarks/results/*.tsv`: one row per simulated genome (`v1`, `v2`, `*_genomes`) or
  per event (`*_events`, `v5_regions`), with every design factor, the seed and the raw
  outcome; `summary.json`; `run_info.json` (timings, versions).
