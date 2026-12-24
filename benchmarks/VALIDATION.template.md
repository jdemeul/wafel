# wafel: validation on simulated data

<!-- GENERATED FILE. Edit benchmarks/VALIDATION.template.md and run
     python3 benchmarks/make_report.py ; every number below comes from the TSVs in
     benchmarks/results via benchmarks/wbench/summarise.py. -->

> **This report is for wafel 0.2.0** and is kept as the record of that version. What
> changed in 0.3.0rc1, and how the same benchmarks came out with it, is in
> `docs/VALIDATION_0.3.md` (tables in `benchmarks/results_0.3/`). wafel 0.2.0 on real
> data is in `validation/real/REPORT.md`.

Results of the following runs ({{info:n_tasks_all}} simulated genomes, {{info:cpu_seconds_all}}
CPU seconds in total):

{{table:run_info}}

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
   subclonal at a single CCF (a stress design). Fits correct: {{val:v3.fit_ok}}; of the wrong
   fits, {{val:v3.wrong_at_ccf05}} are in the CCF 0.5 designs. A subclone in exactly half of
   the cells gives the same depth and haplotype fractions as a doubled genome with those
   segments clonal, so copy number alone cannot tell the two apart; wafel reports the
   doubled one and flags it. For gain, loss and CN-LOH (24 genomes) the doubled solution is
   chosen (for example gain, purity 0.4: fitted purity 0.25, ploidy 4.49, against 0.40 and
   2.25), flagged `alt_lower_ploidy_subclonal`, with the truth listed at rank 2 (all 8
   CN-LOH genomes) or 4-6 (gain, loss). This is a known ambiguity of copy-number data, not
   a bug. The events of those genomes are then called clonal: fitted detection at
   CCF 0.5 by type {{val:v3.ccf05_fitted_by_type}}. The gain on a 2+1 background escapes,
   because its doubled solution lies above the ploidy cap of 5.5; 3 of its 8 genomes (all at
   purity 0.4) are still fitted wrongly (purity 0.66, ploidy 4.79 against 2.78, flagged
   `purity_restart`), but its events are detected. The 5 correct fits at CCF 0.5 are all of
   this type. Overall detection with
   the fitted purity/ploidy {{val:v3.detected}}, with the true values supplied
   {{val:v3.detected_oracle}}; in correctly fitted genomes {{val:v3.detected_in_correct_fits}}
   against {{val:v3.detected_oracle_in_correct_fits}} with the true values. The other wrong
   V3 fits, all at purity 0.4, are scattered: five doubled fits at CCF 0.2-0.7 and a gain on a
   2+1 background at CCF 0.1 fitted at ploidy 4.6 (flagged `ambiguous` or `purity_restart`),
   two CN-LOH genomes at CCF 0.3 fitted at ploidy x1.5 (flagged `mostly_subclonal`), and task
   261 (item 2).
   Rank-1 flags of all wrong fits: {{val:v3.wrong_flags}}.
   Rank of the truth among the listed solutions, all wrong fits: {{val:v3.wrong_truth_rank}}.
2. **One fit made worse by the restarts** (V3 task 261: gain on a 2+1 background, CCF 0.2,
   30x, purity 0.4): purity 0.416 before, 0.466 after a restart (flags `purity_restart`,
   `alt_higher_ploidy_explains_subclonal`), now outside the 0.05 tolerance. The restarts
   fixed 26 V3 fits and broke this one. In V4 one event fewer is detected with the fitted
   purity/ploidy (CN-LOH, CCF 0.1, N50 50 kb), so the fitted result there now equals the
   true-purity one. Fit time grew: median per hg38-size genome (V2) {{val:v2.t_fit_median}} s,
   maximum {{val:v2.t_fit_max}} s, against 1.9 and 6.4 s in run 4; this run shared its two
   cores with a test suite for about six minutes, so these times are upper bounds.
3. **False subclonal calls on clonal genomes.** V1: {{val:v1.sub_segments}} segment(s)
   ({{val:v1.sub_mb}} Mb) in {{val:v1.any_sub}} genomes; V6: {{val:v6.clonal_fp_segments}};
   V2 (random hg38, correct fits only): {{val:v2.fp_segments_correct_fits}}. In this run two
   of the three V1 segments (0.3 and 1.9 Mb) straddle a true breakpoint that the
   segmentation did not place, so they mix two adjacent clonal states. The third (3.4 Mb,
   tumour-only, purity 0.9, 60x) is a correctly delimited clonal 2+0 segment whose depth
   ratio is 5% low: its raw depth is about 30% below its neighbours and the GC correction
   removes most but not all of that (with the noise redrawn under five other seeds its
   ratio was 0.99-1.01). Of the two V6 segments, one
   (0.4 Mb) sits at a chromosome end under switch errors x10 and one (1.8 Mb) is a
   balanced depth-only call (1+1 mixed with 2+2) under depth waves x3. Short segments
   driven by depth alone are the main specificity risk on real data (section 9).
4. **Sensitivity at CCF 0.1** (true purity/ploidy): {{val:v3.ccf01_all_oracle}} of V3
   events at CCF 0.1; by type {{val:v3.ccf01_oracle}}; at 40 Mb
   {{val:v3.ccf01_oracle_40mb}}. Copy-neutral LOH is found from about 10 Mb; single-copy
   gains and losses in about half of 40 Mb events; a gain on a 2+1 background rarely.
5. **Fraction intervals are too narrow.** Coverage of the 95% interval with the true
   purity/ploidy: {{val:v3.coverage_oracle}}; at CCF 0.1 it is well below 95% (section 5).
   With the fitted purity/ploidy: {{val:v3.coverage}}.
6. **Homozygous deletions (V8):** found as zero copies {{val:v8.zero_default}} overall; at
   purity 0.3 only from about 500 kb (balanced background) or 1 Mb (LOH background); a
   matched normal does worse than tumour-only for small deletions (section 8b).
7. **Robustness**: detection held under every perturbation of V6
   ({{val:v6.switch_x10.detected}} under switch errors x10). False subclonal sequence in the
   event genomes is now small under switch errors x10 ({{val:v6.switch_x10.event_fp_mb}} Mb;
   116 Mb in run 4) and lower at depth 10x ({{val:v6.depth10.event_fp_mb}} Mb; 154 Mb in
   run 4), because those fits are no longer purity-shifted.
8. **Tumour-only: germline runs of homozygosity are reported as copy-neutral LOH** (2+0,
   flag `het_desert`), {{val:v5.to_roh_minor0_mb_per_genome}} Mb per 400 Mb genome on average
   (the simulator places 1% of the genome in ROH). Documented limitation; the flag is the
   only warning.
9. **Random hg38 tumours (V2)**: rank 1 correct {{val:v2.ok}}, truth at rank <= 2
   {{val:v2.rank_le2}}. The wrong fits are WGD tumours with under 5% of the genome at odd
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
| crashed genomes (all experiments) | 7/388 | 0/388 | 0/412 | {{val:all.crashed}} |
| V1 fits correct | 43/48 | 46/48 | 47/48 | {{val:v1.fit_ok}} |
| V1 subclonal segments on clonal genomes | 1 | 1 | 3 | {{val:v1.sub_segments}} |
| V1 false / called breakpoints (desert edges separate from run 2) | 1/600 | 0/678 | 2/697 | {{val:v1.false_bp}}/{{val:v1.called_bp}} |
| V2 rank 1 correct | 39/60 | 54/60 | 53/60 | {{val:v2.ok}} |
| V2 truth at rank <= 2 | 45/60 | 60/60 | 60/60 | {{val:v2.rank_le2}} |
| V2 wrong fits carrying any flag | 14/21 | 6/6 | 7/7 | {{val:v2.wrong_flagged}} |
| V2 false subclonal segments in correct fits | - | 0 in 0/54 | 3 in 3/53 | {{val:v2.fp_segments_correct_fits}} |
| V3 genome fits correct | - | 102/160 | 99/160 | {{val:v3.fit_ok}} |
| V3 genomes with purity error > 0.05 | - | - | 59/160 | {{val:v3.purity_err_gt05}} |
| V3 detected, fitted purity/ploidy | 412/1600 | 597/1600 | 927/1600 | {{val:v3.detected}} |
| V3 detected, true purity/ploidy | 1001/1600 | 1045/1600 | 1275/1600 | {{val:v3.detected_oracle}} |
| V3 at CCF 0.1, true purity/ploidy | - | 36/320 | 100/320 | {{val:v3.ccf01_all_oracle}} |
| V3 exact pair (of detected), fitted / true | 404/412 / 941/1001 | 579/597 / 998/1045 | 867/927 / 1220/1275 | {{val:v3.exact}} / {{val:v3.exact_oracle}} |
| V3 interval coverage, fitted / true | 203/404 / 836/941 | 298/579 / 892/998 | 523/867 / 1091/1220 | {{val:v3.coverage}} / {{val:v3.coverage_oracle}} |
| V3 false subclonal Mb, fitted purity/ploidy | - | - | 5187 | {{val:v3.fp_mb_fitted}} |
| V4 genome fits correct | - | 18/24 | 13/24 | {{val:v4.fit_ok}} |
| V5 tumour-only, purity 0.95, CN-LOH exact (2+0) | 0/165 Mb | 165/165 Mb | 165/165 Mb | {{val:v5.exact_mb_tumour_only_p95_s2_0}} |
| V6 genome fits correct | - | 47/48 | 46/48 | {{val:v6.fit_ok_all}} |
| V6 false subclonal segments, clonal genomes | - | 0 in 0/24 | 2 in 2/24 | {{val:v6.clonal_fp_segments}} |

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

{{table:crashes}}

## 3. V1: calibration on clonal genomes

{{table:v1_table}}

Over {{val:v1.n_aberrant}} clonal random genomes ({{val:v1.genome_mb}} Mb in total),
{{val:v1.sub_segments}} segment(s) ({{val:v1.sub_mb}} Mb) were called subclonal; genomes with
any subclonal call: {{val:v1.any_sub}}. False breakpoints: {{val:v1.false_bp}} of
{{val:v1.called_bp}} called, plus {{val:v1.desert_bp}} het-desert edges without a true
boundary (section 1; `benchmarks/check_desert_boundaries.py` confirms that every unmatched
boundary on these genomes is such an edge). Correct fits: {{val:v1.fit_ok}}; the
genome-wide fraction of correct clonal states has median {{val:v1.correct_as_median}},
minimum {{val:v1.correct_as_min}} (a wrong fit sets it to near zero). Flat genomes:
`nonaberrant` raised in {{val:v1.flat_nonaberrant}}, any subclonal call in
{{val:v1.flat_any_sub}}; `nonaberrant` was never raised on an aberrant genome
({{val:v1.aberrant_nonaberrant}}). Genomes whose truth exceeds wafel's 2% homozygous-deletion
cap: {{val:v1.truth_homdel_genomes}}.

Lowest genome-wide correctness (seed and factors to reproduce):

{{list:v1.worst}}

Reading: false subclonal calls and false breakpoints remain rare on clonal genomes, but
are no longer zero. Two of the three false subclonal segments of this run straddle a true
breakpoint that the segmentation did not place, so the segment really is a mixture of two
adjacent clonal states; the third is a clonal LOH segment with a 5% residual depth bias
after GC correction (section 0(a)3). The one wrong fit is a tumour-only genome at purity 0.3 and 60x fitted at double
ploidy, flagged `ambiguous` and `alt_lower_ploidy_subclonal`, truth at rank 2. One flat
genome (tumour-only, purity 0.9, 30x) was fitted rather than reported `nonaberrant`; it
received no subclonal call.

## 4. V2: purity and ploidy on random hg38 tumours

![V2]({{fig:v2_purity_ploidy.png}})

By purity:

{{table:v2_by_purity}}

By depth:

{{table:v2_by_depth}}

By whole-genome doubling and by subclonal burden:

{{table:v2_by_wgd}}

{{table:v2_by_burden}}

Outcome classes (the 50%-subclone versus WGD ambiguity is the `doubled` / `halved`
columns; `halved_unidentifiable` are WGD truths without odd clonal states, for which the
halved answer is the documented and defensible choice):

{{table:v2_classes}}

Correct among identifiable runs (not an all-even WGD truth): {{val:v2.ok_identifiable}}; by depth
{{val:v2.ok_by_depth_identifiable}}; by purity {{val:v2.ok_by_purity_identifiable}}.

Flags on the chosen solution and how often they accompany a wrong fit:

{{table:v2_flags}}

Wrong fits (seed and design factors to reproduce; the harness's `_run_v2` builds the
profile from the seed):

{{list:v2.failures}}

Reading: every halved fit is a WGD truth with under 5% of the genome at odd clonal states
(column "truth < 5% odd"), flagged `preferred_over_x2`, truth at rank 2; the halved solution
explains the data with integer states and is the documented choice, so these count as
wrong only against the simulator's truth. The one other wrong fit is a near-diploid tumour
with moderate subclonal burden fitted at double ploidy at 60x, flagged
`alt_lower_ploidy_subclonal`, truth at rank 2. Every wrong fit carries a flag;
`preferred_over_x2` also fires on correct fits, so it marks the WGD ambiguity, not an
error. Among correct fits, false subclonal segments: {{val:v2.fp_segments_correct_fits}};
correct fits with more than 5 Mb of subclonal calls on truth-clonal sequence:
{{val:v2.fp_mb_gt5_correct_fits}} (this counts any subclonal call on truth-clonal sequence,
including calls that extend past a true subclonal event).
These are 60 tumours, one per cell: the rates per factor level rest on 12 or 20 runs.

## 5. V3: subclonal sensitivity and accuracy

![V3 fitted]({{fig:v3_detection.png}})

![V3 true purity/ploidy]({{fig:v3_detection_oracle.png}})

Detection with the fitted purity/ploidy (pooled over depth and purity; k/n events):

{{table:v3_detect_grid}}

Detection with the true purity and ploidy supplied:

{{table:v3_detect_grid_oracle}}

Overall detection: fitted {{val:v3.detected}}; true p/p {{val:v3.detected_oracle}}. Of
detected events, exact state pair: fitted {{val:v3.exact}}, true p/p
{{val:v3.exact_oracle}}; equivalent pair (fitted) {{val:v3.equivalent}}. Coverage of the
95% interval: fitted {{val:v3.coverage}}, true p/p {{val:v3.coverage_oracle}}.

Fit outcome by event type and CCF (each genome carries ten events at that CCF):

{{table:v3_fit_by_ccf}}

Per type, depth and purity, with both fits:

{{table:v3_by_type_depth_purity}}

Fraction accuracy for events of 10 Mb or more:

![V3 fraction]({{fig:v3_fraction.png}})

(Figure: true purity/ploidy supplied, so it shows the caller's own calibration; the table gives both.)

{{table:v3_fraction}}

Genome-level fit and false subclonal Mb (outside the designed events):

{{table:v3_genomes}}

Fits counted correct by the tolerances whose calls nonetheless put more than 10% of the
genome in false subclonal calls (failure 5): {{val:v3.ok_fit_poor_calls_n}}.

{{list:v3.ok_fit_poor_calls}}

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
  read as clonal; the purity restarts removed most of that ({{val:v3.n_restarted}} genomes
  restarted, {{val:v3.restarted_correct}} of them now correct; genomes with purity error above
  0.05: {{val:v3.purity_err_gt05}}, median error {{val:v3.purity_err_median}}).
- False subclonal sequence outside the events, fitted purity/ploidy: {{val:v3.fp_mb_fitted}}
  Mb (5187 Mb in run 4); with the true purity/ploidy {{val:v3.fp_mb_oracle}} Mb.
- With the fitted purity/ploidy, coverage of the 95% interval rose from 523/867 in run 4
  to {{val:v3.coverage}}, because fewer fits are purity-shifted. The interval covers the
  truth slightly less often than nominal with the true purity/ploidy at CCF 0.2 and above, and much less often at CCF 0.1 (CN-LOH and
  single-copy gains around one half; table above).
- Events at CCF 0.1 that are detected are poorly localised: the median boundary error is
  of the order of 1-3 Mb, often because the call extends into the 5 Mb flanks; their
  fraction is then biased low and the interval coverage is poor.

## 6. V4: what phasing buys

![V4]({{fig:v4_phasing.png}})

{{table:v4_table}}

{{table:v4_genomes}}

Detection with true p/p by N50, CN-LOH at CCF 0.1: {{val:v4.oracle_cnloh_ccf10_by_n50}};
gain at CCF 0.1: {{val:v4.oracle_gain_ccf10_by_n50}}; CN-LOH at CCF 0.2:
{{val:v4.oracle_cnloh_ccf20_by_n50}}.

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

Genome-level fits: all genomes are now fitted correctly ({{val:v4.fit_ok}}; copy-neutral LOH
genomes {{val:v4.fit_ok_cnloh}}, purity {{val:v4.cnloh_purity_hat_range}} against 0.7, flagged
`mostly_subclonal` {{val:v4.cnloh_mostly_subclonal}}). In run 4 these 12 genomes were fitted
at purity 0.74-0.81 (1/12 correct, 9/12 flagged `mostly_subclonal`): ASCAT's distance is
lowest at a biased purity when a third of the genome is subclonal, and the single local
refinement could not leave it. The purity restarts did ({{val:v4.n_restarted}} genomes
restarted). False subclonal Mb in these genomes {{val:v4.fp_mb_fitted}} (1638 in run 4).
Events detected with the fitted purity/ploidy {{val:v4.detected_fitted}} (198/216 in run 4):
one CN-LOH event at CCF 0.1, N50 50 kb, is no longer detected, so the fitted result now
equals the true-purity one there.

## 7. V5: tumour-only versus matched normal, and LOH

{{table:v5_table}}

By true state:

{{table:v5_by_state}}

Reading: unchanged from run 2. The tumour-only failure of the first run is fixed. At purity 0.95 tumour-only,
copy-neutral LOH (2+0) is now segmented out, called with n_min = 0 and flagged `het_desert`
({{val:v5.exact_mb_tumour_only_p95_s2_0}} exact, {{val:v5.desert_mb_tumour_only_p95_s2_0}}
flagged); deletion and amplified LOH were and are found. At purity 0.5 and 0.7 the tumour
still carries enough minor-allele reads for het calls (the simulator's het-calling threshold
is 15% minor-allele fraction, the same bound the caller assumes), so LOH is called from the
ordinary likelihood. With a matched normal, the few Mb of LOH that overlap a simulated
germline ROH are reported total-only with flag `roh` (correct total, no allele split),
which is why "exact" falls just short of the total there.

The cost of the tumour-only rule: germline ROH outside LOH is reported as 2+0 with
`het_desert`, on average {{val:v5.to_roh_minor0_mb_per_genome}} Mb per 400 Mb genome (by
purity: {{val:v5.to_roh_minor0_mb_per_genome_by_purity}}); the simulator places 1% of each
genome in ROH, and real genomes can carry far more (consanguinity, some populations). With
a matched normal the same regions are reported total-only (`roh`), which is correct.

## 8. V6 robustness and V7 segmentation penalty

![V6]({{fig:v6_robustness.png}})

{{table:v6_table}}

Reading: no condition cost sensitivity on these 20 Mb events (all 18/18). On the clonal
genomes, switch errors x10 and depth waves x3 each produced one false subclonal segment
(a 0.4 Mb segment at a chromosome end and a 1.8 Mb balanced depth-only call; the larger
waves x5 produced none, so this is chance at this sample size, not a dose response). In the
event genomes all fits are now correct ({{val:v6.fit_ok_all}} over all V6 genomes); in run 4
switch errors x10 and depth 10x each cost one wrong fit and left 116 and 154 Mb of false
subclonal sequence, now {{val:v6.switch_x10.event_fp_mb}} and {{val:v6.depth10.event_fp_mb}} Mb. Fixed-pattern
noise, extra per-bin depth noise and a 2% tag error (the caller assumes 0.5%) were benign.
With 3 + 3 genomes per condition these are coarse checks only.

V7, `seg_penalty` (same simulated data at each value):

{{table:v7_table}}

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
(largest: {{val:v8.true_frac_homdel_max}}), well below the 2% acceptance cap
(`Config.max_homdel_frac`), so that cap is not what is tested. A 1+0 arm carries subclonal
deletions of the last copy (1+0 to 0+0) of 1 and 3 Mb at CCF 0.3 and 0.6. Grid: purity
{0.3, 0.6, 0.9} x {tumour-only, matched normal 30x} x 4 replicates, 30x tumour
({{val:v8.n_genomes}} genomes). Cells of up to 500 kb hold 12 deletions per background,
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

![V8]({{fig:v8_homdel.png}})

Found as 0 copies, by size (purity and mode pooled; k/n deletions):

{{table:v8_zero_by_size}}

Defaults, by background, purity and mode:

{{table:v8_default_by_condition}}

Summary per segmentation:

{{table:v8_variants}}

Subclonal deletions of the last copy:

{{table:v8_subclonal}}

Overall found as 0 copies: defaults {{val:v8.zero_default}}; true edges supplied
{{val:v8.zero_breakpoints}}; BAF-decides {{val:v8.zero_baf_decides}}, of which on the 1+1
background {{val:v8.zero_baf_decides_1_1}}.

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
  deletions; isolated false 0-copy calls: {{val:v8.isolated_false_homdel_default}} in
  {{val:v8.n_genomes}} genomes. All fits were correct ({{val:v8.fit_ok_default}}).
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
