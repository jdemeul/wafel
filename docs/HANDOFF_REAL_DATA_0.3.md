# Handoff: testing wafel 0.3.0rc1 on real data (round 2)

Written 24 December 2026 for the agents on the cluster. Repository:
https://github.com/jdemeul/wafel, branch `dev-0.3`. Owner: Jonas Demeulemeester.
Round 1 is `docs/HANDOFF_REAL_DATA.md` (the plan) and `validation/real/` (what was run).

## 1. The job in one paragraph

Round 1 showed that wafel 0.2.0 fits purity and ploidy of matched samples and finds
planted subclones, but calls 336 and 627 Mb of clonal genome subclonal, gives intervals
that cover 70% and underestimates fractions in 2+0 and 2+1. wafel 0.3.0rc1 was written
against those findings (`docs/VALIDATION_0.3.md`). It has been tested on simulations and
on the count tables of the two undiluted lines, nothing else. Your job is to decide on
real data it has not seen whether 0.3.0rc1 is better than 0.2.0, which of three open
defaults stay, and whether it can be released. You are testing the tool, not defending
it. The gates and decision rules are fixed in this document before any run.

Done means: a report (section 13) with one table per gate, the four decision rules
read off, every deviation from this plan logged, and a short list of decisions for Jonas.

## 2. What counts as evidence

| Material | Used while 0.3.0rc1 was built | Role now |
|---|---|---|
| Count tables of undiluted COLO829 and HG008, tumour and normal | Yes: diagnosed in detail, and every new default was checked on them | Regression only. Not evidence |
| Stage 2 dilutions, stage 3 mixtures, read-vote counts | The count tables no. The summary figures of the report yes: the changes were aimed at them | Test, with that caveat |
| Tumour-only counts | No, and nothing was changed for tumour-only | Regression test |
| A line that is neither COLO829 nor HG008 | No | Test. The only material that is unseen in every sense |

So a pass on the round 1 mixtures shows that the changes do what they were built for on
those two lines. Only the independent line (E7) shows that they carry over.

## 3. Rules

Rules 1 to 8 of `docs/HANDOFF_REAL_DATA.md`, section 2, hold unchanged: patient data stays
on the lab's systems, the repository is public, unpublished work stays out, no tuning on
the test, bugs are fixed with a test and behaviour is not changed quietly, manual steps
are logged, compute goes through the scheduler after a yes, and the report says it as it
is. Added for this round:

9. **One frozen commit.** Record the commit of `dev-0.3` you test at the top of `LOG.md`
   before the first run. Every gate is read on that commit. A bug fix goes on your branch
   as its own commit with a test; rerun whatever it touches and report both.
10. **Scoring is frozen before fitting.** The script that scores an experiment is
    committed before the first 0.3.0rc1 fit of that experiment. For stages 2 and 3 that is
    `validation/real/workflow/bin/score.py` as it stands.
11. **Whoever scores does not choose.** The referee (section 11) builds the gate tables
    and takes no part in choosing samples, windows, seeds or settings.
12. **New samples are test data.** Run the defaults first and write down the result
    before looking at any variant on a new sample.
13. **Gates are not moved.** A gate that turns out to be badly defined is reported as
    such, with the number it gives as written and the number under the definition you
    propose.

## 4. Ask Jonas before you start

In one message. Do not guess any of them.

- Are the count tables of the round 1 mixtures still on disk (stage 2, stage 3 with the
  BAM's tags, stage 3 with the read vote, tumour-only)? Most mixed BAMs were deleted.
- Which independent pair for E7? Proposed: HCC1395 and HCC1395-BL, PacBio Revio, public
  (section 15). Is LRSomatic output for it on disk, or may you download and run it?
- Core-hour budget for the round, and per experiment if he wants.
- Is the replication-timing track of the report (ENCODE, mean of 15 lines) still on disk?
- E8 to E11 are optional: which of them, if any?
- Lab cohorts (E11): only on his word, as before.

## 5. Read first

| File | Why |
|---|---|
| `docs/VALIDATION_0.3.md` | What changed, what it did on simulations and on the two undiluted lines, which gates failed |
| `validation/real/REPORT.md`, your own | The baseline of every gate below |
| `README.md`: "Systematic error", settings table, Limitations | The new settings and what to expect of them |
| `docs/dev/PLAN_0.3.md` | The reasoning behind each change, with the dated amendments, when a result needs explaining |
| `CHANGELOG.md` | The list of changes by version |

## 6. Set-up and check of the installation

```bash
git clone https://github.com/jdemeul/wafel && cd wafel
git switch -c real-data-0.3 origin/dev-0.3        # then write `git rev-parse HEAD` into LOG.md
python -m venv .venv && . .venv/bin/activate       # Python 3.10 or later
pip install -e '.[dev]'
python -m pytest -q -m "not slow"                  # must pass
wafel simulate --genome mini --purity 0.6 --n-subclonal 2 --ccfs 0.3 --seed 2 --prefix sim --outdir sim/
wafel fit --bins sim/sim.bins.tsv.gz --hap sim/sim.hap.tsv.gz --genome mini --prefix sim --outdir sim/ --no-plots
python - <<'EOF'
import json, csv
r = json.load(open("sim/sim.run.json"))
calls = [x["call"] for x in csv.DictReader(open("sim/sim.segments.tsv"), delimiter="\t")]
print(r["wafel_version"], round(r["purity"], 3), round(r["ploidy"], 2), r["n_segments"],
      calls.count("subclonal"), round(r["noise"]["sigma_wave"], 4), len(r["warnings"]))
EOF
```

The last line must be `0.3.0rc1 0.6 2.37 33 3 0.0134 0`. Set the commit in
`validation/real/workflow/environment.yml` to the frozen one.

Three things differ from round 1 and will bite if missed:

- `wafel count --tag-mode auto` now uses wafel's read vote whenever a phased VCF is given.
  The stored round 1 counts used the BAM's tags. Ask for `--tag-mode tags` or
  `--tag-mode vcf` by name in every count of this round (workflow: `--tag_mode`).
- Variant `v020` reproduces 0.2.0 only on counts made with `--tag-mode tags`.
- `wafel fit` takes about 1.4 times as long as 0.2.0 on the undiluted tables (63 and 78 s
  against 44 and 61 s, one core, not on your nodes).

## 7. Variants

Settings are in `validation/real/config/0.3/`, the list for the workflow in
`validation/real/workflow/assets/variants_0.3.csv`.

| Variant | Setting | Question |
|---|---|---|
| `default` | none | What a user gets |
| `v020` | all new settings at their 0.2.0 value | Is the comparison with 0.2.0 clean (G0)? It is also the 0.2.0 arm on new material |
| `no_refit` | `covariate_refit: false` | Does megabase GC within segments help or harm (DR1)? |
| `no_allowance` | `systematic_allowance: false`, `robust_pieces: false` | What do the allowances buy, and what do they cost at f = 0.1? |
| `switch` | `switch_rate: 0.15` | Do fractions and intervals improve with the switch model (DR2)? |
| `tiebreak_any` | `parsimony_tiebreak: "any"` | What does the narrower tie-break change on real fits? |
| `no_breakpoints` | no `--breakpoints` | As in round 1 |
| `fixed`, `switch_fixed` | `--purity` and `--ploidy` given | Fraction error without the fit's own error (G5) |
| `timing` | `default` with `--covariates TIMING.tsv` | Does a timing track lower the depth wave (G7)? |

## 8. Gates

Right fit: purity within 0.05 and ploidy within 0.2 of the truth, as in round 1. The
column "0.2.0" is recomputed from `validation/real/results/` (default settings, BAM tags).

### 8.1 Round 1 material (seed 1)

| Gate | Condition | 0.2.0 |
|---|---|---|
| G0 | Variant `v020` reproduces the stored 0.2.0 purity, ploidy and subclonal megabases | by construction |
| G1 | Right fits with `default`: undiluted 2 of 2; dilutions at 30x at least 11 of 12; stage 3 mixtures at least as many as 0.2.0 | 2 of 2; 11 of 12; 32 of 38 |
| G2 | Stage 3, fits right in both versions: megabases called subclonal on clonal truth outside the planted events at most half of 0.2.0 on average | 336 Mb, mean of its 32 right fits |
| G3 | Stage 3, right fits: planted events at f of 0.2 or more found, as a count, at least 95% of 0.2.0; f = 0.1 reported, not gated | 133 of 134; 27 of 40 |
| G4 | Stage 3, right fits: the interval covers the planted fraction in at least 85% | 107 of 152 (70%) |
| G5 | Stage 3, purity and ploidy given: mean error of the fraction in 2+0 and 2+1 at most half of 0.2.0 in size | -0.036 (51 events), -0.038 (53) |
| G6 | Controls of stage 3: no planted-chromosome event called subclonal where none was planted | 0 of 40 |
| G7 | `timing` against `default`, HG008 fits: `sigma_wave` (noise record of `run.json`) at least 20% lower and no right fit lost | not run |

How to read them:

- **G0.** Same purity and ploidy to 0.001 and subclonal megabases to 1 Mb, for every
  stored matched default fit (2 undiluted, 26 of stage 2, 38 of stage 3). One exception
  is expected and allowed: two solutions whose distances agree to six significant digits
  now always go to the lower ploidy, where 0.2.0 took whichever came first. List every
  such fit with both solutions. Any other difference: stop and report, because every
  comparison below depends on G0. On the two undiluted lines `v020` gave the 0.2.0 segment
  tables exactly.
- **G1, dilutions.** Scored as in the report, with the normal reads that the mixture
  does not use (`TNu` in `stage2_scores.tsv`, 11 of 12). Report the fits with the fixed
  normal of stage 3 beside them (`TNf`, 13 of 14 with the two undiluted lines at 30x).
- **G1, stage 3.** The 38 are 6 controls, 30 mixtures of the grid and the 2 with a third
  of the genome at f = 0.5 (0.2.0: 6, 26 and 0 right).
- **G2.** Column `sub_mb_outside_x` of `stage3_fits.tsv`, mean over the mixtures that
  are right in both versions; the 0.2.0 figure is recomputed on that set. (The earlier,
  short version of this handoff quoted 339 Mb, the mean over another subset.)
- **G5.** Variant `fixed`, set X, events with a fraction estimate.
- **G7.** Over the HG008 tables of E1: the median of `sigma_wave` with the track divided
  by `sigma_wave` without is 0.8 or less, and no fit that is right with `default` is
  wrong with `timing`.
- **Seeds.** G1 to G7 are read on the round 1 mixtures (seed 1). With the replicates of
  E3 each gate is also given pooled over seeds, as a second reading.

### 8.2 New in this round

| Gate | Condition | Reference |
|---|---|---|
| G8 | Small planted events (E4), fits right in both versions: events of 5 Mb or more at f of 0.2 or more found by `default`, as a count, at least 95% of `v020` on the same tables. 2 Mb and f = 0.1 reported, not gated | Simulated, purity given, f of 0.2 or more: 0.3.0rc1 finds 169, 224, 247 and 252 of 256 at 2, 5, 10 and 20 Mb; 0.2.0 182, 232, 251 and 254 |
| G9 | Tumour-only (E6), stored counts: no fit that 0.2.0 has right is wrong with `default`, per tag source | 0.2.0 right: BAM tags 2 of 4, read vote 3 of 4 |
| G1' to G6' | G1 to G6 on the independent line (E7), with `v020` on tables counted with `--tag-mode tags` as the 0.2.0 column | none yet |

## 9. Experiments

Fits are cheap, mixing and counting are not. Measured in round 1: stage 3 with the BAM's
tags, 38 mixtures and 190 fits, 21.8 core hours; the same mixtures rebuilt and counted with
the read vote, 152 fits, 16.0 core hours; one count of a tumour at about 41x, 169 s on 8
workers and 2.9 GB. Before each experiment give Jonas the number of jobs and core hours
(rule 7).

| | Experiment | Needs | Gates |
|---|---|---|---|
| E0 | `v020` reproduces 0.2.0 | stored counts | G0 |
| E1 | Stages 1 to 3 again, all variants | stored counts | G1 to G6 |
| E2 | The same with the read vote | stored vote counts | DR3 |
| E3 | Replicate draws and a second set of chromosomes | new mixtures | G1 to G6 pooled |
| E4 | Small planted events | counts of E1 and E3 | G8 |
| E5 | Replication timing as a covariate | timing track | G7 |
| E6 | Tumour-only regression | stored counts | G9 |
| E7 | An independent line | new data | G1' to G6' |
| E8 | HG008 clones and passages (optional) | public short reads | none |
| E9 | Other callers on the mixtures (optional) | BAMs of E3 | none |
| E10 | Container, LRSomatic module, cost (optional) | one sample | none |
| E11 | A patient cohort (only on Jonas's word; `docs/HANDOFF_COHORT.md`) | local data | signals, no gates |

### E0. `v020` reproduces 0.2.0

`wafel fit` with `v020` on the count tables of every stored matched default fit (66).
Compare with the stored rows as G0 says. Nothing else starts before G0 is read.

### E1. Stages 1 to 3 again

The same 66 count tables with `default`, `no_refit`, `no_allowance`, `switch`,
`tiebreak_any` and `no_breakpoints` (396 fits), and the 38 stage 3 tables with `fixed`
and `switch_fixed` (76 fits). Score with the frozen `score.py`. Report per variant: G1
to G6; every fit whose verdict changed between 0.2.0 and `default`, in either direction,
with the rank of the truth and the flags; for the two undiluted lines the megabases
still called subclonal by class of `benchmarks/realcounts/d1_targets.tsv` (`depth_only`,
`towards_half`, `other`); for every `default` run the noise record (`sigma_wave`, both
legs, `flip_frac_est`) and the covariate slopes of `run.json`.

Two readings I ask for by name, because the simulations point at them:

- Events at f = 0.1 and purity 0.4. An event in under about 12% of all cells that 0.2.0
  found on depth alone is now called only when the haplotypes show it. Give found and
  missed by state, with `no_allowance` beside `default`.
- The four grid mixtures that 0.2.0 got wrong, all at 20x, and the two with a third of
  the genome at f = 0.5. The tie-break was narrowed for cases like HG008 at purity 0.7.
  Say for each whether it is now right, and with which variant.

### E2. The read vote

The stage 3 count tables made with wafel's own tags (round 1: `vote_fits.tsv`, 34 of 38
right with 0.2.0) with `default`, `no_refit`, `switch` and `fixed`. Paired with E1 by
mixture this is the test of the new behaviour of `--tag-mode auto` (DR3). If E3 rebuilds
the dilutions, count them with the vote as well.

### E3. Replicate draws and a second set of chromosomes

Round 1 had one draw per mixture and events on five chromosomes only.

- **Seeds.** The stage 3 grid and its controls with seeds 2 and 3 (`--seed`; the fixed
  normal changes with the seed, as it should). Count each mixed BAM twice, with
  `--tag-mode tags` and `--tag-mode vcf`. Variants `default`, `v020` (tags only),
  `no_refit`, `switch`, `fixed`.
- **A second set X2 per line**, seed 1, same grid: chromosomes that are not in X, that
  cover 5 to 15% of the genome and hold one-step states (2+1, 1+0, 2+0, 2+2). The referee
  picks them from the truth tables before any fit and logs why. Only the X2 mixtures and
  their counts are new; the base mixtures are those of round 1.
- **Report** the gates pooled over seeds and sets, and how many fits change their
  verdict between seeds under the same variant. That number is the noise against which
  "one fit lost" has to be read.

### E4. Small planted events

Round 1 tested events of 7 to 115 Mb. This plants events of 2 to 20 Mb, with no new
mixing: in the count tables, the rows of a window are taken from the mixture at fraction
f and all other rows from the mixture without subclones.

- **Windows.** 2, 5, 10 and 20 Mb, one of each per mixture, inside truth segments with a
  one-step state, at least 5 Mb from any truth breakpoint and 10 Mb from each other, on
  the chromosomes of X and X2. Three sets of positions per line, drawn by a script with a
  fixed seed from the truth tables. Commit the script and the window list before the
  first fit.
- **Splice.** `workflow/bin/splice.py` replaces whole chromosomes. Extend it to regions
  (rows of `bins` and `hap` whose bin lies in the window; both tables have one row per
  10 kb bin, `hap` per bin and phase set). Check: same number of `bins` rows, rows
  outside the windows identical to the base, and with the windows set to whole
  chromosomes the output of the old script.
- **Grid.** Purity 0.4 and 0.7; f = 0.1, 0.2, 0.3, 0.5; COLO829 at 30x, HG008 at 20x;
  three window sets: 48 spliced mixtures, 192 planted events. Variants `default`, `v020`,
  `no_allowance`, `no_refit`, `fixed`.
- **Know before you read it:** the window edges are not in the SV file, unlike the
  events of stage 3, whose edges are the tumour's own breakpoints. Segmentation has to
  find them from the counts. That is the harder and, for a subclone, the more realistic
  case.
- **Report** found, exact states, interval covers f and fraction error by size, f and
  state, for `default` and `v020` side by side, and G8.

### E5. Replication timing

Make the track a table `chrom start end timing` (tab-separated, header, any bin size;
wafel maps it to its bins by overlap) and pass it with `--covariates`. The `FIT` process
of the workflow does not take a covariate file yet: add a parameter for the file and read
the column `covariates` of `variants_0.3.csv`. Log it as a workflow change and check on
one mixture that the other variants give identical output. Run `timing` on every HG008
and COLO829 table of E1. Report G7, the fitted slope with its SE, `sigma_wave` with and
without, and the megabases of class `depth_only` still called in the undiluted lines.
Expected from round 1: an effect in HG008, little in COLO829.

### E6. Tumour-only regression

Nothing was changed for tumour-only, so nothing should move. `default` and `v020` on
the stored tumour-only counts (COLO829 undiluted, 0.7 and 0.4; HG008 undiluted; BAM tags
and read vote). Report purity, ploidy, megabases called subclonal on clonal truth and
G9. Expect the 0.4 mixture to stay wrong.

### E7. An independent line

Proposed: HCC1395 with HCC1395-BL, the pair that round 1 planned before HG008 replaced
it. Truth: the SEQC2 copy-number call set (section 15). Write down the file, build and
version used as truth before the first fit.

1. LRSomatic as for the other lines; count tumour and normal with `--tag-mode tags` and
   with `--tag-mode vcf`.
2. Stage 0 table of round 1 for the undiluted pair, `default` only. Write it down
   (rule 12).
3. Dilutions at 0.7, 0.4 and 0.2, and a stage 3 grid as in round 1 (f = 0.1, 0.2, 0.3,
   0.5, 0.7; purity 0.4 and 0.7; 30x if the normal has the reads, else 20x), X chosen by
   the referee as in E3.
4. Variants `default` on vote counts, `v020` on tags counts, then `no_refit`, `switch`,
   `fixed` on vote counts.
5. Report G1' to G6' and the subclonal calls of the undiluted pair with size, states,
   fraction and whether they rest on depth only. The SEQC2 authors describe subclones in
   this line, so a call there is not automatically false.

A second, independent sequencing run of COLO829 would add a different test: which
undiluted subclonal calls return with the same states and fraction in other reads.
PacBio's page lists a further tumour-normal set on newer chemistry; check which line it
is. Worth it if the budget allows; no gate.

### E8 to E11, optional

- **E8. HG008 clones and passages.** GIAB holds short reads of eight single-cell clones
  and bulk passages of HG008-T. Where wafel still calls a subclonal segment in HG008
  (138 segments, 642 Mb with 0.3.0rc1 on the undiluted tables), do the clones differ in
  depth there? Report only; it would say which of the remaining calls are real.
- **E9. Other callers.** ASCAT, Wakhan and SAVANA on the mixed BAMs of E3 before they are
  deleted: right fits on the same mixtures.
- **E10. Container and module.** Build `containers/Dockerfile`, run the module of
  `nextflow/` inside LRSomatic on one line with `wafel run`, compare with the command
  line, and record wall time and peak memory of `count` and `fit` at 30x. Tell the
  LRSomatic maintainers about the unphased modcall file of round 1 if nobody has.
- **E11. A patient cohort.** Written out as its own handoff, `docs/HANDOFF_COHORT.md`:
  only on Jonas's word, everything stays where the cohort is held, the agent works
  blind, and only aggregate tables made by `validation/cohort/cohort.py` leave, after a
  check and a reading by a lab member.

## 10. Decision rules

Read on all mixtures of E1 to E4 and E7 pooled, since each compares two settings on the
same count tables. "Megabases" is the measure of G2.

| Rule | Decision | Condition |
|---|---|---|
| DR1 | `covariate_refit` stays on | Right fits with `default` at least those with `no_refit` minus 1, and megabases not more. Otherwise off by default |
| DR2 | `switch_rate` 0.15 becomes the default | Right fits at least `default` minus 1, megabases at most 110% of `default`, and either interval coverage up by 5 points or the size of the mean fraction error in 2+0 and 2+1 halved. Otherwise it stays off |
| DR3 | `--tag-mode auto` keeps the read vote | On mixtures counted both ways: right fits with the vote at least those with BAM tags minus 1, and megabases not more. Otherwise `auto` goes back to the BAM's tags |
| DR4 | Release 0.3.0 | G0 to G6 hold with the configuration that DR1 to DR3 give, and G1' to G4' hold on at least one independent line |

Give each rule's numbers also per line. If a rule goes one way in one line and the other
way in another, say so and recommend nothing: that is a decision for Jonas.

Background to DR1: on simulated genomes with megabase GC, the refit lost 2 of 34 right
fits in the holdout set (both fitted at three times the ploidy, flag
`alt_lower_ploidy_subclonal_x3`). It is on in the release candidate because depth in
HG008 follows megabase GC within segments (r = 0.48). Background to DR2 and DR3: your own
report, decisions 5 and 7.

## 11. Who does what

| Role | Does | Does not |
|---|---|---|
| Lead | Questions to Jonas, budget, `LOG.md`, the frozen commit, the report | Score |
| Runner A | E0, E1, E2, E5, E6: everything from stored counts | Choose windows or chromosomes |
| Runner B | E3, E4, E7: new mixtures, splices, the new line | Score |
| Referee | Chooses X2 and the windows from the truth tables; freezes the scoring scripts; builds every gate table; reruns one fit in ten from the count tables and confirms identical output | Run or choose settings |

Runners write fits to their own directories and hand over paths. Give every agent this
document, section 2 of `docs/HANDOFF_REAL_DATA.md` and its role.

## 12. Order and stop points

1. Questions to Jonas (section 4). Set-up. Freeze the commit.
2. E0. **Stop** if G0 fails.
3. E1, E2, E6 from stored counts. Send Jonas the G1 to G6 table and DR1 to DR3 as they
   stand on round 1 material alone.
4. E5 when the track is at hand. E4 on X, which needs no new mixing.
5. **Ask for the budget** of E3 and E7 with job and core-hour numbers. Then E3, E4 on X2,
   E7.
6. Report. E8 to E11 only where Jonas said yes.

If the stored counts are gone, rebuild them with seed 1 and `--tag-mode tags`, and read
G0 on the rebuilt tables before anything else.

## 13. What to hand back

On the branch `real-data-0.3`, pushed only after Jonas has seen what would go out:

```
validation/real_0.3/
  REPORT.md       # ten lines first: what held, what broke, DR1 to DR4; then one section per experiment
  LOG.md          # frozen commit, tool versions, every manual step and every deviation from this plan
  results/        # small tables: one row per fit (variant, tag mode, seed, set) and per event; cell lines only
  windows/        # E4: the script, its seed and the window lists
  figures/
validation/real/workflow/   # changes to the workflow, each in its own commit
```

`REPORT.md` gives for each gate the counts for every variant with denominators, and for
each decision rule the numbers and the outcome as written above. Close with decisions
for Jonas: each with the evidence and your recommendation. Report failures first.

## 14. What I expect, so that you can prove it wrong

From the simulations and the two undiluted lines (`docs/VALIDATION_0.3.md`):

- G2 passes by a wide margin; megabases called subclonal fall by more than half.
- G4 passes; coverage was 96% on simulated genomes built to fail like the real ones.
- G3 passes at f of 0.2 or more and loses events at f = 0.1, mostly at purity 0.4
  (simulated: 22 to 16 of 48).
- G5 is the least certain. The fraction estimate assumes label errors of the size
  measured in the two undiluted lines. Where labels are cleaner it runs high: +0.0155 on
  simulated genomes with few label errors.
- `switch` called slightly more unsupported megabases than `default` on the undiluted
  lines (3.0 against 0.8 of 183 Mb, 10.6 against 6.9 of 192 Mb) and failed its simulated
  gate. Its strength, if any, is the fractions in mixtures.
- `timing` lowers the wave in HG008 and does little in COLO829.
- Tumour-only is unchanged, so still wrong at purity 0.4.

What this round cannot show: all material is cell lines; mixtures for different f share
reads; a planted event is a mixture with normal reads, so every subclone has 1+1 as its
other state; and the truth profiles are themselves calls.

## 15. Reference

**Outputs and options** as in `docs/HANDOFF_REAL_DATA.md`, section 11. New in 0.3.0rc1:
`--covariates FILE` (`wafel fit`, `wafel run`); the noise record of `run.json` holds
`sigma_wave`, `sigma_wave_lag`, `sigma_wave_seg` and `flip_frac_est`; fitted covariates
are under `normalisation.covariates`; segment flag `one_phase_set`; warnings for
ambiguity flags and for a raw `kappa` under 1.

**Public data and truth sets.** Check each link and the build of each file before use.

- PacBio tumour-normal data sets, with COLO829 and HCC1395 on Revio:
  https://www.pacb.com/connect/datasets
- HCC1395 copy-number call set: Genome Biology 2024, doi:10.1186/s13059-024-03294-8.
  SEQC2 reference samples and data: Fang et al., Nat Biotechnol 2021,
  doi:10.1038/s41587-021-00993-6; Zhao et al., Sci Data 2021,
  doi:10.1038/s41597-021-01077-5
- HG008: Sci Data 2025, doi:10.1038/s41597-025-05438-2; bulk passages and single-cell
  clones under `giab/data_somatic/HG008/` on the GIAB FTP site
- COLO829 truth set: Valle-Inclan et al., Cell Genomics 2022,
  doi:10.1016/j.xgen.2022.100139

Take purity, ploidy and profiles from these sources, not from memory, and not from this
document.
