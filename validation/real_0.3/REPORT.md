# wafel 0.3.0rc1 on real data, round 2

Commit 64e41a9. COLO829 and HG008: the stored count tables of round 1, and E3 (two new draws of the stage 3 mixtures and a second set of chromosomes). E7 (independent line) has not been run.

- **Not met: G1, G5, G7, G8.** Met: G0, G2, G3, G4, G6, G9.
- **G1:** 10 of 12 dilutions right, 11 asked. HG008 at purity 0.9 is now fitted at twice the ploidy (flagged, truth at rank 2). Stage 3: 33 of 38 (0.2.0: 32).
- **G5:** mean fraction error in 2+1 -0.0226, at most 0.0192 asked. 2+0 meets it (-0.0052).
- **G7:** the timing track lowers `sigma_wave` in HG008 by 4% (20% asked).
- **G8:** 54 small events found where the 0.2.0 settings find 59 (57 asked). On the second chromosome set 79 against 83, met by a fraction of one event (78.85 asked); both sets together 133 against 142, not met (134.9 asked).
- **What improved:** clonal genome called subclonal 336 to 97 Mb per mixture; intervals cover the fraction in 132 of 138 (0.2.0: 107 of 152).
- **What it costs:** planted events in 10% of cells found: 12 of 40 (0.2.0: 27).
- **E3:** pooled over seeds and sets, default is right in 130 of 144 stage 3 mixtures (0.2.0: 126), and G1 (stage 3 part) to G6 are met, G5 only because errors of opposite sign cancel. Between three draws 2 of 38 mixtures change verdict with default, 6 of 38 with the 0.2.0 settings.
- **DR1 and DR3: no recommendation as written.** With E3 the two lines disagree. Decided by Jonas: the refit stays on, and the BAM's tags are used for now. **DR2:** `switch_rate` stays off, in both lines. **DR4:** no release of this commit: G1 and G5 fail on seed 1.

## Gates, seed 1

| Gate | 0.2.0 | default | Asked | |
|---|---|---|---|---|
| G0 | | 66 of 66 identical | all | met |
| G1 undiluted / dilutions / stage 3 | 2 of 2 / 11 of 12 / 32 of 38 | 2 of 2 / 10 of 12 / 33 of 38 | 2 / 11 / 32 | **not met** |
| G2, Mb, 32 fits right in both | 336.0 | 96.6 | 168 | met |
| G3, f of 0.2 or more | 133 of 134 | 138 of 140 | 127 | met |
| G4 | 107 of 152 | 132 of 138 | 85% | met |
| G5, 2+0 / 2+1 | -0.0357 (51) / -0.0384 (53) | -0.0052 (40) / -0.0226 (46) | 0.0178 / 0.0192 | **not met** |
| G6 | 0 of 40 | 0 of 40 | 0 | met |
| G7, HG008 | | median ratio 0.959, no right fit lost | 0.8 | **not met** |
| G8, 38 mixtures right in both | 59 of 81 | 54 of 81 | 57 | **not met** |
| G9, BAM tags / vote | 2 of 4 / 3 of 4 | 2 of 4 / 3 of 4 | none lost | met |

All variants: `results/gates_e1.tsv`.

## E3: gates per draw and pooled

Stage 3 mixtures, BAM tags, default against the 0.2.0 settings. Seed 1 is the primary reading.

| | seed 1 | seed 2 | seed 3 | X2 | all | COLO829 | HG008 |
|---|---|---|---|---|---|---|---|
| G1, right fits, default | 33 of 38 | 35 of 38 | 35 of 38 | 27 of 30 | 130 of 144 | 89 of 98 | 41 of 46 |
| 0.2.0 | 32 | 35 | 32 | 27 | 126 | 87 | 39 |
| G2, Mb, default / 0.2.0 | 97 / 336 | 94 / 347 | 123 / 332 | 47 / 297 | 92 / 330 | 63 / 340 | **156 / 307** |
| G3, f of 0.2 or more, default | 138 of 140 | 148 of 154 | 151 of 154 | 141 of 146 | 578 of 594 | 404 of 412 | 174 of 182 |
| 0.2.0 | 133 of 134 | 154 of 154 | 138 of 141 | 145 of 146 | 570 of 575 | 401 of 405 | 169 of 170 |
| f of 0.1, default / 0.2.0 | 12 / 27 of 40 | 15 / 28 of 40 | 19 / 24 of 40 | 9 / 20 of 32 | 55 / 99 of 152 | 36 / 77 of 108 | 19 / 22 of 44 |
| G4, default | 132 of 138 | 129 of 146 | 135 of 151 | 115 of 121 | 511 of 556 | 362 of 383 | 149 of 173 |
| G5, 2+0 | -0.0052 | -0.0055 | +0.0004 | +0.0060 | -0.0005 | -0.0062 | +0.0149 |
| G5, 2+1 | **-0.0226** | +0.0056 | -0.0138 | **+0.0619** | -0.0046 | -0.0102 | **+0.0619** |
| G6 | 0 of 40 | 0 of 40 | 0 of 40 | no controls | 0 of 120 | 0 of 84 | 0 of 36 |

Bold: not met.

- **G5** pooled is met because COLO829 is slightly low and HG008 high in 2+1. The HG008 value rests on 12 events, all on chr20 of X2, which is also called subclonal in some controls (below). Without it the pooled 2+1 error is -0.0102 (141). 0.2.0 has no fits with purity given on the new material, so the limits are those from round 1.
- **G2** in HG008 is just over half of 0.2.0 (ratio 0.51).
- G6 for the 0.2.0 settings, pooled: 6 of 120.
- With the read vote, pooled: 128 of 144 right, G6 not met (2 of 120, both HG008 chr9 at 22.9 Mb).

### X2 holds chromosomes that are called subclonal without planting

X2 was picked from the truth tables, without looking at calls. Two of its chromosomes are not clean:

- **COLO829 chr18** (truth 2+1 from 20.7 to 80.3 Mb): called a mixture of 2+1 (57 to 65%) and 2+0 in all 16 new control fits, at both purities, both depths and both tag sources. It makes up most of the megabases left in COLO829 on seeds 1 to 3 (64.7 of 78.8 Mb, by the referee). This is a known subclone, not a false call. The round 1 report already named it: 1p, 10p and 18 show the same states at the same fraction, and Velazquez-Villarreal et al. 2020 (doi:10.1038/s42003-020-1044-8) describe a derivative chromosome joining these three that is absent from 12% of their single cells; here about 40% lack it. The new draws show the same split on 1p (2+1 in 60 to 68%). The truth table leaves 1p and that part of 10p blank but lists 18 as clonal 2+1, so G2 counts it against every version.

On Jonas's decision chr18 from 9.9 Mb is now blank in the truth (`make_truth.py`), and everything was scored again. The tables above are those of the old truth; no verdict changes with the new one.

| G2, Mb, default / 0.2.0 settings | n | Old truth | chr18 out |
|---|---|---|---|
| Seed 1 | 32 | 96.6 / 336.0 (0.29) | 52.2 / 291.7 (0.18) |
| All | 126 | 91.8 / 329.7 (0.28) | 56.9 / 294.8 (0.19) |
| COLO829 | 87 | 63.1 / 339.9 (0.19) | 12.6 / 289.3 (0.04) |
| HG008 | 39 | 155.9 / 307.1 (0.51) | the same |

  G3 pooled is then 563 of 579 (0.2.0: 555 of 560), as X2 loses its events on chr18. Tables: `results/*_without_chr18.tsv`.
- **HG008 chr20:** parts called subclonal in some controls.
- So an event "found" on these two is weak evidence, and the low G2 megabases of X2 come partly from chr18 not being counted there. Without every X2 event that is ever called in a control, default finds 89 of 89 with f of 0.2 or more, 0.2.0 also 89 of 89 (referee).

### Fits that change verdict between draws

38 mixtures, three draws each, same settings.

| Tags | Variant | Right, seeds 1 / 2 / 3 | Right in all | Wrong in all | Changes |
|---|---|---|---|---|---|
| BAM | default | 33 / 35 / 35 | 33 | 3 | **2** |
| BAM | 0.2.0 settings | 32 / 35 / 32 | 29 | 3 | **6** |
| BAM | no_refit | 32 / 35 / 32 | 29 | 3 | 6 |
| BAM | switch | 35 / 34 / 31 | 30 | 3 | 5 |
| vote | default | 35 / 32 / 33 | 29 | 2 | 7 |
| vote | no_refit | 35 / 36 / 33 | 33 | 2 | 3 |
| vote | switch | 34 / 33 / 33 | 32 | 3 | 3 |

- The number right moves by 1 to 4 of 38 from draw to draw. A difference of one or two fits between versions on one draw says nothing.
- That covers the stage 3 part of G1. The two lost dilutions were not redrawn, so whether they are chance is still open.
- Three mixtures are wrong in every draw with default: HG008 0.7 with f 0.5 (twice the ploidy) and both with a third of the genome. HG008 0.7 with f 0.5 is wrong on X2 too. That is a property of the method, not of the draw.

## Decision rules

Pooled as the handoff asks, over all mixtures of E1 to E4 (`results/rules_pooled.tsv`).

| Rule | | Right fits | Right in one only | Mb, fits right in both | As written |
|---|---|---|---|---|---|
| DR1 default / no_refit | COLO829 | 215 / 210 of 234 | 9 / 4 | 63.9 / 67.2 | on |
| | HG008 | 113 / 116 of 130 | 3 / 6 | 157.2 / 171.4 | off |
| | both | 328 / 326 of 364 | 12 / 10 | 96.4 / 103.4 | **lines disagree: none** |
| DR2 default / switch | COLO829 | 193 / 189 of 210 | 8 / 4 | 64.0 / 79.4 | off |
| | HG008 | 90 / 93 of 106 | 2 / 5 | 156.3 / 192.5 | off |
| | both | 283 / 282 of 316 | 10 / 9 | 93.8 / 115.9 | **stays off** |
| DR3 tags / vote | COLO829 | 89 / 91 of 98 | 2 / 4 | 63.1 / 62.1 | vote |
| | HG008 | 41 / 37 of 46 | 4 / 0 | 152.9 / 162.6 | tags |
| | both | 130 / 128 of 144 | 6 / 4 | 89.9 / 92.1 | **lines disagree: none** |

- DR1 in HG008 misses by two fits (113, 115 needed), DR3 in HG008 by three (37, 40 needed). The fits are not independent: one draw of base reads is shared by up to 6 mixtures, and DR1 and DR2 count most mixtures twice, once per tag source.
- DR2 fails on megabases (124% pooled, 110% allowed) and interval coverage falls (0.896 to 0.871), so it does not depend on single fits.

### Can the data choose the tag source?

Asked by Jonas after DR3. Six rules that use no truth were committed before their results were seen (`scripts/tag_choice.py`); each picks one source per mixture, the vote when equal. 144 mixtures; the two sources differ in outcome in 10.

| Rule: take the source with | Takes the BAM's tags | Right of 144 | Right of the 10 that differ | COLO829 / HG008 | Mb |
|---|---|---|---|---|---|
| always tags | 144 | 130 | 6 | 89 / 41 | 54.4 |
| always vote | 0 | 128 | 4 | 91 / 37 | 56.7 |
| fewer flipped pieces (expected to work) | 118 | 131 | 7 | 91 / 40 | 54.1 |
| lower phi_b | 0 | 128 | 4 | 91 / 37 | 56.7 |
| more tagged reads | 144 | 130 | 6 | 89 / 41 | 54.4 |
| lower distance of the first solution | 37 | 130 | 6 | 93 / 37 | 49.1 |
| **fewer warning flags** | 15 | **133** | **9** | 93 / 40 | 54.3 |
| less of the genome subclonal | 71 | 131 | 7 | 93 / 38 | 45.0 |
| best possible | | 134 | 10 | 93 / 41 | 44.9 |

- **The tags themselves do not tell.** Flipped pieces differ in the third decimal at most; phi_b and tagged reads always point to the same source.
- **Agreement tells more than any choice.** Where both sources give the same solution (130 mixtures) the fit is right in 123. Where they differ (14), at least one is wrong in 13, and both in 3.
- **Not caught:** 7 mixtures are wrong with both sources and the two agree (5 in HG008, at twice the ploidy).
- **Limit:** the 10 mixtures come from 5 draws of base reads, and the best of six rules was picked on them. This is a proposal to test, not a result. Megabases here with chr18 out, over mixtures right with both.

## E4 on the second chromosome set

48 mixtures, 240 fits with the BAM's tags, truth without chr18. Every window has at least 90% usable bins. Mixtures right in both versions: 44.

| | default | 0.2.0 settings | no_allowance |
|---|---|---|---|
| Right fits | 46 of 48 | 46 of 48 | 46 of 48 |
| **G8**, 5 Mb or more, f of 0.2 or more | 79 of 96 | 83 of 96 | 83 of 96 |
| - COLO829 | 46 of 51 | 49 of 51 | 49 of 51 |
| - HG008 | 33 of 45 | 34 of 45 | 34 of 45 |
| - without windows called unplanted | 69 of 82 | 72 of 82 | 73 of 82 |
| 2 Mb, f of 0.2 or more | 12 of 32 | 14 of 32 | 14 of 32 |
| All sizes, f of 0.1, without windows called unplanted | 2 of 42 | 12 of 42 | 11 of 42 |
| Clonal genome called subclonal, Mb | 78.8 | 285.7 | 240.9 |
| Interval covers f | 68 of 78 | 70 of 93 | 68 of 93 |

- The three events lost in COLO829 are all 2+2 windows on chr3 at f of 0.2 or 0.3, a state where the haplotypes say little. The same state lost events at f of 0.1 on the first set.
- Four HG008 windows (chr1 from 8 to 18 Mb, chr19 from 12 to 24 Mb) are already called subclonal in a base mixture without planting, at one or both purities; an event found there is weak evidence.
- No 2+1 window was drawn, so this says nothing about 2+1.
- COLO829 has 0.6 Mb of clonal genome called subclonal here, HG008 164 Mb.

Tables: `results/gate_g8_X2.tsv`, `results/e4_X2_*.tsv`.

## Readings asked for by name

- **f = 0.1, purity 0.4** (found, 0.2.0 / default / no_allowance): COLO829 2+0 2 / 2 / 2 of 4; 2+1 4 / 0 / 4 of 6; 2+2 4 / 0 / 3 of 4; HG008 1+0 0 / 0 / 2 of 4; 2+0 0 / 0 / 2 of 2. At 0.7 the loss is in 2+1 (4 / 0 / 5 of 6) and 2+2 (4 / 1 / 4 of 4): the states where the haplotypes say little or nothing.
- **Six wrong stage 3 fits of 0.2.0:** HG008 0.7 f 0.7 is right with `default`. COLO829 0.4 at 20x: f 0.7 is right with `switch`, `tiebreak_any` and the vote, f 0.3 with `switch` and the vote. HG008 0.7 f 0.5 and both mixtures with a third of the genome stay wrong with every variant.
- **Warning flags** (66 matched fits, seed 1). 0.2.0: 8 of 8 wrong, 15 of 58 right fits flagged; default: 4 of 8 wrong, 11 of 58 right fits flagged. A wrong fit without a warning is more frequent than in 0.2.0. Stage 3 with E3 (144 mixtures): 17 of 18 wrong and 26 of 126 right fits flagged with 0.2.0, 10 of 14 and 21 of 130 with default.
- **Undiluted lines, false calls of 0.2.0 still called:** `results/undiluted_classes.tsv`; the figures of `docs/VALIDATION_0.3.md` are reproduced.
- **Tumour-only (E6)** was expected not to move. Fits right or wrong are the same, but the allowances cut the clonal genome called subclonal in all 8 fits (for example HG008 undiluted, BAM tags, 820 to 228 Mb). COLO829 at 0.4 stays wrong.

## Limits

- E4: two of 24 windows (HG008, chr9 46.9 and chr17 21.1 Mb) lie in centromeric sequence with 0 and 29% usable bins: 12 of the 81 events cannot be found by any version. The script read only the truth table. Without them G8 is 54 against 59 of 69, still not met. Two of the five lost events are one window at the chr9 centromere covered to 49.5% where 50% counts as found.
- E4: the event is clonal around the window, so the edges are easiest to find at low f, the reverse of a real subclone on 1+1. The handoff calls this the harder case; at low f it is not.
- E4: v020 fits 40 of 48 mixtures right, default 45. G8 counts only mixtures right in both, which leaves one COLO829 mixture at purity 0.4 with f of 0.2 or more.
- E3: X2 has one draw; G5 for 2+1 in HG008 rests on 12 events.
- The 38 stage 3 mixtures of one seed share 6 sets of base reads, so the megabase means rest on far fewer than 32 independent values.
- G1 with the fixed normal (TNf) is 13 of 14 in both versions; the dilutions have one draw of reads.
- G2 per line: ratio 0.19 in COLO829, 0.53 in HG008.

## Checks

95 of 946 fits rerun at random: all identical. A separate agent, which had not seen these numbers, wrote its own scoring: same verdict for every gate and rule, and no difference from `score.py` in 1,078 fits. 0 of 946 fits failed.

E3: 0 of 954 fits failed, 95 rerun at random and identical. E4 on X2: 0 of 240 fits failed, 24 rerun at random and identical; G8 recounted from the segment files with separate code, by the same agent as wrote the report: same counts. The separate agent recomputed the E3 gates, the flips and the pooled rules from the raw fits, again without sight of the scripts: same verdicts. It found one error, in the first version of `rules_pooled.py`: the megabases of DR1 left out E4 (92.8 / 96.3 instead of 96.4 / 103.4). Corrected; no verdict changed.

## For Jonas

1. Do not release this commit. Evidence: G1 (dilutions) and G5 on seed 1; the loss at f of 0.1 holds in every draw.
2. Decided by Jonas, 24 December 2026: COLO829 chr18 is left out of the clonal truth; `covariate_refit` stays on (DR1).
3. Decided by Jonas, 24 December 2026: the BAM's tags are the haplotype source for now (DR3). A choice per sample goes to the building agent as a suggestion (`SUGGESTIONS.md`).
4. Keep HCC1395 unseen until a candidate passes on this material. It is the only independent line, and it can be used as a first look once.
5. Look at the lost warning flags before the next candidate.
