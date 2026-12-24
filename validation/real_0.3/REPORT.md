# wafel 0.3.0rc1 on real data, round 2: interim report

Commit 64e41a9. Stored count tables of round 1 only (COLO829, HG008). E3 (replicates, second chromosomes) and E7 (independent line) have not been run, so the decision rules are provisional.

- **Not met: G1, G5, G7, G8.** Met: G0, G2, G3, G4, G6, G9.
- **G1:** 10 of 12 dilutions right, 11 asked. HG008 at purity 0.9 is now fitted at twice the ploidy (flagged, truth at rank 2). Stage 3: 33 of 38 (0.2.0: 32).
- **G5:** mean fraction error in 2+1 -0.0226, at most 0.0192 asked. 2+0 meets it (-0.0052).
- **G7:** the timing track lowers `sigma_wave` in HG008 by 4% (20% asked).
- **G8:** 54 small events found where the 0.2.0 settings find 59 (57 asked).
- **What improved:** clonal genome called subclonal 336 to 97 Mb per mixture; intervals cover the fraction in 132 of 138 (0.2.0: 107 of 152).
- **What it costs:** planted events in 10% of cells found: 12 of 40 (0.2.0: 27).
- **DR1:** `covariate_refit` stays on. **DR2:** `switch_rate` stays off. **DR3:** `auto` goes back to the BAM's tags, on few fits. **DR4:** no release of this commit: G1 and G5 are read on this material and fail.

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

## Decision rules, provisional

| Rule | Right fits | Mb, fits right in both | COLO829 Mb | HG008 Mb | As written |
|---|---|---|---|---|---|
| DR1 default / no_refit (E1, E2, E4) | 138 / 135 of 152 | 111.6 / 124.3 | 70.8 / 77.1 | 166.3 / 187.6 | stays on |
| DR2 default / switch (E1, E2) | 93 / 96 of 104 | 107.3 / 127.1 (118%) | 71.9 / 91.0 | 170.7 / 191.6 | stays off |
| DR3 tags / vote (stage 3) | 33 / 35 of 38 | 99.2 / 116.3 | 64.8 / 73.2 | 168.1 / 202.6 | back to tags |

The lines agree in every rule. DR3 rests on a few fits: the vote has more megabases in 15 of 33 pairs, the median difference is -0.2 Mb, and over all 38 fits instead of those right in both the order turns (tags 170.3, vote 139.9). The vote also brings the 2+1 error of G5 to -0.0100. DR1 turns on E2 alone (113.3 / 104.8 Mb).

## Readings asked for by name

- **f = 0.1, purity 0.4** (found, 0.2.0 / default / no_allowance): COLO829 2+0 2 / 2 / 2 of 4; 2+1 4 / 0 / 4 of 6; 2+2 4 / 0 / 3 of 4; HG008 1+0 0 / 0 / 2 of 4; 2+0 0 / 0 / 2 of 2. At 0.7 the loss is in 2+1 (4 / 0 / 5 of 6) and 2+2 (4 / 1 / 4 of 4): the states where the haplotypes say little or nothing.
- **Six wrong stage 3 fits of 0.2.0:** HG008 0.7 f 0.7 is right with `default`. COLO829 0.4 at 20x: f 0.7 is right with `switch`, `tiebreak_any` and the vote, f 0.3 with `switch` and the vote. HG008 0.7 f 0.5 and both mixtures with a third of the genome stay wrong with every variant.
- **Warning flags** (66 matched fits). 0.2.0: 8 of 8 wrong, 15 of 58 right fits flagged; default: 4 of 8 wrong, 11 of 58 right fits flagged. A wrong fit without a warning is more frequent than in 0.2.0.
- **Undiluted lines, false calls of 0.2.0 still called:** `results/undiluted_classes.tsv`; the figures of `docs/VALIDATION_0.3.md` are reproduced.
- **Tumour-only (E6)** was expected not to move. Fits right or wrong are the same, but the allowances cut the clonal genome called subclonal in all 8 fits (for example HG008 undiluted, BAM tags, 820 to 228 Mb). COLO829 at 0.4 stays wrong.

## Limits

- E4: two of 24 windows (HG008, chr9 46.9 and chr17 21.1 Mb) lie in centromeric sequence with 0 and 29% usable bins: 12 of the 81 events cannot be found by any version. The script read only the truth table. Without them G8 is 54 against 59 of 69, still not met. Two of the five lost events are one window at the chr9 centromere covered to 49.5% where 50% counts as found.
- E4: the event is clonal around the window, so the edges are easiest to find at low f, the reverse of a real subclone on 1+1. The handoff calls this the harder case; at low f it is not.
- E4: v020 fits 40 of 48 mixtures right, default 45. G8 counts only mixtures right in both, which leaves one COLO829 mixture at purity 0.4 with f of 0.2 or more.
- The 38 stage 3 mixtures share 6 sets of base reads, so the megabase means rest on far fewer than 32 independent values.
- G1 with the fixed normal (TNf) is 13 of 14 in both versions; the lost fit is one draw of reads. E3 would say how often a fit flips between draws.
- G2 per line: ratio 0.19 in COLO829, 0.53 in HG008.

## Checks

95 of 946 fits rerun at random: all identical. A separate agent, which had not seen these numbers, wrote its own scoring: same verdict for every gate and rule, and no difference from `score.py` in 1,078 fits. 0 of 946 fits failed.

## For Jonas

1. Do not release this commit. Evidence: G1 and G5.
2. Run E3 next: it measures how often one fit flips by chance, and DR3 and G1 hang on that.
3. Keep HCC1395 unseen until a candidate passes on this material. It is the only independent line, and it can be used as a first look once.
4. Look at the lost warning flags before the next candidate.
