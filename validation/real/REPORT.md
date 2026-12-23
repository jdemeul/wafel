# wafel on real HiFi data

Matched samples can be used for purity, ploidy and larger subclones at 30x; tumour-only samples at low purity cannot.

- **Held, matched:** purity and ploidy are right in both undiluted lines, in 11 of 12 dilutions at 30x (tumour fraction 0.9 to 0.2) and in 26 of 30 mixtures with planted subclones (10 of 10 at 30x, 16 of 20 at 20x).
- **Held, subclones:** in those 26, 133 of 134 planted events present in 20% of the tumour cells or more are found, all of 7 Mb or more.
- **Broke, tumour-only:** COLO829 is fitted at purity 0.81 instead of 1, and at 0.74 and ploidy 5.0 at a tumour fraction of 0.4. No tested het filter, panel or phasing repairs the second.
- **Broke, false subclones:** 336 of 2,090 Mb (COLO829) and up to 627 of 2,500 Mb (HG008) of clonal truth is called subclonal, matched and undiluted.
- **Broke, intervals:** the 95% intervals cover the planted fraction in 107 of 152 calls (70%).
- **Recommended:** keep all defaults for now; use matched normals and 30x; check the listed solutions when a fit is flagged; test a replication-timing correction, wafel's read vote and a narrower ranking rule on new samples.

wafel 0.2.0, commit 827e594 (somatic-aware phasing: 5e77a4e; phase switches, read vote and ranking rule: b527b40). Stages 0 to 3 on COLO829 and HG008. Stage 4 (lab cohorts) and stage 5 (container, LRSomatic module) were not run.
HG008 replaces HCC1395, which the plan named. Commit ids in `results/` carry a `g` in front, because `827e594` alone is read as a number.

## Answers to the questions of the plan

| Question | Answer |
|---|---|
| Do false subclonal calls stay rare on real depth? | No. Of the false calls in the undiluted matched runs, 34 of 324 Mb (COLO829) and 200 of 628 Mb (HG008) rest on depth only; the rest on haplotype fractions. In HG008 the depth-only calls follow replication timing in 15 of 15 testable cases. A correction is worth testing before such calls are trusted; it would not touch the larger, haplotype-based part. |
| Is 3% the right minimum depth deviation? | Not tested with another value. It is too small for HG008, where median depth runs from -3.9% to +3.0% between the extreme timing fifths. In COLO829 the relation with timing is weak. |
| When the first solution is wrong, where is the right one, and which flag is set? | Matched, default settings, 50 mixtures: 7 wrong. The right solution is at rank 2, 3, 3, 4 and 8, and not listed twice. All 7 carry `ambiguous` (3), `mostly_subclonal` (5) or `alt_lower_ploidy_subclonal` (1); so do 11 of the 43 right fits. |
| Do the purity restarts earn their place? | Yes, matched. Right fits with and without: 26 and 14 of 30 mixtures with subclones, 11 and 9 of 12 dilutions. They moved one tumour-only fit further from the truth (stage 1). |
| How does wafel compare with ASCAT, Wakhan and SAVANA? | Undiluted, matched. COLO829: wafel, ASCAT and Wakhan have the right purity and ploidy, SAVANA not. HG008: wafel has the ploidy of the GIAB draft; SAVANA too, at purity 0.94; ASCAT and Wakhan report twice the ploidy, a known ambiguity there. The three were not run on the mixtures. |
| What does counting cost? | COLO829 tumour at about 41x: 169 s with 8 workers, 2.9 GB peak. |

## Bugs found and changes made

| What | Commit | Pushed |
|---|---|---|
| `count` stopped on the string tags `HP:Z:1-1` and `2-1` written by LongPhase-S and LongPhase-TO. Fixed, with a regression test | 5e77a4e | no |
| New setting `switch_rate`, off by default; off gives identical output on the fit compared. Failed its gate, see "Phase switches in wafel" | b527b40 | no |

Not fixed, no effect on calls: one extreme segment makes the tumour-only lattice plot unreadable (stage 0); a raw `kappa` below 1 is clipped without a warning (stage 2).

## Stage 0: first contact, COLO829 (GRCh38, about 41x tumour, 43x normal)

**Tumour-only fails: purity 0.81 for a pure cell line, 62% of the genome called subclonal.**
**Matched gives purity 0.99 and ploidy 3.05, with 29% of the genome called subclonal.**

| Quantity | Simulated | Report if | Tumour-only | Matched |
|---|---|---|---|---|
| Tagged fraction | about 0.95 | < 0.8 | 0.816 | 0.826 |
| Phase-set piece N50 | 0.4 Mb | < 150 kb | 470 kb | 600 kb |
| `kappa` | 1.05 to 1.15 | > 1.5 | 1.48 | 1.14 |
| `phi_b` | 1.0 | > 1.2 | **5.44** | 1.19 |
| Tagged molecules in overlapping phase sets | none | > 1% | 0.006% | 0% |
| `het_desert` / `roh` segments | few, long | many short | **22, median 0.57 Mb** | 7, median 0.94 Mb |
| Warnings | none | any | none | none |
| Purity / ploidy | | | 0.81 / 3.08 | 0.99 / 3.05 |
| Flags of rank 1 | | | purity_restart; ambiguous; mostly_subclonal | none |
| Count: wall time (8 workers), peak memory | | | 165 s, 2.8 GB | 169 s, 2.9 GB |

Same BAMs, purity / ploidy: ASCAT 1.00 / 3.12 matched and 0.56 / 4.14 tumour-only; Wakhan 0.99 / 3.01
matched (rank 1); SAVANA 0.69 / 2.15 matched and 0.68 / 1.70 tumour-only.

### Failures

1. **Tumour-only LOH is not recognised as a het desert.** The rule needs under 20% of molecules tagged. In
   269 Mb of clonal 2+0 (matched fit) 61% are tagged, because the tumour VCF still has 1.1 phased hets per
   10 kb bin there (8.3 in 2+1 regions). Example, chr5:20-30 Mb: 1,151 phased PASS het SNVs with a median
   allele fraction of 0.96, that is, homozygous sites genotyped as het. That these sites also cause the high
   `phi_b` and the low purity is likely but not tested.
2. **Short false subclonal calls in LOH, matched run.** 176 of the 211 subclonal segments are under 3 Mb
   (86 Mb together). In seven LOH regions checked, 110 are called; 76 overlap a phase set that mixes both haplotypes. Such sets are
   273 of 1,349 (12% of tagged molecules) and mostly switch cleanly once, which the model assumes, but more
   often than segmentation absorbs. The overlap expected by chance was not computed.
3. **Tumour-only sex is inferred XX; the matched normal gives XY.**
4. Cosmetic: one segment at a depth ratio of 164 stretches the tumour-only lattice plot until it is unreadable.

### Subclonal calls that look real (matched)

1p, 10p and 18 are three separate calls with the same states (2+1 and 2+0) and the same fraction: 41%, 43%
and 41% of cells lack one copy. Velazquez-Villarreal et al. 2020 (doi:10.1038/s42003-020-1044-8) describe a
derivative chromosome joining exactly these three, absent from 160 of 1,373 single cells (12%). chr8 is called
2+2 in about 52% of cells and 2+1 in the rest; they found four copies in 603 of 1,373 (44%). Fractions can differ between stocks.

### Plots

In `figures/`, as `COLO829_TN_default.*` (matched) and `COLO829_TO_default.*` (tumour-only).

- **Profile.** Matched: flat depth levels, no waves obvious by eye; haplotype fractions tight outside LOH.
  Tumour-only: the same depth levels, but LOH regions sit at b of about 0.9 instead of 1.
- **Lattice.** Matched: large segments on lattice points or on lines between neighbours; a cloud of small
  segments at b 0.8 to 1 above 2+0 and 3+0. Tumour-only: unreadable (failure 4).
- **Sunrise.** Matched: one clear minimum at purity 1, ploidy 3. Tumour-only: two shallow valleys, at ploidy 3 and 1.5.

### Not done

Replication timing was not tested, only looked at by eye. No variant other than `default` was run.

## Stage 1: cell lines with known answers (COLO829, HG008)

**Tumour-only: COLO829 purity is wrong with the defaults (0.81). Matched: purity and ploidy are right in both lines,
at rank 1, but 627 of the 2,500 Mb scored in HG008 is called subclonal where the GIAB draft says clonal.**

Both lines are scored as purity 1.

"Clonal correct": share of the clonal truth called clonal with the right total. "Main state correct": the same
if the subclonal label is ignored. HG008 is scored against GIAB V0.6 (mean 1.50 copies), COLO829 against the
Illumina profile of Valle-Inclan et al. (mean 3.13 copies).

| Line, mode | Caller | Purity | Ploidy | Clonal correct | Main state correct | Subclonal on clonal truth |
|---|---|---|---|---|---|---|
| COLO829 matched | wafel default | 0.99 | 3.05 | 0.83 | 0.99 | 336 Mb |
| | wafel conservative | 0.99 | 3.05 | 0.86 | 1.00 | 281 Mb |
| | ASCAT / Wakhan / SAVANA | 1.00 / 0.99 / 0.69 | 3.12 / 3.01 / 2.15 | 1.00 / 0.94 / 0.00 | same | clonal only |
| COLO829 tumour-only | wafel default | **0.81** | 3.08 | 0.39 | 0.92 | 1,233 Mb |
| | wafel no_restarts | 0.91 | 3.03 | 0.33 | 0.95 | 1,381 Mb |
| | wafel vcftag (control) | 0.98 | 3.03 | 0.65 | 0.96 | 711 Mb |
| | wafel hetaf | 0.95 | 3.03 | 0.63 | 0.98 | 750 Mb |
| | ASCAT / Wakhan / SAVANA | 0.56 / 0.61 / 0.68 | 4.14 / 1.73 / 1.70 | 0.28 / 0.00 / 0.00 | same | clonal only |
| HG008 matched | wafel default | 1.00 | 1.49 | 0.70 | 0.94 | 627 Mb |
| | wafel conservative | 1.00 | 1.49 | 0.71 | 0.95 | 607 Mb |
| | ASCAT / Wakhan / SAVANA | 1.00 / 0.99 / 0.94 | **3.04 / 2.89** / 1.50 | 0.00 / 0.01 / 0.93 | same | clonal only |
| HG008 tumour-only | wafel default | 0.96 | 1.48 | 0.62 | 0.93 | 820 Mb |
| | wafel vcftag (control) | 0.99 | 1.49 | 0.72 | 0.94 | 573 Mb |
| | wafel hetaf | 0.945 | 1.52 | 0.61 | 0.94 | 843 Mb |
| | ASCAT / Wakhan / SAVANA | 0.95 / 0.99 / 0.94 | 2.99 / 2.84 / 4.88 | 0.00 / 0.05 / 0.00 | same | clonal only |

All variants, and major/minor scores, are in `results/stage1_scores.tsv`. ASCAT and Wakhan score 1.00 on major/minor
for COLO829 by construction: the reference there is where those two agree. GIAB reports a genome-doubled
subpopulation in HG008, so the doubled solutions of ASCAT and Wakhan are the known ambiguity, not a gross error.

### Failures

1. **Subclonal calls on clonal truth, matched.** By Mb (calls with a majority allele state in the truth):

   | Evidence for the call | COLO829 (324 Mb) | HG008 (628 Mb) |
   |---|---|---|
   | Depth-only (balanced or unphased), up to 15% of cells | 32 | 193 |
   | Depth-only, above 15% | 2 | 7 |
   | Haplotype fraction within 0.02 of the clonal state | 164 | 167 |
   | Haplotype fraction further off | 126 | 260 |

   - Depth-only, HG008: replication timing is the likely cause of the low-fraction calls. All 15 testable calls (at least 3 Mb,
     7 chromosomes) deviate in the direction of timing (ENCODE, mean of 15 cell lines); among segments called clonal
     it is 114 of 161. 14 of the 15 go the same way in the lab's ONT run, so the depth shift repeats. A small real
     subclone would repeat too. Example: chr14:31.3-60.1 Mb, GIAB 1+1, called with 5.8% at 0+0. Median depth runs
     from -3.9% to +3.0% between the extreme timing quintiles. In COLO829 the relation is weak (Spearman -0.15;
     HG008 0.46).
   - Haplotype-supported, HG008: timing does not explain a shifted haplotype fraction. Some of these may be real
     subclones that the draft benchmark does not list, for example chrX:95-156 Mb, 22 to 25% of cells with 1+0, b = 0.56.
     So 627 Mb is an upper bound for false calls.
2. **Tumour-only LOH is missed as a desert** (0.5% of COLO829 LOH and 1.1% of HG008 LOH flagged). `hetaf` raises
   this to 81% and 62%, and COLO829 `phi_b` falls from 5.4 to 1.4. But the control `vcftag` alone already repairs
   the purity (0.98), so in COLO829 the filter is not needed for that; why the BAM's own tags do worse is not known. In HG008 `hetaf` is not better
   than the control, and its purity (0.945) and that of `conservative` (0.938) miss the 0.05 tolerance. Tumour-only still calls 575 to 850 Mb of clonal truth subclonal in either variant.
3. **The purity restart harmed the only fit it changed:** COLO829 tumour-only, 0.91 without and 0.81 with. Both are wrong. In the
   other three default runs it changed nothing.
4. **Over-segmentation.** 933 (COLO829) and 1,325 (HG008) boundaries in the matched default; 6% and 10% lie within
   1 Mb of a published SV breakend, close to what random placement gives (at most 5% and 10%). The published
   breakends (translocations, or 50 kb and longer) are found within 10 kb in 51% and 67%, and within 1 Mb in 76% and 81%.
   Without the SV file the 10 kb figures drop to 31% and 59%.
5. The `conservative` rule removes about 40% of the subclonal calls (211 to 128; 466 to 285) but only 16% and 3%
   of the false megabases.

### Subclonal calls that hold up

- **HG008:** all four subclonal CNVs that GIAB lists are called subclonal over at least 99% of their length. Mean copies, GIAB
  against wafel: 1q 1.73 / 1.80 and 2q 1.51 / 1.49 agree; 10 (1.24 / 1.47) and Xp (1.51 / 1.29) differ by 0.2.
- **COLO829:** the published Illumina profile, a different run, is also between integers on 1p, 8, 9q, 10p, 13
  and 16p (wafel / Illumina: 1p 2.6 / 2.8, chr8 3.5 / 3.4, chr13 3.35 / 3.20). In the lab's ONT run 1p, 10p and 18
  sit at 2.0 and chr8 at 3.0 (scaled to chr2 = 3 copies): that stock appears to lack the 1p/10p/18 derivative altogether, as one of the
  published single-cell groups does. The two COLO829 runs are therefore not replicates of each other.

### Not done

- The haplotype-supported calls were not reviewed one by one. All default subclonal calls are in `results/stage1_subclonal_calls.tsv`.
- The scripts for the comparison with the other callers, the boundaries and replication timing are not in this folder. Those for stages 2 and 3 are, in `workflow/`.
- The variant labelled `hetaf` has not been run with the BAM's own tags, so filter and tags are not fully separated.

## Stage 2: dilution with the matched normal (30x)

**Tumour-only fails at a cell fraction of 0.4: COLO829 is fitted at purity 0.74 and ploidy 5.03, with no ambiguity flag and the true solution
not listed. Matched, 11 of 12 mixtures are right with the defaults; COLO829 at 0.2 is not (0.41 / 1.65).**

Right: purity within 0.05 of the mixed fraction and ploidy within 0.2 of 3.13 (COLO829) or 1.50 (HG008). The matched normal is made of
the normal reads that are not in the mixture. "False subclonal": Mb called subclonal where the truth is clonal, of 2,090 (COLO829)
and 2,500 Mb (HG008). One mixture per fraction, so no error bars. Defaults:

| Fraction | COLO829 purity / ploidy | Main state correct | False subclonal | HG008 purity / ploidy | Main state correct | False subclonal |
|---|---|---|---|---|---|---|
| 0.9 | 0.88 / 3.05 | 1.00 | 288 Mb | 0.89 / 1.48 | 0.95 | 530 Mb |
| 0.7 | 0.67 / 3.05 | 1.00 | 317 Mb | 0.68 / 1.51 | 0.95 | 658 Mb |
| 0.5 | 0.47 / 3.07 | 1.00 | 291 Mb | 0.49 / 1.49 | 0.95 | 200 Mb |
| 0.4 | 0.39 / 3.07 | 1.00 | 342 Mb | 0.39 / 1.49 | 0.95 | 219 Mb |
| 0.3 | 0.31 / 3.14 | 1.00 | **1,131 Mb** | 0.29 / 1.49 | 0.95 | 193 Mb |
| 0.2 | **0.41 / 1.65** | 0.02 | 1,534 Mb | 0.19 / 1.50 | 0.94 | 25 Mb |

Purity is linear in the fraction as long as the fit is right: slope 0.96 (COLO829, 0.9 to 0.3) and 0.99 (HG008), at most 0.015 and 0.007 off the line.

First fraction, going down, at which each property breaks (matched):

| | Purity and ploidy | Integer profile | Flags at the break |
|---|---|---|---|
| COLO829 default, no_breakpoints | 0.2 | 0.2 | purity_restart; mostly_subclonal |
| COLO829 conservative | 0.2 | 0.2 | purity_restart; not_accepted |
| COLO829 no_restarts | 0.4 (right again at 0.3) | 0.4 | div2; preferred_over_x2; ambiguous; mostly_subclonal |
| HG008 default, no_breakpoints | none | none | |
| HG008 conservative | 0.9 only: 0.80 / 2.97, doubled | 0.9 only | ambiguous (true solution at rank 2) |
| HG008 no_restarts | 0.3 only: ploidy 1.73 | none | mostly_subclonal |

Tumour-only, COLO829, own calling and phasing at each fraction:

| Variant | 0.7: purity / ploidy | False subclonal | 0.4: purity / ploidy | Flags at 0.4 |
|---|---|---|---|---|
| default | 0.72 / 3.12 | 1,088 Mb | **0.74 / 5.03** | purity_restart |
| conservative | **0.82** / 3.11 | 1,371 Mb | **0.75 / 5.02** | purity_restart |
| no_restarts | **0.82** / 3.10 | 1,305 Mb | **0.84 / 5.02** | none |
| no_breakpoints | 0.72 / 3.12 | 1,089 Mb | **0.79 / 5.03** | purity_restart |
| vcftag | 0.75 / 3.10 | 950 Mb | **0.84 / 5.04** | purity_restart |
| hetaf | **0.645** / 3.11 | 1,341 Mb | **0.74 / 5.18** | relaxed_zero; mostly_subclonal |

### Failures

1. **Tumour-only at 0.4 has two causes, and removing one is not enough.** Same tumour reads, exchanging one input at a time:

   | Hets | Normal's depth used | 0.7: purity / ploidy | 0.4: purity / ploidy |
   |---|---|---|---|
   | from the normal | yes | 0.67 / 3.05 | 0.39 / 3.07 |
   | from the normal | no | 0.68 / 3.10 | **0.66 / 5.12** |
   | tumour-only | yes | **0.78** / 3.11 | **0.70 / 5.02** |
   | tumour-only | no | 0.72 / 3.12 | **0.74 / 5.03** |
   | tumour-only, hetaf | yes | not run | 0.39 / 3.08 |
   | tumour-only, hetaf | no | **0.645** / 3.11 | **0.74 / 5.18** |

   Without the normal, depth inside one true state scatters over 0.13 (5 to 95%) at 0.4, against 0.16 for one copy; with the normal it
   is 0.03. The medians per state are where they should be. Part of the scatter follows GC and replication timing: after wafel's GC
   correction, bins in the highest GC fifth are still 3.6% low and in the lowest 2.1% high. In 1 Mb windows GC explains 46% of the
   variance, timing 25%, both 50% (held out by chromosome).
2. **COLO829 at 0.2, matched.** The nearest listed solution to the truth is 0.24 / 3.37, at rank 2 and not accepted. With the full normal (40x instead of 19x) the
   fit is right (0.20 / 3.10), but that normal shares reads with the mixture (point 4), so depth and sharing are not separated.
3. **`mostly_subclonal` does not tell right from wrong.** It is on the wrong COLO829 fit at 0.2 and on the right ones at 0.3 (matched) and 0.7 (tumour-only),
   and absent from the wrong default tumour-only fit at 0.4. Over all 50 matched mixtures of stages 2 and 3 it does separate: 5 of 7 wrong and 2 of 43 right default fits carry it.
4. **The full normal is not a fair control in a dilution.** It shares reads with the mixture, so noise cancels: the raw `kappa` falls to 0.45 (COLO829) and
   0.22 (HG008) at 0.2, against 1.06 to 1.20 with the unused reads. wafel clips it to 1 without a warning. Default fits with the full
   normal: 6 of 6 right in COLO829, 5 of 6 in HG008 (0.7 is doubled, 0.52 / 2.97, truth at rank 2). A real sample cannot have this problem.
5. **`conservative` is not safer.** Matched it is right in 10 of 12 against 11 for the default, with the full normal in 8 of 12 against 11.

### Purity restarts

| | Fits | Changed by restarts | Wrong to right | Right to wrong |
|---|---|---|---|---|
| Stage 1 | 4 | 1 | 0 | 0 (further from the truth) |
| Stage 2 matched, unused normal | 12 | 7 | 2 | 0 |
| Stage 2 matched, full normal | 12 | 3 | 0 | 0 |
| Stage 2 tumour-only | 2 | 2 | 1 | 0 |

Where restarts changed a fit that was right without them, false subclonal calls fell, for example HG008 at 0.4 from 1,922 to 219 Mb. The one exception is
HG008 at 0.5 with the full normal, where nothing else changed.

### Panel of normals (`--pon`), tumour-only

**A one-donor panel does not rescue the default tumour-only fit at 0.4 (0.71 / 5.07). It gives the right purity and ploidy there only with hets from the matched normal.**

The panel is the other line's normal (HG008 for COLO829, COLO829 for HG008), as depth per valid base after wafel's own GC correction. Default settings.

| Line, fraction | Hets | No panel: purity / ploidy | False subclonal | Panel: purity / ploidy | False subclonal |
|---|---|---|---|---|---|
| COLO829 0.4 | tumour-only, BAM tags | **0.74 / 5.03** | 759 Mb | **0.71 / 5.07** | 364 Mb |
| | vcftag | **0.84 / 5.04** | 721 Mb | **0.74 / 5.08** | 320 Mb |
| | hetaf | **0.74 / 5.18** | 1,782 Mb | **0.55 / 1.64** (truth at rank 2) | 1,882 Mb |
| | from the matched normal | **0.66 / 5.12** | 1,630 Mb | 0.38 / 3.10 | 272 Mb |
| COLO829 0.7 | tumour-only, BAM tags | 0.72 / 3.12 | 1,088 Mb | 0.69 / 3.13 | 560 Mb |
| | vcftag | 0.75 / 3.10 | 950 Mb | 0.73 / 3.13 | 577 Mb |
| | hetaf | **0.645** / 3.11 | 1,341 Mb | 0.66 / 3.10 | 575 Mb |
| COLO829 undiluted | tumour-only, BAM tags | **0.81** / 3.08 | 1,233 Mb | **0.895** / 3.07 | 1,221 Mb |
| | vcftag | 0.98 / 3.03 | 711 Mb | 0.97 / 3.08 | 555 Mb |
| | hetaf | 0.95 / 3.03 | 750 Mb | 0.95 / 3.07 | 402 Mb |
| HG008 undiluted | tumour-only, BAM tags | 0.96 / 1.48 | 820 Mb | **0.950** / 1.49 | 756 Mb |
| | vcftag | 0.99 / 1.49 | 573 Mb | 0.99 / 1.50 | 566 Mb |
| | hetaf | **0.945** / 1.52 | 843 Mb | **0.90** / 1.55 | 912 Mb |

- At 0.7 the panel about halves the false subclonal calls. In HG008 it gains almost nothing, and with `hetaf` it is worse.
- HG008 with the BAM's tags moves from 0.960 to just under 0.950, so it misses the tolerance by a rounding error.
- **`kappa` rises from 1.28 to 1.48 without the panel to 2.0 to 2.5 with it.** One donor at 34 to 43x brings its own sampling noise. wafel counts the molecules of a matched
  normal in the error of the ratio, but not those of a panel, so this noise is read as overdispersion of the tumour.
- All rows, including hets from the normal at 0.7, are in `results/stage2_panel.tsv`.

### Het selection, tumour-only

**Neither gentler rule gives the right purity and ploidy at 0.4 with the one-donor panel, which was the target. `hetcount` has the truth at rank 2 there. Both rules also turn a right fit wrong elsewhere.**

Before the test, on chr3, chr5 and chr10: 4.7 to 6.7% of the tumour-only hets outside LOH are homozygous ALT in the matched normal. At 0.4 they move the major
haplotype share in 2+2 from 0.518 (hets from the normal) to 0.565. Two rules were fixed in the LOG before any fit: `af0595` (AF 0.05 to 0.95) and `hetcount` (both alleles
above a 0.5% error rate, binomial p < 0.001 each). Default settings, same phasing. 20 fits, 0 failed.

| Line, fraction | Hets | No panel: purity / ploidy | False subclonal | Panel: purity / ploidy | False subclonal | Matched normal's depth | False subclonal |
|---|---|---|---|---|---|---|---|
| COLO829 0.4 | af0595 | **0.70 / 5.05** | 998 Mb | **0.67 / 5.08** | 273 Mb | **0.66 / 5.02** | 165 Mb |
| | hetcount | **0.70 / 5.09** | 1,562 Mb | **0.55 / 1.64** (truth at rank 2) | 1,858 Mb | 0.39 / 3.08 | 393 Mb |
| COLO829 0.7 | af0595 | **0.81** / 3.13 | 1,349 Mb | 0.69 / 3.10 | 309 Mb | 0.69 / 3.06 | 320 Mb |
| | hetcount | 0.67 / 3.14 | 1,375 Mb | 0.70 / 3.08 | 639 Mb | 0.67 / 3.06 | 212 Mb |
| COLO829 undiluted | af0595 | **0.94** / 3.03 | 924 Mb | **0.92** / 3.08 | 732 Mb | not run | |
| | hetcount | 0.95 / 3.03 | 785 Mb | 0.95 / 3.08 | 507 Mb | not run | |
| HG008 undiluted | af0595 | 0.965 / 1.49 | 671 Mb | 0.96 / 1.49 | 607 Mb | not run | |
| | hetcount | **0.94** / 1.52 | 846 Mb | **0.87** / 1.58 | 944 Mb | not run | |

- **Right to wrong against the default hets:** `af0595` at 0.7 without the panel (0.72 to 0.81), `hetcount` in undiluted HG008 without the panel (0.96 to 0.94).
- **The remaining false hets still matter.** With `af0595` the share in 2+2 at 0.4 is 0.535, against 0.518 with the normal's hets, and ploidy stays at 5. `hetcount` reaches 0.519.
- **With `hetcount` or `hetaf` and the panel at 0.4, wafel's own plausibility rule decides.** The solution near the truth (0.43 / 3.18) has the better goodness of fit
  (89.9 against 80.1) but is demoted because only 3.4% of the genome is clonal with an odd copy number (`min_odd_frac` 5%). 71% of the genome is called subclonal in that
  solution, and subclonal segments do not count as odd. Measured over the clonal genome only it would be 11.7%, but at the same 5% cut that would also undo two right
  HG008 demotions (6.9% and 7.5%). A cut between those values would be fitted to this test.
- COLO829 is not an independent test: the rules were chosen after looking at three of its chromosomes. Rows are in `results/stage2_hets.tsv`.

### Limits

- One mixture per fraction. Fits near a tie (HG008 at 0.9 and 0.7) could come out differently in another draw.
- The depth control, the undiluted tumour at 30x with the full normal, is right: 0.99 / 3.05 and 1.00 / 1.49.
- The unused normal gets shallower as the tumour is diluted: 38x to 19x (COLO829), 30x to 9x (HG008).
- The SV file comes from the undiluted tumour, which favours wafel. `no_breakpoints` gives the same verdict at every fraction.
- Tumour-only calling left out ClairS-TO's Verdict step (see LOG). HG008 tumour-only was not run.
- The cross-over was added after seeing the failure. It covers one line and two fractions.
- LRSomatic v1.2.0 passes the unphased modcall file to `longphase haplotag`. Copied here; worth telling its maintainers.

## Stage 3: subclones with known fractions, matched

**With default settings purity and ploidy are wrong in 4 of 30 mixtures, all at 20x. With a third of the genome subclonal at f = 0.5 they are wrong in 2 of 2.**
**In the 26 right fits wafel finds 133 of 134 events at f = 0.2 or more and 27 of 40 at f = 0.1. Its 95% intervals cover the true fraction in 107 of 152 (70%), against 135 of 160 (84%) simulated.**

Design: on chr10, 17 and 20 (COLO829, 7 events, 227 Mb) or chr9 and 17 (HG008, 6 events, 220 Mb) a fraction f of the tumour cells carries the tumour state, the rest is 1+1. Purity 0.4 and
0.7; COLO829 at 30x and 20x, HG008 at 20x. One fixed normal per line that shares no reads with any mixture. With f = 1 the counts equal those without subclones, in both lines.
60x is not possible: at f = 0.1 COLO829 at purity 0.4 needs 116% of the normal's reads, HG008 188%.

Default settings, events pooled over the six combinations of line, depth and purity, fits with the right purity and ploidy only:

| f | Right fits | Found | Exact states | Interval covers f | Mean error | Simulated: right fits | Found | Exact | Covers |
|---|---|---|---|---|---|---|---|---|---|
| 0.1 | 6 of 6 | 27 of 40 | 25 | 21 of 25 | +0.005 | 48 of 48 | 29 of 48 | 28 | 16 of 28 |
| 0.2 | 6 of 6 | 39 of 40 | 37 | 27 of 37 | -0.014 | 40 of 48 | 40 of 40 | 40 | 35 of 40 |
| 0.3 | 5 of 6 | 33 of 33 | 33 | 21 of 33 | -0.018 | 44 of 48 | 44 of 44 | 44 | 44 of 44 |
| 0.5 | 5 of 6 | 34 of 34 | 30 | 20 of 30 | -0.013 | 0 of 48 | - | - | - |
| 0.7 | 4 of 6 | 27 of 27 | 27 | 18 of 27 | -0.012 | 48 of 48 | 48 of 48 | 48 | 40 of 48 |

Simulated: this repository's V3 benchmark, 30x, purity 0.4 and 0.7, 2+1, 1+0 and 2+0 events of 20 Mb or more, counted per event (right fits too). It has no 20x and no 2+2, and about a
third of each of its genomes is subclonal, against 7 to 9% here.

Purity and ploidy by variant (right fits):

| Variant | Controls | Grid | A third subclonal, f = 0.5 |
|---|---|---|---|
| default | 6 of 6 | 26 of 30 | 0 of 2 |
| conservative | 6 of 6 | 26 of 30 | 1 of 2 |
| no_breakpoints | 6 of 6 | 27 of 30 | 1 of 2 |
| no_restarts | 2 of 6 | 14 of 30 | 0 of 2 |

### Failures

1. **Wrong purity and ploidy at 20x.** HG008 at purity 0.7 is read as a doubled genome with f = 0.5 (0.51 / 3.13) and f = 0.7 (0.53 / 3.04), with 7% of the genome subclonal. COLO829 at purity 0.4 fails at
   f = 0.3 (0.30 / 4.64) and f = 0.7 (0.55 / 1.56). At 30x all 10 grid fits are right. HG008 was not run at 30x, so depth and line are not separated for it.
2. **The deliberate failure is reproduced, in the other direction.** COLO829 with a third of the genome at f = 0.5 is read at half its ploidy: 0.84 / 1.66 at purity 0.4 and 0.82 / 1.50 at 0.7. The truth is
   at rank 4 and 8. Both carry `ambiguous` and `mostly_subclonal`. With purity and ploidy given, all 28 events are found, 27 with the exact states.
3. **Fractions are too low where the call rests on haplotypes.** With purity and ploidy given the mean error is -0.036 in 2+0, -0.038 in 2+1 and -0.017 in 1+0, but -0.008 in 2+2, which only depth shows. It
   grows with f (-0.003 at 0.1, -0.041 at 0.7). In clonal LOH of the undiluted
   lines, cut in 500 kb pieces of one phase set, the minor haplotype should be near 0. Its median share is 0.3% (COLO829) and 0.2% (HG008), within wafel's assumed tag error of 0.5%, but 7 and 10% of the pieces
   exceed 10%, which raises the pooled share to 2.4 and 2.8%. That fits phase switches. Tested since, see "Phase switches in wafel": wafel cuts at most of these itself in undiluted LOH, but not in mixtures.
4. **False subclonal calls stay common outside the planted events.** In right fits 9 to 37% of the clonal genome outside X is called subclonal, about the same as without subclones (9 to 22%). On X itself none of
   the 40 events is called subclonal in the controls. A subclonal call on real data is therefore far from proof of a subclone, although planted ones are found.
5. **Giving the true purity does not help.** It fixes the ploidy, but false subclonal calls rise (COLO829 at 0.4, 30x: 300 to 720 Mb) and intervals cover f in 100 of 178. wafel's own estimate is 0.01 to 0.03 below
   the planned purity, which may be an error of the estimate or of the planned value.

### Limits

- The events are few and large (7 to 115 Mb, whole chromosomes). Nothing here tests small subclones.
- Mixtures for different f share reads, so the rows are not independent. One draw per mixture.
- COLO829 states are the published totals, with major and minor copies where ASCAT and Wakhan agree. HG008 states are from GIAB V0.6.
- All events have one-step states, so the `complex` flag was not tested.
- Rows are in `results/stage3_fits.tsv` and `results/stage3_events.tsv`.

## Somatic-aware phasing (LongPhase-S, LongPhase-TO, LongPhase on both BAMs)

**No tested phasing removes the phase switches in matched data, and LongPhase-TO does not rescue tumour-only at 0.4.**
**LongPhase-TO does repair the LOH regions, and corrects the undiluted tumour-only fit of COLO829. It also creates false LOH.**

Variants (wafel 5e77a4e, default settings): `lps` LongPhase-S 8a3539e; `lpto` LongPhase-TO v1.2.0; `joint` LongPhase 2.0.1 on normal and
tumour reads; controls `renorm` (LongPhase 2.0.1 on the normal reads only) and `lrsvcf` (LRSomatic's phased VCF). `joint`, `renorm` and `lrsvcf` use wafel's read vote.

Clonal LOH of the undiluted lines, 100 kb windows with 20 or more tagged molecules:

| Tags | Mixed windows, COLO829 / HG008 | Switches per 10 Mb, COLO829 / HG008 |
|---|---|---|
| Matched: LRSomatic | 4.8% / 6.9% | 1.3 / 1.5 |
| Matched: `lrsvcf` | 2.2% / 2.7% | 1.2 / 1.6 |
| Matched: `renorm` | 1.9% / 2.6% | 0.9 / 1.5 |
| Matched: `joint` | 1.5% / 2.1% | 1.0 / 1.5 |
| Matched: `lps` | 2.7% / 4.0% | 1.2 / 1.5 |
| Tumour-only: LRSomatic | 28.8% / 26.4% | 1.8 / 1.6 |
| Tumour-only: `lpto` | 1.6% / 0.7% | 0.5 / 0.2 |

Purity / ploidy, and share of the genome called clonal and correct. Bold: wrong (purity off by more than 0.05 or ploidy by more than 0.2).
Truth: COLO829 ploidy 3.05, HG008 1.48.

| Tags, depth reference | COLO829 undiluted | HG008 undiluted | COLO829 0.7 | COLO829 0.4 |
|---|---|---|---|---|
| LRSomatic, normal | 0.99 / 3.05, 83% | 1.00 / 1.49, 70% | 0.67 / 3.05, 85% | 0.39 / 3.07, 83% |
| `renorm`, normal | 1.00 / 3.05, 85% | 1.00 / 1.49, 69% | 0.69 / 3.06, 87% | 0.40 / 3.07, 83% |
| `joint`, normal | 1.00 / 3.05, 85% | 1.00 / 1.48, 71% | 0.69 / 3.05, 86% | 0.39 / 3.07, 88% |
| `lps`, normal | 1.00 / 3.05, 85% | 1.00 / 1.49, 68% | 0.68 / 3.06, 88% | 0.40 / 3.07, 82% |
| LRSomatic TO, none | **0.81 / 3.08**, 39% | 0.96 / 1.49, 62% | 0.72 / 3.12, 46% | **0.74 / 5.03**, 0% |
| `lpto`, none | 0.96 / 3.09, 64% | 0.98 / 1.50, 75% | **0.76 / 3.12**, 50% | **0.79 / 5.03**, 0% |
| LRSomatic TO, panel | **0.90 / 3.07**, 41% | 0.95 / 1.49 (on the limit), 65% | 0.69 / 3.13, 72% | **0.71 / 5.07**, 0% |
| `lpto`, panel | 0.96 / 3.14, 64% | 0.97 / 1.52, 64% | 0.74 / 3.13, 77% | **0.85 / 5.10**, 0% |
| `lpto`, normal | 0.96 / 3.09, 69% | 0.97 / 1.52, 67% | **0.81 / 3.12**, 53% | **0.74 / 5.04**, 0% |

### Failures

1. **`lpto` misses its target.** Wrong at 0.4 with the panel, and also with the matched normal's depth, so the missing depth reference is not the only cause.
   Without a panel it turns the right fit at 0.7 wrong (purity 0.76, limit 0.75).
2. **`lpto` creates false LOH in the undiluted lines:** about 5,000 segments (matched: 986 and 1,374). It phases sites as heterozygous that are homozygous in the
   normal: 3.0 to 4.5% of its phased SNVs (5 chromosomes, 4 BAMs), 86 to 91% of them with an allele fraction of 0.9 or more. In the false segments checked
   (short, b > 0.9; one chromosome per line) they are 87% and 85% of the phased SNVs.
3. **`lps` repairs no switches,** as designed: it takes the phasing of the normal as given. Its calls differ from the `renorm` control by 0 to 2 points, in both directions.
4. **Most of the matched gain in LOH comes from the read vote.** With the same VCF, wafel's vote halves the mixed windows (`lrsvcf`). The effect on the calls is small.
5. **LongPhase-S stopped on one call without any read in the 0.4 mixture.** The mixtures were given the undiluted ClairS calls. One of 45,197 was removed for the rerun.

Purity estimates of the tools: LongPhase-S 0.99 / 0.99 undiluted, 0.74 at 0.7 and 0.56 at 0.4; LongPhase-TO 1.00 / 1.00, 0.77 and 0.51.

wafel bug fixed: `count` stopped on the tags `1-1` and `2-1` of both tools (5e77a4e, with a regression test).

### Filtered LongPhase-TO (`lptof`)

**Still wrong at 0.4. Better at 0.7 with the panel; in undiluted COLO829 the calls get worse.**

Rule, written in the log before the run: drop sites that LongPhase-TO phased as heterozygous with an allele fraction of 0.9 or more outside its own LOH calls
(3.6 to 9.1% of the phased sites), then tag the reads again. The rule was chosen after seeing `lpto` on the same data.

Purity / ploidy, and share of the genome called clonal and correct. Bold: wrong.

| Depth reference | Tags | COLO829 undiluted | HG008 undiluted | COLO829 0.7 | COLO829 0.4 |
|---|---|---|---|---|---|
| Panel | `lpto` | 0.96 / 3.14, 64% | 0.97 / 1.52, 64% | 0.74 / 3.13, 77% | **0.85 / 5.10**, 0% |
| Panel | `lptof` | 0.96 / 3.12, 59% | 0.95 / 1.51, 62% | 0.70 / 3.09, 83% | **0.48 / 3.36**, 23% |
| None | `lpto` | 0.96 / 3.09, 64% | 0.98 / 1.50, 75% | **0.76 / 3.12**, 50% | **0.79 / 5.03**, 0% |
| None | `lptof` | 0.96 / 3.08, 55% | 0.98 / 1.50, 71% | **0.82 / 3.16**, 31% | **0.79 / 5.09**, 0% |
| Normal | `lpto` | 0.96 / 3.09, 69% | 0.97 / 1.52, 67% | **0.81 / 3.12**, 53% | **0.74 / 5.04**, 0% |
| Normal | `lptof` | 0.95 / 3.08, 62% | **0.948 / 1.52**, 66% | 0.72 / 3.08, 57% | **0.68 / 3.34**, 30% |

- **Why the calls get worse:** the filter cuts false LOH from 108 to 32 Mb (COLO829) and from 71 to 25 Mb (HG008), but false subclonal calls in the same regions grow
  from 192 to 396 Mb and from 63 to 110 Mb (no depth reference; regions the matched fit calls clonal with a minor copy). In COLO829 most of it is in 2+1.
- **Tags stay uneven after the filter.** In 2+2 of undiluted COLO829, 16% of the 100 kb windows have a haplotype share above 0.6 (`lpto` 26%, `renorm` 4%).
- **The wrong fits at 0.4 are now flagged** `mostly_subclonal` in all three cases. The unfiltered fit with the panel carried no warning.
- HG008 with the normal's depth moves from right to just outside the tolerance (0.948, limit 0.95).

### Limits

- One dilution series, one seed. Differences of a few points between matched variants are not resolved.
- Both tools were benchmarked by their authors on COLO829, LongPhase-TO also on HG008.
- Not tested: the stage 3 subclones, so nothing is known about the effect on the intervals; `lrsvcf` in the mixtures; HG008 mixtures.
- 51 core hours with the filtered variant, in more jobs than announced (see the log).

## Phase switches in wafel (`switch_rate`)

**Failed its gate on all three points, so it stays off. It does make the subclone fractions better.**

New setting (local commit b527b40, off by default, output then byte-identical): the haplotype likelihood lets the orientation change along a phase set, in 50 kb windows.
Rate 0.15 per Mb, fixed before any fit, not scanned. Same counts and BAM tags as stage 3.

| Gate, written before the run | Off | On | Met |
|---|---|---|---|
| Mean error of the fraction halved, purity and ploidy given: 2+0 | -0.035 | -0.026 | **no** |
| the same: 2+1 | -0.040 | -0.019 | yes |
| No right fit turned wrong (38 stage 3 mixtures) | 32 right | 34 right: 3 won, 1 lost | **no** |
| No more false subclonal genome, stage 3 mixtures (mean over 31 fits right in both) | 339 Mb | 381 Mb | **no** |
| the same, simulated genomes with events (V3, 160 genomes, sum) | 1,523 Mb | 1,784 Mb | **no** |

| Fractions of planted events | Off | On |
|---|---|---|
| Interval covers the truth, own purity, fits right in both | 101 of 146 (69%) | 123 of 146 (84%) |
| Interval covers the truth, purity and ploidy given | 107 of 205 (52%) | 149 of 204 (73%) |
| Mean error, own purity | -0.012 | -0.001 |
| Events found, own purity | 154 of 168 | 155 of 168 |

### Failures

1. **One right fit lost:** HG008 at 0.4, 20x, f = 0.7 goes from 0.37 / 1.51 to 0.23 / 3.07 (flagged `ambiguous`). Won: COLO829 at 0.4, 20x, f = 0.3 and 0.7; HG008 at 0.7, 20x, f = 0.7.
   In simulation the right fits go from 124 to 123 of 160 (V3), 23 to 21 of 24 (V1, tumour-only) and 53 to 54 of 60 (V2).
2. **More false subclonal calls in clonal LOH.** In the matched dilutions they grow in HG008 at 0.7 (659 to 899 Mb) and COLO829 at 0.5 (292 to 466 Mb), and shrink in COLO829 at 0.4 (342 to 249 Mb).
   The segments involved lie close to the calling margins, and the fitted purity moves by up to 0.02. With purity and ploidy given the false calls fall (mean 581 to 491 Mb over the 38 mixtures).
3. **2+0 keeps most of its bias.** A prototype on whole events gave -0.005 for the haplotype share against -0.002 with the haplotypes known, but the gain is smaller in the full calls.
4. **At 20% purity COLO829 stays wrong** with and without the setting.

### Limits

- The rate was measured in the two lines it was tested on.
- With wafel's own read vote instead of the BAM's tags: see the next section.
- 2.9 core hours. Rows are in `results/switch_*.tsv`.

## wafel's own read tagging (`--tag-mode vcf`) in the mixtures

**Better than the BAM's tags on every average, but one right fit is lost, so the target set beforehand is missed.**

The stage 3 mixtures were built again with the same reads; all depth columns are identical in all 38, only the haplotype tags differ (0.3 to 0.5% fewer tagged reads). Commit b527b40.
"Vote" is wafel's read vote over the phased VCF at default settings; "vote + switch" adds `switch_rate` 0.15.

| | BAM tags | BAM tags + switch | Vote | Vote + switch |
|---|---|---|---|---|
| Right fits, of 38 | 32 | 34 (1 lost) | 34 (1 lost) | 34 (1 lost) |
| False subclonal genome, mean over the 31 mixtures right in all four | 339 Mb | 381 Mb | 287 Mb | 319 Mb |
| Purity and ploidy given, the same 192 events: mean error of the fraction, 2+0 | -0.034 | -0.025 | -0.024 | -0.015 |
| the same, 2+1 | -0.041 | -0.020 | -0.035 | -0.015 |
| the same, interval covers the truth, all states | 99 (52%) | 142 (74%) | 113 (59%) | 167 (87%) |
| Own purity, interval covers the truth (fits right in this column and with BAM tags) | 101 of 146 (69%) | 123 of 146 (84%) | 111 of 142 (78%) | 132 of 143 (92%) |

### Failures

1. **The lost fit is the same one in all three variants:** HG008 at 0.4, 20x, f = 0.7. With the vote the right solution is closer to the truth (0.39 / 1.51, before 0.37 / 1.51) and has the smallest distance,
   but the `fewer_subclonal` rule ranks a doubled genome (0.23 / 3.04) above it, flagged `ambiguous`. With BAM tags the variants `conservative` and `no_restarts` lose it too.
2. **Vote + switch still fails the gate of `switch`:** the fraction errors are more than halved and the false subclonal genome falls on average, but one right fit is lost,
   HG008 at 0.7 gets more false subclonal genome (481 to 671 Mb), and the increase in the simulated genomes does not depend on the tags.
3. The vote alone leaves most of the error in 2+1 (-0.041 to -0.035).

### Limits

- Two cell lines, matched data only. The matched dilutions of stage 2 (0.2 to 0.9) were not counted again with the vote.
- 16 core hours. Rows are in `results/vote_*.tsv`.

## The `fewer_subclonal` ranking rule over all fits so far

**It harms more fits than it helps on the two cell lines (11 against 8), and only helps in the simulated genomes (5 of 5).**

Among accepted solutions within 10% of the smallest distance, the rule moves the one with the least subclonal genome to the front. All 495 fits with a searched purity in this report were scanned; it fired in 29.
These 29 were repeated without the rule. The same 29 repeated with it reproduce the saved solutions exactly. Commit b527b40.
A fit is right at a purity within 0.05 and a ploidy within 0.2.

| | Fits | Mixtures |
|---|---|---|
| Harms: right only without the rule | 11 | 4 |
| Helps: right only with the rule | 8 | 4 |
| Right both ways | 8 | 7 |
| Wrong both ways | 2 | 2 |
| All | 29 | 14 (a mixture can be in more than one row) |

| Direction of the move | Harms | Helps |
|---|---|---|
| HG008 (ploidy 1.5), to about twice the ploidy | 11 | 0 |
| HG008, to about half the ploidy | 0 | 6 |
| COLO829 (ploidy 3), to about twice the ploidy | 0 | 2 |

| Simulated genomes | Rule fired | Right with | Right without |
|---|---|---|---|
| V2, 60 | 0 | 53 | 53 |
| V3, 160 | 5 | 124 | 119 |
| V6, 48 | 0 | 48 | 48 |

- All 19 fits it decided carry the flag `ambiguous`.
- With default settings and the BAM's tags it helps one fit and harms one, both HG008 dilutions.
- The right fit lost by the read vote in the mixtures is lost by this rule alone: without it the vote has 35 of 38 right and loses none, the BAM's tags stay at 32.

### Limits

- The fits are not independent: five of the 11 harmed fits are one mixture (HG008 at 0.4, 20x, f = 0.7) under five variants.
- One line is near-diploid and one doubled, so the direction of the move and the line cannot be told apart. All five simulated cases are one design: near-diploid, 2+0 in 30% of the tumour cells, moved to the lower ploidy.
- That moves to a higher ploidy do the harm was seen after the results. A rule that never moves to a higher ploidy would avoid the 11 and lose the 2 in COLO829; it is not tested.
- 1.2 core hours. Rows are in `results/ranking_rule.tsv`.

## Decisions for Jonas

1. **Tumour-only.** Not reliable at 0.4 with any het rule or the one-donor panel. Recommended: offer the panel because it cuts false subclonal calls at 0.7, add no het filter
   as default, and do not trust tumour-only fits at low purity. For wafel: count a panel's own noise separately from `kappa` (changes calls, not tested).
   Leave the odd-fraction rule as it is: the simple change would break right calls (see Het selection).
2. **Tumour-only tags.** The stage 1 advice to use `--tag-mode vcf` does not hold up: at 0.7 and 0.4 it gives the same verdict as the BAM's tags.
3. **Purity restarts.** Recommended: keep them on. Stage 2 reverses the impression of stage 1.
4. **`mostly_subclonal` and the clipped `kappa`.** In matched data the first is on 5 of 7 wrong and 2 of 43 right default fits. Recommended: print it as a warning at the end of a run, and warn when raw `kappa` is under 1.
5. **Intervals of the subclonal fraction.** Too narrow on real data (70% instead of 95%). `switch_rate` raises the coverage to 84%, with wafel's read vote to 92%, but it adds false subclonal calls in some samples.
   Recommended: keep it as an experimental setting, off by default, and test it on other samples before any change of default.
6. **Depth.** All four wrong fits with planted subclones on 7 to 9% of the genome are at 20x. Recommended: advise 30x or more for calling subclones, and read `ambiguous`, `mostly_subclonal` or `alt_lower_ploidy_subclonal` as a reason to check the listed alternatives.
7. **Phasing.** Recommended: no LongPhase-S and no LongPhase-TO, filtered or not. For matched data wafel's read vote (`--tag-mode vcf`) beats the BAM's tags on average but
   missed its target by one lost fit. Recommended: `auto` stays the default; run the vote on other matched samples next to the BAM's tags, then decide.
   For the handling of phase switches in wafel see 5.
8. **The `fewer_subclonal` rule.** It harms 11 real fits and helps 8, and helps 5 simulated ones. Recommended: keep the default for now and compare the listed solutions whenever a fit is `ambiguous`.
   Proposed variant: do not let the rule move to a higher ploidy. Test it on new simulated genomes, doubled and not, before any change.
9. **Replication timing.** Depth-only false calls in HG008 follow it (15 of 15). Recommended: test a timing covariate next to the GC correction as a named variant, on lines other than these two as well.
   Leave the 3% margin until then: a wider margin would also hide real subclones in few cells.
10. **What to push.** The two commits and this folder are local. Recommended: review the bug fix (5e77a4e) for `main` on its own; decide on `switch_rate` (b527b40) separately, since it failed its gate.

## Workflow

`workflow/` holds stages 2 and 3 (matched) as a Nextflow workflow: mixing, counting, fits of all variants and scores. See its README for what was tested and what it leaves out.
