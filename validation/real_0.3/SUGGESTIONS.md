# Suggestions for the building agent

From the real-data tests of 0.3.0rc1 (commit 64e41a9). Nothing here has been built. Evidence: `REPORT.md`.

## Decided by Jonas, 24 December 2026

1. **`--tag-mode auto` goes back to the BAM's tags** when the BAM has them, for now. In 0.3.0rc1 it takes the read vote whenever a VCF is given (`count.py`, `count_bam`), so this needs a code change, the help text and a changelog line. Without tags in the BAM: the vote, as now.
2. **`covariate_refit` stays on.** No change.
3. **`switch_rate` stays 0.**

## To build and test: a tag source chosen per sample

Opt-in at first, for example `--tag-mode best`; the default does not change until it holds on an independent line.

- **When:** a phased VCF is given and the BAM has HP/PS tags. Otherwise as `auto`.
- **How:** count with both sources (one pass over the BAM can do both: only the haplotype columns differ), fit both, take the fit whose first solution has fewer of the flags `ambiguous`, `mostly_subclonal`, `alt_*`. When equal, which is most of the time, the fallback decides: see the evidence.
- **Always:** write both solutions to `run.json`, and set a flag (say `tag_sources_disagree`) when they differ by more than 0.05 in purity or 0.2 in ploidy. This is the better supported half: where the sources agree 123 of 130 fits are right, where they do not at least one is wrong in 13 of 14.
- **Evidence:** with the vote when equal, right in 133 of 144 mixtures; with the BAM's tags when equal, 131 (computed afterwards, not one of the listed rules). Always the BAM's tags: 130; always the vote: 128; at best: 134. So the gain is 1 to 3 fits, and it hangs on the fallback.
- **Limits:** the outcome differs in 10 mixtures from 5 draws of reads, and this is the best of six rules on the same data. Seven mixtures are wrong with both sources in agreement.
- **Do not use** flipped pieces, `phi_b` or the tagged fraction for the choice: they do not separate the sources (`results/tag_choice.tsv`).
- **Test it on** HCC1395 or another line that has not been looked at, with the rule fixed beforehand.

## Problems to look at before the next candidate

1. **HG008 at twice the ploidy.** Purity 0.7 with f 0.5 is wrong in every draw and on both chromosome sets; the dilution at purity 0.9 (TNu) as well. The truth is at rank 2 or 3. In three of the draws the fit carries no warning.
2. **Warnings lost.** Of the wrong stage 3 fits 10 of 14 are flagged, with the 0.2.0 settings 17 of 18.
3. **Events in 10% of cells.** 53 of 148 found, with the 0.2.0 settings 96 of 148. `no_allowance` finds most of them again (seed 1: 31 of 40, against 12 and 27), so the allowances are the place to look. Small windows on the second chromosome set say the same: 2 of 42 found, against 12 with the 0.2.0 settings and 11 with `no_allowance`. At f of 0.2 and more the loss is small (G8, both sets: 133 against 142 of 177).
4. **HG008, clonal genome called subclonal:** 156 Mb per mixture, against 13 Mb in COLO829. About half is chrX.
5. **`test_switches_at_0_2_0_values_reproduce_0_2_0`** fails on this hardware by rounding (calls up to 6e-9), while 0.2.0 and the 0.2.0 settings agree bit for bit. A looser tolerance would do.
