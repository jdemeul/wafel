# Log of manual interventions

- 2026-12-21: HG008 replaces HCC1395 as the second cell line (decision Jonas).
- 2026-12-21: tested with Python 3.12.2, not the 3.13 of `containers/Dockerfile`; package versions are those of the Dockerfile.
- 2026-12-21: first submission of the three COLO829 counts failed at argument parsing: the job script passed `--genome`, which `wafel count` does not have. Script error, not a wafel bug. Resubmitted without it; nothing had been written.
- 2026-12-21: tumour-only and matched COLO829 were counted at the same time instead of one after the other. No setting differs.
- 2026-12-21, stage 1: two extra tumour-only variants were added to the plan. `hetaf`: phased het SNVs restricted to allele fraction 0.15 to 0.85 (wafel's `min_callable_minor_frac`), reads re-tagged with `--tag-mode vcf`. `vcftag`: the same re-tagging without the filter, as its control. No default was changed.
- 2026-12-21, stage 1: COLO829 truth is the BIC-seq profile of Zenodo 7515830 (GRCh37; 10 kb grid points lifted hg38 to hg19). Copies = 3.14 x published ratio, the scale that best fits integers at purity 1. Segments more than 0.15 from an integer are not scored as clonal. Autosomes only, segments over 1 Mb.
- 2026-12-21, stage 1: major/minor for COLO829 is scored against the regions where matched ASCAT and Wakhan agree (2,288 of 2,760 Mb). This is agreement between callers, not truth.
- 2026-12-21, stage 1: HG008 truth is GIAB draft benchmark V0.6 (2026-10-06, GRCh38), CNV PASS BED, autosomes and X, 2,500 Mb.
- 2026-12-21, stage 1: replication timing is the hg38 table distributed with Battenberg (mean of 15 ENCODE cell lines). The ONT comparison uses SAVANA's normalised 10 kb log ratios from the lab's own ONT runs of both lines.
- 2026-12-21, stage 1: SV breakends used for the boundary score are translocations and events of at least 50 kb (COLO829 70, HG008 144).
- 2026-12-21, stage 1: the split of false subclonal calls by evidence (15% of cells, 0.02 in haplotype fraction) was chosen after seeing the results; it describes, it does not test.
- 2026-12-21, stage 2: mixtures at 30x, samtools 1.22.1, subsample seed 1, fractions from the handoff formula with ploidy 3.13 (COLO829) and 1.504 (HG008). Reads of the normal that are not in the mixture serve as the matched normal; the full normal is a comparison. The first mixture (COLO829 0.5) was made through intermediate files, the others by streaming; both routes gave identical reads on a 2 Mb test.
- 2026-12-21, stage 2: added a mixture at cell fraction 1.0 and 30x as a depth control.
- 2026-12-21, stage 2, tumour-only: ClairS-TO 0.5.1 (the lab's build; the pipeline's own image was not readable) and LongPhase 2.0.1 (the pipeline used 2.0.2 for modcall). The Verdict step was left out, since it needs an ASCAT fit; in the undiluted COLO829 it added 13,701 of 3,728,788 germline records.
- 2026-12-21, stage 2: LRSomatic v1.2.0 passes the unphased modcall file to `longphase haplotag`, not the phased one. Copied as it is.
- 2026-12-21, stage 2: the first tumour-only calling job failed because the container could not see the node's temporary folder. Folder bound, job resubmitted.
- 2026-12-22, stage 2, tumour-only: the first phasing job at 0.4 ran out of memory (31 GB). `longphase modcall` was given 8 threads, LRSomatic gives it 1, and its memory grows with threads. Set to 1 as in the pipeline, jobs resubmitted; no other setting changed.
- 2026-12-22, stage 2: added a cross-over on COLO829 at 0.7 and 0.4 (hets from the normal or tumour-only, depth with or without the normal) after the tumour-only failure at 0.4. Default settings, `--het-source` set to match the hets. Results in `results/stage2_crossover.tsv`.
- 2026-12-22, stage 2: one-donor panels of normals tested on the tumour-only fits (the other line's normal; GC-corrected with wafel's own `normalise`, masked bins set to 0, single-copy X and Y of a male donor doubled). Named variant, no default changed. Results in `results/stage2_panel.tsv`.

## 2026-12-22, het selection for tumour-only: diagnosis and plan (nothing run yet)

Diagnosis on COLO829 (0.4, 0.7, undiluted) and HG008 (undiluted), chr3, chr5 and chr10 only, tumour-only phased het SNVs against the matched normal's calls:

- 4.7 to 6.7% of the hets outside LOH are homozygous ALT in the normal. At 0.4 they move the major haplotype share in 2+2 from 0.518 (hets from the normal) to 0.560 to 0.565.
- `hetaf` (AF 0.15 to 0.85) removes them (0.518 in 2+2) but cuts true hets in LOH: recall there falls from 0.755 to 0.438 at 0.7, and the share in 2+0 from 0.823 to 0.791 (normal's hets: 0.826).
- Phasing is not the cause: 0.10 to 0.17% switches between neighbouring shared hets.

Variants, fixed before any fit: `af0595` (AF 0.05 to 0.95) and `hetcount` (both alleles seen more often than a 0.5% error rate explains, one-sided binomial p < 0.001 each).
The rules were chosen after looking at these three chromosomes, so COLO829 is not an independent test of them. HG008 diluted tumour-only would be.
The mixed BAMs were deleted after stage 2 and must be rebuilt with the same seed; the unfiltered VCF is recounted as a check that the rebuilt BAM is the same.

## 2026-12-22, het selection run

- 5 jobs, 8.3 core hours (agreed: 12). 20 fits, 0 failed. The rebuilt 0.4 and 0.7 mixtures give bin and haplotype counts identical to stage 2 with the unfiltered hets. Rebuilt BAMs deleted again.
- Target set before the run: right purity and ploidy for COLO829 at 0.4 with the panel, and no right fit turned wrong. Not met by either rule.
- Added after seeing the result: reading wafel's odd-fraction rule in `fit.py`, because the solution near the truth had the better goodness of fit but was demoted. Nothing was changed in wafel.

## 2026-12-22, stage 3 plan (nothing run yet)

- Matched only. Tumour-only is left out because it fails at 0.4 without subclones.
- 60x is not possible: with subclones on X at f = 0.1, COLO829 needs 116% of the normal's reads at c = 0.4 and 99% at c = 0.7; HG008 needs 188% and 199%. HG008 at 30x needs 94 to 100%, which leaves no independent normal.
  Grid therefore: COLO829 at 30x and 20x, HG008 at 20x; f 0.1, 0.2, 0.3, 0.5, 0.7; c 0.4 and 0.7. 30 mixtures.
- The unused normal reads would be shallower on X than elsewhere and would shift the depth ratio there. One fixed normal per line is used instead: the reads no mixture uses (COLO829 about 19x, HG008 about 12x), for grid and controls alike.
- X, chosen from the undiluted matched fit, whole chromosomes so that no artificial breakpoint is made:
  COLO829 chr10 (mostly 2+0), chr17 (2+1), chr20 (2+2), 271 Mb, about 9% of the autosomes; HG008 chr9 (1+0) and chr17 (2+0 and 1+0), 196 Mb, about 7%.
  They have mostly one-step states and few subclonal calls in the pure line. Truth states will come from the published truth sets, not from this fit.
- Deliberate failure: COLO829, 30x, f = 0.5 on chr2, 3, 5, 10, 12 and 17 (950 Mb, about a third), c 0.4 and 0.7.
- Reads outside X are the same for every f, so only X is mixed again and its counts replace those of the control. Check first: f = 1 must give the stage 2 counts exactly.
- Variants: default, conservative, no_restarts, no_breakpoints, and default with the true purity and ploidy fixed (the simulated figures were made with the true purity).

## 2026-12-22, stage 3 run

- 15 jobs, 21.8 core hours (agreed: 45). 190 fits, 0 failed. f = 1 gives counts identical to the mixture without subclones on X (COLO829 0.7 at 30x, HG008 0.7 at 20x).
- One job was held by the scheduler ("user env retrieval failed") and released by hand after Jonas noticed it. It had not started, so nothing was run twice.
- The fixed ploidy for COLO829 was corrected before any fit started: wafel's ploidy includes chrX and chrY (3.05), the published autosomal value is 3.13.
- Events and scoring (wafel's `event_metrics`, events of 5 Mb or more) were fixed before the fits. The breakdown by state and the restriction to right fits were added after seeing the results.
- Added after seeing the fraction bias: the minor haplotype share in clonal LOH of the undiluted lines (500 kb pieces, 60 or more tagged molecules, segments of 3 Mb or more).

## 2026-12-22, somatic-aware phasing: plan (nothing run yet)

Asked by Jonas: do LongPhase-S (matched) or LongPhase-TO (tumour-only) remove the phase switches, before anything is changed in wafel? The data so far were phased with germline LongPhase.

- Read first: `longphase-s somatic_haplotag` takes the phased normal VCF as input and only re-tags tumour reads, so by design it cannot repair a switch in that VCF. `longphase-to phase` phases from the tumour itself, with LOH detection.
- Baseline in clonal LOH of the undiluted lines (100 kb windows, 20 or more tagged molecules):
  matched COLO829 / HG008: 1.3 / 1.5 flips per 10 Mb, 4.8 / 6.9% of windows mixed; tumour-only: 1.8 / 1.6 flips per 10 Mb, 28.8 / 26.4% mixed (mostly false hets, not flips).
- Variants: `lps` (LongPhase-S tags), `joint` (germline LongPhase phasing from normal and tumour reads together; added because `lps` cannot change the phasing), `lpto` (LongPhase-TO phasing and tags).
- Step A: undiluted COLO829 and HG008. Step B: COLO829 at 0.7 and 0.4, only for variants that in step A lower flips or mixed windows by a quarter or more in both lines.
- Target for `lpto`: right purity and ploidy at 0.4 with the one-donor panel. Target for `lps` and `joint`: fewer flips and less false subclonal genome, with no right fit turned wrong.
- Both tools were benchmarked by their authors on COLO829, LongPhase-TO also on HG008.
- wafel bug found: `count` stops with a ValueError on the tags `HP:Z:1-1` and `HP:Z:2-1` that both tools write. To be fixed in its own commit with a test (`1-1` counts as haplotype 1, `2-1` as haplotype 2, `3` as untagged).

### 2026-12-22, phasing test: what was done by hand
- wafel 5e77a4e (local, not pushed): `count` reads the string HP tags `1-1`, `2-1`; `3` counts as untagged. Bug fix with a regression test.
- LongPhase-S 8a3539e built from source (foss/2025a). Its sources lack `<array>` and `<memory>`; added with `-include` in the C++ flags, no source line changed. Four build jobs, three failed. LongPhase-TO v1.2.0 is the released binary.
- More jobs than the 9 announced: the failed builds, and two extra counts (`lrsvcf`: LRSomatic's phased VCF with wafel's own read vote). The cap of 60 core h stands.
- Added control `renorm`: LongPhase 2.0.1 on the normal reads only, same settings and read vote as `joint`, so that a gain of `joint` can be told from a gain of the read vote.
- Gate definition unchanged from the baseline script; repeated for LongPhase-S without the reads that carry HP but no PS (0.6% and 0.2%), which wafel pools into one phase set per chromosome.
- LongPhase-TO phases some variants that are homozygous in the normal as heterozygous outside LOH. In segments under 300 kb with b > 0.9 on one chromosome per line: 4335 of 5003 phased SNVs (COLO829 chr4) and 1060 of 1244 (HG008 chr7); median allele fraction 0.98.
- Step B: the mixtures are rebuilt with seed 1 and without the old HP, PS and PQ tags; LongPhase-S gets the undiluted ClairS calls, LongPhase-TO the ClairS-TO calls of the mixture itself. The rebuilt BAMs are kept on scratch by a hard link.

### 2026-12-23, phasing test: end
- LongPhase-S on the 0.4 mixture stopped ("can't find pos in tumorPosReadCorrBaseHP", chr22:21376200, a LowQual ClairS indel without a read of MAPQ 20 in the mixture). Calls without such a read removed (1 of 45,197), rerun on the kept mixture. The 0.7 run finished with the full list.
- Total: 16 jobs ran, 42.9856 core h.

### 2026-12-23, filtered LongPhase-TO: plan, written before any run
- Approved by Jonas ("Run it"): 5 jobs, about 10 core hours, inside the cap of 60 (43 used).
- Variant `lptof`: from the LongPhase-TO VCF, drop every record phased `0|1` or `1|0` with FORMAT/AF of 0.9 or more that lies outside LongPhase-TO's own LOH intervals. Nothing is rephased; reads are tagged again with `longphase-to haplotag`, then counted.
- The rule was chosen after seeing the unfiltered results on the same data, so a gain is not independent evidence. One threshold only, no scan.
- Data: undiluted COLO829 and HG008, COLO829 at 0.7 and 0.4; fits without a depth reference, with the one-donor panel, and with the matched normal's depth.
- Target: right purity and ploidy at 0.4 with the panel; fewer false LOH segments in the undiluted lines; no right fit turned wrong.
- Result, same day: target missed at 0.4; false LOH cut by about two thirds in the undiluted lines; HG008 with the normal's depth moves from right to just wrong (0.948). No other threshold was tried. 5 jobs, 8.5 core hours; phasing test in total 21 jobs, 51.5 core hours of 60.

### 2026-12-23, phase switches in wafel: diagnosis on existing counts, and plan (nothing submitted, wafel not changed)
Diagnosis (prototype outside wafel, 50 kb windows, one curve per region):
- Undiluted LOH: wafel already cuts at the switches it can see. Minor-haplotype share 3.8 / 4.3% per phase set, 0.9 / 1.0% inside wafel's pieces, nearly all scattered single bins or reads.
  With the read vote 0.2 / 0.3%. Stage 3 used the BAM's tags, not the read vote. This corrects the reading in the stage 3 report that the rest in pure LOH is undetected switches.
- In mixtures the signal is too weak to see the switches. 70 planted 2+0 events, error of the haplotype share b: wafel about -0.010; one orientation per phase set -0.019;
  the same with the orientation of each phase set known -0.020; orientation known per bin -0.002. So the loss comes from switches inside phase sets.
- A two-state chain that allows switches gives -0.006, -0.005, -0.005 at 0.02, 0.15 and 0.3 switches per Mb: the rate hardly matters.
- Controls: 216 balanced regions (1+1, 2+2) without a subclone: b rises by 0.001 or less, no new region above a likelihood ratio of 10.8. Clonal LOH of the same mixtures: error -0.010 to -0.023 without, -0.001 to -0.003 with the chain.
- Not covered by the prototype: 2+1 events, segmentation, and the calls themselves.
Plan:
- Code: setting `switch_rate` (per Mb, default 0 = present behaviour) in the haplotype likelihood; own local commit with tests (0 gives identical output; the chain equals a brute-force sum over orientations; balanced regions stay balanced).
- Rate fixed at 0.15 per Mb before any fit (measured in LOH of these two lines: 0.12 to 0.16). No scan.
- Step A, existing counts: `switch` on the stage 3 mixtures (own purity, and purity and ploidy given), the matched stage 2 dilutions, the undiluted lines, and the simulated clonal and switch-error genomes. 2 jobs, about 10 core hours.
- Gate: mean error of the fraction in 2+0 and 2+1 at least halved (now -0.035 and -0.040 with purity given); no right fit turned wrong; no more false subclonal genome, real or simulated.
- Step B, if A passes: read vote on the stage 3 mixtures (`vote`, `vote_switch`), which must be rebuilt. 13 jobs, about 25 core hours.
- Final target: intervals cover the planted fraction in 84% or more (simulated level; now 70%). Cap 45 core hours.
- Done 2026-12-23. wafel b527b40 (local): `switch_rate`, off by default; 231 tests pass on a compute node; off gives byte-identical tables on one stage 3 mixture and the published V2 purities.
  A first version of the pipeline test failed because clean switches at a strong signal cause no bias in simulation; the test now uses a faint event (20% of cells, 1 switch per Mb).
- Step A: 90 fits, and the simulated benchmark V1, V2, V3 and V6 with the setting off and on. 2 jobs, 2.9 core hours.
- Gate: failed (2+0 error not halved, one right fit lost, more false subclonal genome). Step B not run. Rate and windows were not changed afterwards.

### 2026-12-23, wafel's own read tagging on the stage 3 mixtures: plan, written before any run
- Asked by Jonas after the switch setting failed its gate. This is the step B of the plan above, now run for its own sake: 13 jobs, about 25 core hours, inside the 45 (2.9 used).
- Only the tags change: same reads (seed 1, same fractions), same phased VCF, same fixed normals, `--tag-mode vcf` instead of the BAM's HP tags. Checked per mixture: every depth column must equal the stage 3 counts.
- Variants: `vote` (default settings) and `vote_switch` (`switch_rate` 0.15), each with wafel's own purity and with purity and ploidy given.
- `vote` is recommended for matched data only if, against stage 3's default: no right fit turns wrong; the mean false subclonal genome does not grow; the error of the fraction in 2+0 and 2+1 (purity given) does not grow and the intervals cover the truth at least as often.
- `vote_switch` is judged by the gate that `switch` failed. No threshold is changed afterwards.
- Three jobs more than announced: the scheduler swallowed a `:` in the arguments, so the two mixtures with a third of the genome subclonal were not built and the fit job stopped before any fit. Both built in jobs of their own, fits restarted. No count was repeated.
- Done 2026-12-23: 152 fits, 0 failed; depth columns identical to stage 3 in all 38 mixtures. 16 jobs, 16.0 core hours (switch and vote together 18.9 of 45).
- Result: `vote` meets three of its four targets and misses "no right fit turned wrong" (HG008 0.4, 20x, f 0.7). `vote_switch` misses the gate on the same fit, and on the simulated genomes. No default or threshold changed.
- Added after seeing the results: the comparison on the 192 events with a fraction in all four variants, and the look at the solutions of the lost fit.

### 2026-12-23: the `fewer_subclonal` ranking rule over all fits so far

- Scanned every finished fit with a searched purity; 29 fits of a panel test that is not part of this report were left out by name, unread. The rule fired in 29 of 495.
- One job: these 29 fits repeated without the rule (function replaced from outside, repository code untouched) and with it (control against the saved tables), plus the simulated benchmark (V2, V3, V6) without the rule.
- Written before the results: the rule *helps* where the fit is right (purity within 0.05, ploidy within 0.2) with it and wrong without it, *harms* the other way round, else *no change*. Fits of one mixture under several variants are not independent, so mixtures are counted as well as fits.
- Result: 29 of 29 control fits identical; helps 8, harms 11, right both ways 8, wrong both ways 2. 58 fits and one benchmark, 0 failed, 1.2 core hours, one job.
- The benchmark without V1 numbers its tasks differently, so genomes were matched on seed and design, not on task number.
- Added after seeing the results: the split by direction of the move, and the proposed variant.

### 2026-12-23: final report

- Commit ids in `results/` now start with `g`: pandas and R read `827e594` as a number. No other value changed.
- Stage 2 and 3 scripts rewritten without internal paths as `workflow/`. The new `score.py` reproduces `stage3_fits.tsv` (190 fits), `stage3_events.tsv` (1,340 rows) and the matched rows of `stage2_scores.tsv` (48 fits).
- Workflow tested once from start to end on two HG008 mixtures: 2.9 core hours. Two earlier submissions stopped before any work: a Nextflow module version that the node does not have, and a missing temporary folder for the container.
- Added after seeing the results: the count of warning flags on right and wrong matched fits.
- Two duplicate figures removed.
