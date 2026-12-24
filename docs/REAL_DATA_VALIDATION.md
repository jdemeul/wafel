# Validation on real data: where it stands

Status on 24 December 2026. The plan this file used to hold, written before wafel had
read a real BAM, is kept below from "0. First look" on, because
`docs/HANDOFF_REAL_DATA.md` refers to its sections.

## Status

| What | Version | Material | State | Where |
|---|---|---|---|---|
| Simulations | 0.2.0 | 412 genomes | done | `docs/VALIDATION.md` |
| Real data, round 1: stages 0 to 3 | 0.2.0 | COLO829 and HG008 with normals: undiluted, 12 dilutions, 38 mixtures with or without planted subclones; tumour-only | done | `validation/real/REPORT.md` |
| Other callers on the same BAMs | ASCAT, Wakhan, SAVANA | the two undiluted pairs | done; not on the mixtures; Battenberg not run | `validation/real/REPORT.md` |
| Changes against round 1 | 0.3.0rc1 | simulations with the measured errors; count tables of the two undiluted lines | done; not every gate met (sections 5 and 6 there) | `docs/VALIDATION_0.3.md` |
| Real data, round 2 | 0.3.0rc1 | round 1 mixtures, replicate draws, small planted events, a timing track, an independent line | planned, not run | `docs/HANDOFF_REAL_DATA_0.3.md` |
| A patient cohort (stage 4) | 0.3.0rc1 or later | patient samples, local only | protocol and tools written, rehearsal and run not done; only on Jonas's word | `docs/HANDOFF_COHORT.md`, `validation/cohort/` |
| Container and Nextflow module (stage 5) | | | not run | |

No version has been run on a patient sample. 0.3.0rc1 has not been run on any real
sample other than the two whose count tables it was built on.

## Round 1 in five lines (0.2.0)

- Matched: purity and ploidy right in both undiluted lines, in 11 of 12 dilutions at
  30x and in 26 of 30 mixtures with planted subclones (10 of 10 at 30x, 16 of 20 at 20x).
- 133 of 134 planted events in 20% of the tumour cells or more were found, all of 7 Mb
  or more; 27 of 40 at 10%.
- 336 of 2,090 Mb (COLO829) and 627 of 2,500 Mb (HG008) of clonal truth was called
  subclonal, and the 95% intervals covered the planted fraction in 107 of 152 calls.
- Tumour-only: purity 0.81 for undiluted COLO829, and 0.74 at ploidy 5.0 at a tumour
  fraction of 0.4.
- Counting a tumour at about 41x took 169 s on 8 workers and 2.9 GB.

## The first look, as it came out

The table of section 0 below, with the simulated value I expected and what the two
matched, undiluted runs gave (COLO829, HG008).

| Quantity | Expected from simulation | COLO829 | HG008 | Reading |
|---|---|---|---|---|
| Tagged fraction | about 0.95 | 0.83 | 0.87 | lower than simulated, enough |
| Phase-set piece N50 | 0.4 Mb | 600 kb | 550 kb | above the 150 kb below which weak copy-neutral subclones are out of reach |
| `kappa` | 1.05 to 1.15 | 1.14 | 1.14 | as simulated |
| `phi_b` | 1.0 | 1.19 | 1.00 | as simulated when matched; 5.4 and 5.6 tumour-only |
| Phase sets that overlap | none | 0% of tagged molecules | not reported | assumption holds |
| `roh` segments (matched) | few, long | 7, median 0.9 Mb | 7, median 0.7 Mb | fine |
| Depth wave, `sigma_wave` (0.3.0rc1) | 1% | 0.019 | 0.025 | larger than simulated |
| GC over 1 Mb within segments (0.3.0rc1) | none | slope -0.30, 7% of the variance of 1 Mb windows | slope +0.96, 33% | present in HG008; the simulator had none |
| Minor haplotype in clonal LOH, uncut pieces | 0.5% (tag error) | 3.9% | 5.6% | switched stretches; the simulator had none |
| Wall time of `count` | 2 to 6 min on 8 threads | 169 s | not reported | as extrapolated |

## What each finding led to

The list of section 5 below, against what happened.

| If found (section 5) | Found? | Done |
|---|---|---|
| `phi_b` clearly above 1, or bias per piece | Matched no; but pieces are pulled towards 0.5 by switched labels | One-sided allowance in the likelihood (`flip_frac`), and `robust_pieces`; a chain model (`switch_rate`) exists and is off |
| Depth waves beyond the 3% margin | Yes, in HG008 (15 of 15 depth-only calls followed replication timing) | GC over 1 Mb and `--covariates` fitted within segments; the remaining wave measured per sample and allowed for (`systematic_allowance`). A timing track itself has not been tried on real data |
| Phase-set N50 well below 150 kb | No | Nothing |
| Wrong rank 1 with the right answer listed | Yes: the tie-break for fewer subclones harmed 11 real fits and helped 8 | It may no longer raise the ploidy (`parsimony_tiebreak: "down"`); ambiguity flags are now printed as warnings |
| Not foreseen: tumour-only LOH not recognised as a het desert | Yes | Nothing yet. The read vote repaired undiluted COLO829, not the 0.4 mixture |
| Not foreseen: `count` stopped on LongPhase's string tags | Yes | Fixed with a test (5e77a4e) |

## Documents

| File | What it is |
|---|---|
| `docs/HANDOFF_REAL_DATA.md` | The handoff for round 1, as given to the cluster agents on 21 December 2026 |
| `validation/real/REPORT.md`, `LOG.md`, `results/`, `workflow/` | What round 1 ran and found |
| `benchmarks/realcounts/` | My diagnosis of the two undiluted count tables, and 0.3.0rc1 on them |
| `docs/dev/PLAN_0.3.md` | The plan for 0.3.0 with gates fixed in advance and dated amendments |
| `docs/VALIDATION_0.3.md` | What changed in 0.3.0rc1 and how every gate came out |
| `docs/HANDOFF_REAL_DATA_0.3.md` | The handoff for round 2: experiments, gates and decision rules |
| `docs/HANDOFF_COHORT.md`, `validation/cohort/` | The protocol for a patient cohort: what is measured, what may leave, and the tools that make the aggregate report |

# The plan as written before round 1

Kept unchanged below. Read it for the reasoning and the mixing recipe; for what
actually happened, read the report. HCC1395, named here, was replaced by HG008 in round 1
and is the proposed independent line of round 2.

## 0. First look (one sample, one hour)

Run `wafel run` on any LRSomatic output (LongPhase-haplotagged tumour BAM, phased VCF,
Severus VCF) and read `run.json` and the three plots before any benchmarking:

| Quantity | Where | Simulated value | What a different value means |
|---|---|---|---|
| tagged fraction | `qc.tagged_fraction` | about 0.95 | low: sparse or filtered hets, short reads |
| phase-set N50 | `phaselets.tsv.gz` | 0.4 Mb simulated | sets the sensitivity floor for copy-neutral subclones |
| `kappa` | `noise` | 1.05 to 1.15 | higher: depth noise beyond molecule sampling (GC residue, mappability) |
| `phi_b` | `noise` | 1.0 | higher: allelic dispersion the binomial model lacks; the simulator has none |
| desert segments | `segments.tsv` flag `het_desert`/`roh` | ROH only | many short deserts: raise `desert_min_bins` |
| depth waviness | profile plot, top panel | 1% waves | visible waves tracking replication timing: `margin_r` is the only protection |
| wall time of `count` | `run.json` timings | extrapolated 2 to 6 min on 8 threads | real records carry qualities and kinetics tags |

Also check the first assumption the reviewer flagged as untestable in simulation: that
phase sets do not interleave and that switch errors are clean flips. `phaselets.tsv.gz`
plus the profile's middle panel show both.

## 1. Cell lines with known answers

COLO829/COLO829BL and HCC1395/HCC1395BL have public HiFi tumour/normal data and
well-characterised karyotypes (purity 1; COLO829 has a published multi-platform SV truth
set). For each, matched and tumour-only:

- purity, ploidy and the rank of the published solution in `solutions.tsv`;
- fraction of the genome with the same (major, minor) as the published profile;
- breakpoints against the SV truth set (within 10 kb);
- at purity 1 tumour-only, every LOH region should come out `het_desert` with
  `n_min = 0`: this is the path that failed before the fix round (copy-neutral LOH
  called 1+1), so check it first.

Run ASCAT (already in LRSomatic), Wakhan and SAVANA on the same BAMs for a head-to-head.

## 2. Purity titration in silico

Mix tumour and normal reads to cell fractions 0.9 down to 0.2. Read-level mixing must
account for ploidy: with mean depths D_T, D_N and tumour ploidy psi_T, per-copy depths are
d_T = D_T / psi_T and d_N = D_N / 2, and a target tumour-cell fraction c needs sampling
fractions s_T, s_N with s_T d_T : s_N d_N = c : (1 - c).

```bash
samtools view -b -s ${SEED}.${S_T} tumour.haplotagged.bam > t.bam
samtools view -b -s ${SEED}.${S_N} normal.haplotagged.bam > n.bam
samtools merge -@8 mix_c${C}.bam t.bam n.bam && samtools index mix_c${C}.bam
```

Both BAMs must be haplotagged against the same normal-derived phased VCF (LRSomatic's
matched mode does this), so tags stay consistent after mixing. For tumour-only
evaluation, re-call and re-phase on the mixture. Expect: fitted purity linear in c,
ploidy constant, the same integer profile at every c down to where it breaks. Report
where it breaks.

## 3. Subclonal copy number with known fractions

The same trick per chromosome creates subclonal truth. Mix at cell fraction c
genome-wide but at c * f on a chosen set of chromosomes X. Every clonal alteration on X
then behaves as present in a fraction f of tumour cells, the rest of the "tumour" on X
being germline 1+1.

```bash
samtools view -b -s ${SEED}.${S_T_X} tumour.haplotagged.bam ${CHROMS_X} > tX.bam   # at c * f
samtools view -b -s ${SEED}.${S_T}   tumour.haplotagged.bam ${CHROMS_REST} > tR.bam # at c
samtools view -b -s ${SEED}.${S_N_X} normal.haplotagged.bam ${CHROMS_X} > nX.bam
samtools view -b -s ${SEED}.${S_N}   normal.haplotagged.bam ${CHROMS_REST} > nR.bam
samtools merge -@8 mix.bam tX.bam tR.bam nX.bam nR.bam && samtools index mix.bam
```

Truth per segment on X: states (tumour state) at f and (1,1) at 1 - f.

- Segments whose tumour state is one step from 1+1 (2+1, 1+0, 2+0, 2+2) are proper
  two-state truths: score detection, state pair, fraction and interval coverage exactly
  as `benchmarks/wbench/evaluate.py` does.
- Other states (for example 3+1) give mixtures of non-adjacent states, which wafel does
  not model: they should be flagged `complex`, and only the average copy numbers
  (`n_maj`, `n_min`) are comparable.
- Grid: f in {0.1, 0.2, 0.3, 0.5, 0.7}, c in {0.4, 0.7}, depth 30x and 60x; choose X so
  that 5 to 15% of the genome is subclonal (the benchmark shows the fit degrades when a
  third of the genome sits at one fraction).
- Keep a copy with f = 1 on all chromosomes as the calibration control: any subclonal
  call there is a false positive.

This is the experiment that tests the central claim on real reads, including real
phase sets, real switch errors and real depth waves.

## 4. Lab cohorts (local only)

Tumours with matched short-read Battenberg profiles or multi-region sampling: compare
purity/ploidy, the subclonal fraction of the genome, and per-segment states. Disagreements
are informative in both directions; look at the profile and lattice plots before
believing either caller.

## 5. What to change depending on what is found

- `phi_b` clearly above 1, or piece-level bias: revisit `rho_bb` and the per-piece model
  (reviewer finding 3).
- Depth waves beyond the 3% margin: add replication-timing correction before trusting
  balanced (depth-only) subclonal calls.
- Phase-set N50 well below 150 kb: the weakest copy-neutral subclones (cell fraction about
  0.1 in the simulations) are out of reach; consider panel-scaffolded phasing (longer phase
  sets are used automatically). Beyond about 150 kb the simulations show little further gain.
- Wrong purity/ploidy rank 1 with the right answer listed: tune the ranking on real
  cases, not on simulations.
