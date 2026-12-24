# Handoff: testing wafel on real HiFi data

> **Carried out.** This is the handoff for round 1 as given on 21 December 2026, kept
> unchanged below. Stages 0 to 3 were run on wafel 0.2.0 with COLO829 and HG008 (in
> place of HCC1395): see `validation/real/REPORT.md`. Stages 4 and 5 were not run. The
> handoff for round 2, on wafel 0.3.0rc1, is `docs/HANDOFF_REAL_DATA_0.3.md`; where things
> stand is in `docs/REAL_DATA_VALIDATION.md`.

Written 21 December 2026 for the agent that takes over. Repository:
https://github.com/jdemeul/wafel, branch `main`, commit `827e594`. Owner: Jonas
Demeulemeester.

## 1. The job in one paragraph

wafel calls allele-specific copy number, purity, ploidy and subclonal copy-number states
from one haplotagged PacBio HiFi BAM of a bulk tumour. It has been built and tested on
simulated data only: 225 tests pass and 412 simulated genomes are benchmarked, but **no
part of it has ever read a real BAM**. Your job is to run the plan in
`docs/REAL_DATA_VALIDATION.md` on real data, in the order and with the stop points given
here, and to report what holds, what breaks and what should change. You are testing the
tool, not defending it: a clear account of a failure is a good result.

Done means: a report (section 9) with the tables of stages 0 to 3 filled from real runs,
every bug found either fixed with a test or written up, and a short list of decisions for
Jonas.

## 2. Rules that are not yours to relax

1. **Patient data stays on the lab's systems.** Stages 0 to 3 use public cell lines only.
   Do not touch lab cohorts (stage 4) until Jonas says so in his own words. Nothing
   derived from a patient sample (calls, plots, sample names, paths) goes into the
   repository, an issue, a chat or any machine outside the lab's.
2. **The repository is public.** Commit no BAM, VCF, credentials, internal paths or host
   names. Work on a branch (`real-data`); do not push to `main` and do not push at all
   until Jonas has seen what would go out.
3. **Unpublished work stays out.** Cite only published sources. If you are given
   manuscripts in preparation as background, nothing from them goes into the repository
   or the report.
4. **No tuning on the test.** Do not change a default or a threshold because a result
   looks bad. Run the default, then run the alternative as a named variant (section 7),
   report both, and propose the change with the evidence. Jonas decides.
5. **Bugs may be fixed, behaviour may not be changed quietly.** A crash or a wrong parse
   on real input is a bug: fix it on the branch in its own commit with a regression test,
   and list it in the report. Anything that changes calls on simulated data is a
   behaviour change: propose it, do not merge it.
6. **Log what you do by hand.** Every manual intervention (a sample dropped, a region
   masked, a job rerun with other settings) goes into `validation/real/LOG.md` with the
   date and the reason. Pin every tool version; record the wafel commit in every result.
7. **Compute.** On a cluster, run through the scheduler, never on a login node, and keep
   large files on scratch. Before any batch of more than a few jobs, say how many jobs
   and roughly how many core hours, and wait for a yes.
8. **Report as it is.** Numbers with their denominators, failures first, no adjectives.
   Never state a number you did not compute. If this document and the code disagree, the
   code is right: say so in the report.

## 3. Ask Jonas before you start

Put these to him in one message. Do not guess any of them.

- Where are the LRSomatic outputs (haplotagged BAMs, phased VCF, Severus VCF) for
  COLO829/COLO829BL and HCC1395/HCC1395BL? If there are none, may you download the public
  data (section 11) and run LRSomatic, and where?
- Which reference build were they aligned to? wafel knows `hg38`, `hs1` and `hg19`
  (`--genome`).
- Cluster account, partition and scratch directory to use, and a core-hour budget.
- Are ASCAT, Wakhan and SAVANA results for the same BAMs already on disk?
- Which published copy-number profile should count as truth for each cell line?
- How does he want progress reported, and how often?

## 4. Read these first, in this order

| File | Why | Time |
|---|---|---|
| `README.md`: Quick start, Outputs, Limitations | What to run and what the tables and flags mean | 15 min |
| `docs/REAL_DATA_VALIDATION.md` | The plan this handoff schedules | 10 min |
| `docs/VALIDATION.md`, section 0 | What the simulations showed and, more important, what they could not | 15 min |
| `benchmarks/followup/README.md` | The experiments behind the current defaults, including the newest change (purity restarts) and how it failed | 10 min |
| `docs/DESIGN.md`, sections 3 to 5 | The model, when a result needs explaining | on demand |

## 5. Set up and check your installation

```bash
git clone https://github.com/jdemeul/wafel && cd wafel && git switch -c real-data 827e594
python -m venv .venv && . .venv/bin/activate          # Python 3.10 or later
pip install -e '.[dev]'
python -m pytest -q -m "not slow"                      # must pass before anything else
wafel simulate --genome mini --purity 0.6 --n-subclonal 2 --ccfs 0.3 --seed 2 --prefix sim --outdir sim/
wafel fit --bins sim/sim.bins.tsv.gz --hap sim/sim.hap.tsv.gz --genome mini --prefix sim --outdir sim/
```

The last command must report purity 0.600 and ploidy 2.37. `containers/Dockerfile` pins
the versions the test suite ran against; it has never been built. You also need
`samtools` for the mixtures. Record the versions of everything you use.

## 6. What has never been exercised

These are the places I expect trouble, in the order I would look.

1. **`wafel count` on a real BAM.** It has only read small synthetic BAMs. Unknown: speed
   and memory on records that carry qualities and kinetics tags (the estimate is 8 to 10
   minutes per 7 million alignments on one core), CRAM input, supplementary alignments at
   real rearrangements, and the HP/PS tags exactly as LongPhase writes them. Check
   `count_qc.json` before believing anything downstream.
2. **The noise the simulator lacks.** Replication timing, mapping artefacts in repeats
   and segmental duplications, reference bias. wafel has no replication-timing
   correction; the only protection is a 3% minimum depth deviation (`margin_r`). False
   subclonal calls that rest on depth alone are the result most likely to be worse than
   simulated (simulated: one false segment in 3 of 48 clonal genomes).
3. **The phasing assumptions.** The model assumes phase sets do not interleave and that
   switch errors are clean flips. `phaselets.tsv.gz` and the middle panel of the profile
   plot show both.
4. **Purity 1.** Cell lines sit at the edge of the purity range. Tumour-only at purity 1,
   LOH regions have no heterozygous sites at all and must come out flagged `het_desert`
   with `n_min = 0`. This path failed once during development.
5. **Ploidy choice.** In simulation a subclone in half of the cells is reported as a
   doubled genome, and doubled genomes without odd copy numbers are reported halved.
   Both are flagged. On every real sample, record the rank of the accepted solution in
   `solutions.tsv`.
6. **The purity restarts** (added last, flag `purity_restart`). Fixed 95 fits and broke 3
   over 572 simulated genomes. Tuned on simulations only.
7. **The Nextflow module and the container.** Written to LRSomatic's conventions, never
   run.

## 7. Variants to run on every real sample

Count once per BAM, then run `wafel fit` on the count tables for each variant: a fit
takes seconds, so this is cheap. Keep every `run.json`.

```bash
wafel count --bam T.haplotagged.bam --vcf phased.vcf.gz --reference ref.fa --threads 8 --prefix T --outdir counts/
wafel count --bam N.bam            --vcf phased.vcf.gz --reference ref.fa --threads 8 --prefix N --outdir counts/
wafel fit --bins counts/T.bins.tsv.gz --hap counts/T.hap.tsv.gz --qc counts/T.count_qc.json \
          [--normal-bins counts/N.bins.tsv.gz] [--breakpoints severus.vcf.gz] [--config variant.json] \
          --prefix T_default --outdir fit/default/
```

| Variant | Setting | Question it answers |
|---|---|---|
| `default` | none | What a user gets |
| `no_restarts` | `{"purity_restarts": []}` | Do the restarts help or harm on real data? Report every sample where purity moves by more than 0.02 |
| `conservative` | `{"clonal_rule": "interval", "clonal_multiplicity": "bh", "seg_penalty": 1.0}` | How many subclonal calls survive the strict rule of version 0.1.0? |
| `no_breakpoints` | omit `--breakpoints` | What do the SV calls add, above all for homozygous deletions? |
| `tumour_only` | its own count, from a BAM haplotagged with the tumour's own phased VCF (an LRSomatic tumour-only run); no `--normal-bins` | Does the answer hold without a normal? |

## 8. Stages

Stop after each stage, write its part of the report and send Jonas the headline before
you start the next.

### Stage 0: first contact (one sample, about an hour)

COLO829, tumour-only first, then matched. Run `wafel count`, then `wafel fit`. Record
wall time and peak memory of the count.

| Quantity | Where | Simulated | Report before going on if |
|---|---|---|---|
| Tagged fraction of molecules | `count_qc.json`, `run.json` (`qc`) | about 0.95 | below 0.8 |
| Phase-set N50 | `run.json` (`phasing`), `phaselets.tsv.gz` | 0.4 Mb | below 150 kb |
| Depth overdispersion `kappa` | `run.json` (`noise`) | 1.05 to 1.15 | above 1.5 |
| Allelic overdispersion `phi_b` | `run.json` (`noise`) | 1.0 | above 1.2 |
| Phase sets that overlap on one chromosome | `phaselets.tsv.gz` | none | more than 1% of tagged molecules |
| Segments flagged `het_desert` or `roh` | `segments.tsv` | few, long | many short ones |
| Depth waves | profile plot, top panel | 1% | visible, tracking large domains |
| Warnings | `run.json` (`warnings`) | none | any |

The limits in the last column are mine, set where the later stages would stop testing
what they are meant to test. They are reasons to report and ask, not pass marks. Look at
the three plots yourself (profile, sunrise, lattice) and describe what you see in two or
three sentences each.

### Stage 1: cell lines with known answers

COLO829 and HCC1395, each matched and tumour-only, all variants of section 7.

| Measure | How |
|---|---|
| Purity and ploidy against the published values | `solutions.tsv`, rank 1 |
| Rank of the published solution, and the flags of rank 1 | `solutions.tsv` |
| Share of the genome with the published (major, minor) | on a 10 kb grid, as `genome_metrics` in `benchmarks/wbench/evaluate.py` does |
| Breakpoints against the COLO829 SV truth set | within 10 kb, and within 1 Mb as the simulations did (`BP_TOL`, `boundary_metrics`) |
| Tumour-only: LOH regions flagged `het_desert` with `n_min = 0` | `segments.tsv` |
| Every subclonal call: position, size, states, fraction, interval, whether it rests on depth only | `segments.tsv` (`call`, `phased`, `b`, `r`) |
| The same sample in ASCAT, Wakhan and SAVANA | their own outputs, same BAMs |

A subclonal call in a cell line is not automatically false: lines drift, and the SEQC2
authors analysed subclones in HCC1395. Where a second, independent sequencing run of the
same line exists (PacBio has released COLO829 on two chemistries), a call that returns
with the same states and fraction is probably biology, and one that does not is probably
noise. For depth-only calls, check whether they follow replication timing.

Write down which file you used as the truth profile for each line, its build and its
version. This choice decides every number in this stage.

### Stage 2: purity titration in silico

Mix tumour and normal reads to tumour-cell fractions c = 0.9, 0.7, 0.5, 0.4, 0.3, 0.2.
The mixing must account for ploidy. With mean depths D_T and D_N, tumour ploidy psi_T and
a target total depth D:

```
k   = D / (c * psi_T + 2 * (1 - c))        # depth per chromosome copy per unit of cells
s_T = c * k * psi_T / D_T                   # fraction of tumour reads to keep
s_N = (1 - c) * k * 2 / D_N                 # fraction of normal reads to keep
```

Both fractions must be at most 1; if not, lower D. Use `samtools view -s SEED.FRACTION`,
then `samtools merge` and index (commands in `docs/REAL_DATA_VALIDATION.md`, section 2).
Both BAMs must be haplotagged against the same phased VCF from the normal, so that tags
agree after mixing. For the tumour-only variant the mixture needs its own variant calling
and phasing; do that for c = 0.7 and 0.4 only.

Expect fitted purity linear in c, constant ploidy and the same integer profile at every
c. Report the c at which each of these breaks, and the flags there. A fit counts as
correct when purity is within 0.05 and ploidy within 0.2 of the truth, as in the
simulations.

### Stage 3: subclonal copy number with known fractions

This is the experiment that tests the central claim on real reads.

Pick a set of chromosomes X. Mix at cell fraction c genome-wide, but on X let only a
fraction f of the tumour cells be tumour and replace the rest by normal reads. With the
same k as in stage 2:

```
on X:       s_T = (c * f) * k * psi_T / D_T      s_N = (1 - c * f) * k * 2 / D_N
elsewhere:  s_T = c * k * psi_T / D_T            s_N = (1 - c) * k * 2 / D_N
```

Using one k keeps depth physically consistent between X and the rest. Every clonal
alteration on X then behaves as present in a fraction f of tumour cells, the others
being 1+1.

- **Grid:** f in {0.1, 0.2, 0.3, 0.5, 0.7}, c in {0.4, 0.7}, D = 30 and 60 if the data
  allow. Choose X so that 5 to 15% of the genome is subclonal, and write down why those
  chromosomes.
- **Control:** the stage 2 mixture at the same c and D. Any subclonal call there that
  was not in the pure sample is a false positive.
- **Proper two-state truths** are segments whose tumour state is one step from 1+1
  (2+1, 1+0, 2+0, 2+2). Score detection, the pair of states, the fraction and whether
  the 95% interval covers f with `event_metrics` in `benchmarks/wbench/evaluate.py`;
  build the truth table in the format of the simulator's `truth_segments.tsv`.
- **Other states** (3+1 and beyond) mix states that are not neighbours, which wafel does
  not model. They should be flagged `complex`; compare only the averages `n_maj`, `n_min`.
- **One deliberate failure:** make one mixture with f = 0.5 over about a third of the
  genome, to see whether real data reproduce the doubled-genome solution.

Report the simulated figure next to each real one. For orientation, simulated at 30x to
60x with the true purity: 97% of events found from 20% of cells and 5 Mb; 31% at 10% of
cells; 95% intervals covering the truth in 86 to 89% of exact calls.

### Stage 4: lab cohorts (only when Jonas says so)

Tumours with matched short-read Battenberg profiles or multi-region sampling. Compare
purity and ploidy, the subclonal share of the genome and per-segment states.
Disagreements inform in both directions: look at the profile and lattice plots before
believing either caller. Everything from this stage stays on the lab's systems; only
aggregate figures that identify no patient go into the report, and nothing into the
repository.

### Stage 5, optional: container and Nextflow module

Build the image from `containers/Dockerfile`, set the container names in
`nextflow/modules/local/wafel/main.nf`, and run the module inside LRSomatic on one cell
line. Report whether the outputs equal those of the command-line run.

## 9. What to hand back

On the branch `real-data`:

```
validation/real/
  REPORT.md          # headline first, then one section per stage
  LOG.md             # manual interventions, dated, with reasons
  workflow/          # the mixtures and runs as a Nextflow DSL2 workflow, containers and versions pinned
  config/            # the variant JSON files
  results/           # small tables only: one row per sample and variant; cell lines only
  figures/
```

`REPORT.md` opens with at most ten lines: what held, what broke, what you recommend.
Each stage section gives its table, the failures with one example each, and what you
could not do. Close with the decisions for Jonas, each with the evidence and your
recommendation. `docs/REAL_DATA_VALIDATION.md`, section 5, lists what each kind of
finding should lead to.

Questions the report should be able to answer:

- Do false subclonal calls stay rare on real depth, or does depth need a
  replication-timing correction before depth-only calls can be trusted?
- Is 3% the right minimum depth deviation?
- When the first solution is wrong, where is the right one ranked, and which flag was set?
- Do the purity restarts earn their place on real data?
- How does wafel compare with ASCAT, Wakhan and SAVANA on the same BAMs?
- What does counting cost in time and memory for a 30x genome?

## 10. Reporting to Jonas

He is the PI and has little time. Lead with the result and its number, in a few lines;
tables over prose; British spelling. Tell him at once, without waiting for a stage to
end, when something needs patient data, when a rule in section 2 stands in the way, when
a bug changes results, or when a batch will cost more than agreed.

## 11. Reference

**Outputs of a run** (`{prefix}.` before each): `segments.tsv` (the calls; `call`,
`n_maj1`, `n_min1`, `frac1`, `n_maj2`, `n_min2`, `frac2`, `frac1_lo`, `frac1_hi`, `flags`),
`solutions.tsv` (ranked purity and ploidy with flags), `alternatives.tsv`,
`phaselets.tsv.gz`, `run.json` (versions, config, QC, noise, timings, warnings),
`profile.png`, `sunrise.png`, `lattice.png`. Counting writes `bins.tsv.gz`, `hap.tsv.gz`
and `count_qc.json`.

**Options that matter here:** `--het-source {tumour,normal}` says in which sample the
phased variants were called (default `normal` with a normal BAM, as LRSomatic does);
`--breakpoints` takes a Severus, SAVANA or Sniffles VCF or a BED; `--purity` with
`--ploidy` fixes the solution; `--config FILE.json` sets any threshold; `--sex`;
`--genome`; `--tag-mode {auto,tags,vcf}`.

**Public data and truth sets**

- COLO829 and COLO829-BL, PacBio Revio HiFi, aligned to GRCh38 (directory
  `/public/revio/2023Q2/COLO829` on PacBio's download server), and further
  tumour-normal releases, including HCC1395 and a second COLO829 chemistry: all linked
  from https://www.pacb.com/connect/datasets
- COLO829 somatic SV truth set with copy-number alterations: Valle-Inclan et al., Cell
  Genomics 2022, doi:10.1016/j.xgen.2022.100139; files at
  https://zenodo.org/records/7515830
- HCC1395 and HCC1395BL reference samples and call sets (SEQC2): Fang et al., Nat
  Biotechnol 2021, doi:10.1038/s41587-021-00993-6; data descriptor Zhao et al., Sci Data
  2021, doi:10.1038/s41597-021-01077-5

Check each link and the build of each file before use; take purity, ploidy and the
profile from these sources, not from memory.
