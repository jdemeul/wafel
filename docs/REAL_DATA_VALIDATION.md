# Real-data validation plan

Nothing in this repository has been run on a real BAM. The simulations in
`docs/VALIDATION.md` share the caller's model, so they show that the implementation does
what the model says, not that the model fits HiFi tumour data. This is the plan to find
out, in the order that gives the most information per CPU hour. Patient data stays on
the lab's systems; steps 1 to 3 need only public cell lines.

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
