# Workflow for stages 2 and 3 (matched)

Mixes tumour and normal reads at set fractions, counts, fits every variant and scores.

```bash
bin/make_truth.py --fai hg38.fa.fai --outdir truth \
    --colo829-zip COLO829_somaticSV_copynumber.zip --chain hg38ToHg19.over.chain.gz \
    --colo829-ascat ascat.segments.txt --colo829-wakhan integer_profile.bed \
    --hg008-bed GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed

nextflow run main.nf -profile apptainer,slurm --samples samples.csv --reference hg38.fa --truth truth --outdir results
```

`make_truth.py` needs numpy and pandas. Its docstring names the public files.

| File | Content |
|---|---|
| `assets/samples.example.csv` | Columns of the sample sheet. BAMs haplotagged against one phased VCF of the normal, with `.bai`; VCF with `.tbi` |
| `assets/mixtures.csv` | The 50 mixtures: 12 dilutions, 6 controls, 32 with subclones. `s_tumour` and `s_normal` are the fractions of reads kept; the normal for the fit is made of the reads above `normal_cut`, which no mixture contains |
| `assets/variants.csv` | The variants; settings are in `../config` |
| `environment.yml` | wafel 827e594 and its dependencies, pinned |

- `--only 'HG008_c0.7_D20_f0(.5X)?'` runs the mixtures whose id matches.
- The work directory holds the mixed BAMs, up to about 60 GB each. Put it on scratch and delete it afterwards.
- samtools runs in a container, wafel in a conda environment: there is no published wafel image yet.
- `switch_rate` needs commit b527b40, which is not published.

**Tested** with Nextflow 25.04.8 on one compute node: HG008 at purity 0.7 and 20x, without subclones and with f = 0.5, all five variants (2.9 core hours). The segments, solutions and alternatives of
the 10 fits are identical to those of the report. `score.py` on all stage 3 fits and the matched dilutions gives the tables in `../results`. The full set, COLO829, the `slurm` profile and Docker were not run through the workflow.

**Not in here:** tumour-only calling and phasing, panels, het filters, the dilutions with the full normal, the undiluted lines and the other callers.
