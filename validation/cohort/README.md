# wafel on a patient cohort: tools

The protocol is `docs/HANDOFF_COHORT.md`. Read its rules first: sample-level data stay
where the cohort is held, and only the folder written by `cohort.py aggregate` leaves,
after `cohort.py check` and a reading by the data steward.

| File | What it is |
|---|---|
| `cohort.py` | `manifest` (run codes, hold-back, key), `collect` (per-sample and per-pair tables, local), `aggregate` (the eleven tables and the report), `check` (no id, code, path or position in the aggregate folder) |
| `samples.example.csv` | The columns of the samples file, with invented rows |
| `../../tests/test_cohort_tools.py` | Tests, on simulated fits and on a synthetic cohort |

## The samples file

Written by the data steward; never read by an agent. One row per tumour sample.

| Column | Needed | Content |
|---|---|---|
| `sample` | yes | The lab's own id. Replaced by a run code (`S001`, in random order) in everything else |
| `patient` | no | The lab's own patient id; samples of one patient are compared (T8) and stay in one set. Empty: every sample its own patient |
| `group` | no | A coarse label, for example the tumour type. Groups under 5 are merged in the output |
| `tumour_bam`, `phased_vcf` | yes | LRSomatic output: haplotagged tumour BAM and the phased VCF |
| `normal_bam`, `breakpoints`, `sex` | no | Normal BAM, SV calls (Severus, SAVANA or Sniffles VCF), `XX` or `XY` |
| `to_bam`, `to_vcf` | no | The same tumour from a tumour-only LRSomatic run, for the tumour-only comparison (T7) |
| `ortho_caller` | no | Name of another caller or assay, as it should appear in the report (`battenberg`, `ascat`, `array`) |
| `ortho_format`, `ortho_segments` | no | `battenberg` (`*_subclones.txt`), `ascat` (`*.segments.txt`) or `tsv` (`chrom start end total`, optional `major minor subclonal`), and the file |
| `ortho_purity`, `ortho_ploidy` | no | That caller's purity and ploidy |
| `path_purity` | no | The pathologist's estimate of the tumour cell fraction, 0 to 1 |

## Layout that `collect` expects

```
FITS/{run}/{variant}/{run}_{variant}.run.json
FITS/{run}/{variant}/{run}_{variant}.segments.tsv
```

with `variant` one of `default`, `v020`, `no_refit`, `no_allowance`, `timing`,
`tumour_only`. A run without a `default` fit is counted as failed. The readers for
Battenberg and ASCAT files were written from the column names of those formats and
tested on small files written by hand: try them on the cell-line outputs of round 1 in
the rehearsal.

## Disclosure rules in `aggregate`

No cell describes fewer than 5 samples (`<5`, and `>` for a count within 5 of its
total); quartiles from 10 samples, 5th and 95th percentile from 20; groups under 5
merged; three significant digits; no run code, id, path or genomic position. Changing
`MIN_N`, `N_QUARTILES` or `N_TAILS` downwards is a change of the protocol and needs
Jonas's word.
