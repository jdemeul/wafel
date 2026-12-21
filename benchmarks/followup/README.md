# Why the 0.2.0 defaults changed

wafel 0.1.0 detected a single-copy gain in 10% of tumour cells (purity 0.7, 30x) in 4 of 30 simulated
events of 10 to 40 Mb. A short-read caller with statistical phasing such as Battenberg has about ten times
more allele-informative counts per Mb and should do better, so the question was whether the gap was the
data or the method. Four experiments, 10 simulated genomes each (`followup_experiment.py`;
tables `detection.csv`, `false_positives.csv`):

1. Clonality rule x phasing x segmentation variant (gains at 5 to 20% of cells).
2. Sweep of the pass-2 segmentation penalty (0.25 to 1.0), with false positives on 12 clonal genomes.
3. Copy-neutral LOH at 5 and 10% of cells.
4. A regular 500 kb grid of candidate breakpoints, to see whether long phase sets were limited by candidates.

Columns: `phasing` is `reads_400kb` (read-based phase sets, N50 400 kb), `scaffold_ideal` (10 Mb phase sets,
no wrong joins) or `scaffold_10pc_err` (10 Mb, about one wrong join per ten 400 kb blocks); `segvar` is the
segmentation variant (`joint_pX` = joint depth + haplotype segmentation at seg_penalty X, `baf_only`,
`depth_only`, `joint_trueBP` = true event edges supplied as candidates, `grid_pX`); `rule` is `interval`
(0.1.0), `min_dev` (Battenberg's rule, the 0.2.0 default) or `no_margin`.

Findings, for gains in 10% of cells with read-based phasing (detected of 30):

| | detected | false subclonal calls, 12 clonal genomes |
|---|---|---|
| 0.1.0 defaults (interval rule, penalty 1.0) | 4 | 0 |
| Battenberg's rule only | 6 | 0 |
| penalty 0.5 only | 8 | 0 |
| both (the 0.2.0 defaults) | 19 | 0 |
| both, penalty 0.35 | 27 | 10 segments, 16 Mb |

Joint segmentation beat depth-only and BAF-only (26, 15 and 4 of 30 at 15% of cells); BAF-only also merged
a balanced 2+2 region into its 1+1 neighbour. Clean 10 Mb phase sets helped copy-neutral LOH at 10% of cells
(16 to 24 of 30 at penalty 1.0) but added little once the penalty was halved, and wrong joins removed most
of the benefit: pass 2 gives every atom its own orientation, so long phase sets are barely used until an
orientation model with a switch probability exists. With 10 events per cell, differences of 3 to 4 events
are noise. The simulator has no systematic allelic bias, so the false-positive cost is a lower bound.

## What that cost, and the look-elsewhere correction

The table above saw no false call in 12 clonal genomes (purity 0.7, 30x). The full benchmark, which also
covers purity 0.3 to 0.9, 60x, matched normals and noisier depth, did: clonal genomes with a false
subclonal segment went from 1 of 48 to 7 of 48. `false_calls_experiment.py` takes this apart on the 72
purely clonal genomes of benchmark V1 and V6, and measures detection on the 1,600 designed events of V3
(true purity and ploidy supplied). Tables: `clonal_false_calls.csv`, `clonal_false_segments.csv`,
`events_detection.csv`, `events_false_calls.csv`.

| clonality rule | seg_penalty | multiplicity | false subclonal segments, 72 clonal genomes | events detected of 1,600 | of 320 at 10% of cells | false segments outside events, 160 genomes |
|---|---|---|---|---|---|---|
| interval (0.1.0) | 1.0 | BH | 1 (1 genome, 0.3 Mb) | 1,045 | 36 | 7 |
| interval | 0.5 | BH | 3 (3 genomes, 2.6 Mb) | not run | | |
| min. deviation | 1.0 | BH | 4 (4 genomes, 7.0 Mb) | not run | | |
| min. deviation | 0.5 | BH | 21 (15 genomes, 37.1 Mb) | 1,298 | 107 | 80 |
| min. deviation | 0.5 | look-elsewhere only | 10 (9 genomes, 19.9 Mb) | 1,285 | 104 | 26 |
| **min. deviation** | **0.5** | **look-elsewhere, then BH (0.2.0 default)** | **5 (5 genomes, 7.8 Mb)** | **1,275** | **100** | **15** |
| min. deviation | 0.5 | same, factor of a 2.9 Gb genome | 1 (1 genome, 3.4 Mb) | 1,261 | 92 | 9 |

What the 21 false segments were: all short (0.2 to 4.1 Mb, median 1.5 Mb); 12 rested on depth alone
(depth 5 to 9% off, haplotype fraction within 0.01 of the clonal state, or no haplotype information), 8 on both tracks, 1 on the
haplotype fraction alone; 3 straddled a true breakpoint between two clonal states that the segmentation
had not placed; 10 were in the two depth-wave conditions of V6. The two changes interact: the lower penalty
lets local depth fluctuations through as segments, and the minimum-deviation rule accepts what the interval
rule would have absorbed in its margins.

The p-value of such a segment is selected: the segmentation put a segment of that length where the data
deviated most, out of roughly (genome length / segment length) places. Benjamini-Hochberg over the final
segments does not know this. `clonal_multiplicity = "scan_bh"` multiplies each p-value by that factor
before Benjamini-Hochberg, so a short segment needs proportionally more evidence. It removed 16 of the 21
false segments and kept 230 of the 253 events gained over 0.1.0.

The five that remain: two segments that straddle an unplaced true breakpoint (one of them the single false
call of 0.1.0), one correctly delimited 3.4 Mb LOH segment whose depth is 5% low after GC correction (its raw depth is
about 30% below its neighbours; with the noise redrawn under five other seeds the ratio was 0.99 to 1.01), one 0.4 Mb segment under ten
times the phase-switch rate, one 1.8 Mb segment under three times the depth-wave amplitude.

Caveat on genome size: the factor uses the tested length of the sample, and the simulated genomes are
smaller than a human genome (228 Mb and 474 Mb). The last row applies the factor of 2.9 Gb instead:
14 fewer events of 1,600. Benchmark V2 uses full-size genomes.
