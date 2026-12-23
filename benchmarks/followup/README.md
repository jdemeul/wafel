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

## Purity under a heavy subclonal burden: restarts of the refinement

With a third of the genome in subclonal copy-neutral LOH (benchmark V4), fitted purity was about 0.79 for a
true 0.70. `purity_restart_experiment.py` simulates and segments the 364 genomes of benchmark V1, V2, V3, V4
and V6 once, then runs the fit alone with and without restarts (`Config.purity_restarts`). Table:
`purity_restarts.csv`, one row per genome and setting.

What the genomes showed before any fix: the grid search lands at the biased purity under every version; a
refit started at the truth stays at the truth; a refit started 0.05 below the biased purity goes to the
truth. The refit is sound but local: at the biased purity the clonal anchors fail the clonality test and are
left out of it.

| experiment | genomes | fits correct, no restarts | fits correct, restarts | genomes restarted | false subclonal Mb, no restarts | false subclonal Mb, restarts |
|---|---|---|---|---|---|---|
| V1 clonal (48 aberrant, 24 flat) | 72 | 47 | 47 | 0 | 6 | 6 |
| V2 random hg38 tumours | 60 | 53 | 53 | 1 | 619 | 594 |
| V3 a third of the genome at one cell fraction | 160 | 99 | 124 | 55 | 5,187 | 1,523 |
| V4 phasing experiment | 24 | 13 | 24 | 12 | 1,638 | 410 |
| V6 added noise | 48 | 46 | 48 | 14 | 299 | 79 |

Events detected with the fitted purity and ploidy: V3 927 to 999 of 1,600; V4 198 to 197 of 216; V6 144 of 144
both ways. Fitted purity more than 0.05 from the truth: V3 61 to 35 genomes, V4 11 to 0, V6 2 to 0, V2 7 both
ways (those are lattice jumps, not purity shifts; two of the 61 sit at 0.05 to rounding, and the benchmark
report counts 59). One fit got worse: a gain on a 2+1 background in 20% of
cells at purity 0.4, purity 0.42 to 0.47. Seven restarted fits are still wrong, all in V3 at true purity 0.4:
six on a wrong lattice (fitted ploidy 1.5 to 2 times the truth) and the one just named.

Two earlier forms of the rule were rejected on the same genomes:

- Least subclonal genome, no feasibility step: 20 fits fixed, 6 broken. The broken ones moved to a lower
  purity at which the large subclone reads as the clone; the clonal LOH segments then need negative copy
  numbers. Hence "feasibility first".
- Counting a segment as off the lattice only if it is called subclonal (significant and beyond the minimum
  deviations): V3 detection fell from 927 to 742 events, because a small purity shift lets weak events slip
  inside the margins and that counted as a gain. Hence the count on significance alone.

Fit time over the 364 genomes rose from 241 to 328 s (two cores). The rule was developed on these genomes,
which are also the benchmark's, so the benchmark is not an independent test of it.

### Held-out genomes

`purity_restart_experiment.py --holdout` repeats the comparison on 208 genomes that played no part in
choosing the rule or its constants. Table: `purity_restarts_holdout.csv`.

- `new_seeds`: the V3 and V4 designs with replicate numbers 2 and 3, hence new seeds (184 genomes).
- `new_designs`: V4-type genomes (nine 20 Mb subclonal gains or copy-neutral LOH, six phase-set N50 values)
  at purity 0.5 and 0.85 with cell fractions 0.15, 0.25 and 0.4 (24 genomes).

| set | genomes | fits correct, no restarts | fits correct, restarts | genomes restarted | purity error > 0.05, no restarts | with restarts | false subclonal Mb, no restarts | with restarts |
|---|---|---|---|---|---|---|---|---|
| V3 designs, new seeds | 160 | 99 | 126 | 55 | 58 | 33 | 5,033 | 1,911 |
| V4 designs, new seeds | 24 | 13 | 24 | 11 | 10 | 0 | 1,564 | 406 |
| V4-type, new purities and cell fractions | 24 | 5 | 21 | 17 | 18 | 3 | 1,476 | 263 |

Over the 208 genomes the restarts fixed 56 fits and broke 2; events detected with the fitted purity and
ploidy went from 914 to 985 of 1,600 (V3 designs) and stayed at 199 and 199 to 198 of 216. The gain on the
benchmark genomes (39 fixed, 1 broken of 364) therefore holds on genomes the rule had not seen, and on two
purities and three cell fractions it was not tuned for. The simulator is the same, so this says nothing
about real tumours.

The two broken fits show two ways in which a restart can do harm:

- **It can make a doubled candidate look more parsimonious** (gain in 70% of cells, purity 0.7, 30x). Without
  restarts the doubled candidate had the smaller distance (0.027 against 0.029) but 54% of the genome
  subclonal, and the tie-break for the less subclonal solution chose the truth. Restarted, that candidate
  moved from purity 0.63 to 0.83, where 23% of the genome is subclonal against 32% for the truth, and it is
  reported (ploidy 4.45 for a true 2.31; flags `purity_restart;ambiguous`).
- **It can shift a good fit by one step** (gain on a 2+1 background in 10% of cells, purity 0.7, 30x): purity
  0.716 to 0.766, after which 21% of the genome is called subclonal where none was. The fit broken on the
  benchmark genomes is of the same kind (gain on 2+1, 20% of cells, 0.42 to 0.47). Fewer segments differ
  significantly from the lattice at the new purity, which is what the rule counts, but more of them differ
  by more than the minimum deviations. A guard that refuses a restart which raises the fraction called
  subclonal is the obvious candidate; it has not been tried, so as to keep these genomes held out.

Still wrong with restarts in the new designs: two gain genomes reported doubled (one unflagged, at N50
10 kb and purity 0.85: purity 0.40, ploidy 4.55 for 0.85 and 2.18) and one copy-neutral LOH genome at N50
10 kb fitted at purity 0.99 for 0.85. In the V3 designs, 24 of the 34 wrong fits are the doubled solutions
of the half-of-cells design, as in the benchmark.


## The parsimony tie-break may not raise the ploidy (gate R1 of 0.3.0)

`ranking_rule_experiment.py` fits the cached segments of the 364 benchmark genomes and the
208 held-out genomes of the restart experiment under the three values of
`Config.parsimony_tiebreak`: `any` (0.2.0), `down` (the default of 0.3.0: only a solution
whose ploidy is at most 1.25 times the leader's may be moved forward) and `off`. One
process, 62 minutes for the 1,716 fits. Table: `ranking_rule.csv`, one row per genome and
setting. With `any`, purity, ploidy, flags and false subclonal megabases equal those of
the `restarts` rows of `purity_restarts.csv` and `purity_restarts_holdout.csv` in all 572
genomes, so `any` is 0.2.0.

| genomes | n | right, any | right, down | right, off | rule fired, any | rule fired, down |
|---|---|---|---|---|---|---|
| V1 clonal | 72 | 47 | 47 | 47 | 0 | 0 |
| V2 random hg38 | 60 | 53 | 53 | 53 | 0 | 0 |
| V3 a third at one fraction | 160 | 124 | 124 | 119 | 5 | 5 |
| V4 phasing | 24 | 24 | 24 | 24 | 0 | 0 |
| V6 added noise | 48 | 48 | 48 | 48 | 0 | 0 |
| V3 designs, new seeds | 160 | 126 | 126 | 123 | 4 | 3 |
| V4 designs, new seeds | 24 | 24 | 24 | 24 | 0 | 0 |
| V4-type, new purities and fractions | 24 | 21 | 22 | 22 | 1 | 0 |
| all | 572 | 467 | 468 | 460 | 10 | 8 |

A fit is right when purity is within 0.05 and ploidy within 0.2. R1 (right fits with
`down` not fewer than with `any` in each set) holds in every row.

The rule fired in 10 of 572 genomes with `any`. Eight are the design "copy-neutral LOH in
30% of the cells" moving to the lower, true ploidy: all 8 are right with the rule and none
without it, and `down` makes the same 8 moves. The other two moved to about twice the
ploidy:

- `hd_006` (gain, cell fractions 0.15, 0.25 and 0.4, purity 0.5): with `any` purity 0.324
  and ploidy 4.40 (wrong), with `down` 0.497 and 2.19 (right, flagged `ambiguous`). This
  is the held-out fit that the restarts broke (see above).
- `h3_096` (copy-neutral LOH in 30% of the cells, purity 0.4): wrong both ways, ploidy 4.09
  with `any` and purity 0.289, ploidy 3.11 with `down` (flagged `ambiguous;mostly_subclonal`);
  the false subclonal genome goes from 0.8 to 260 Mb, which is the whole difference in the
  false megabases of the new-seed V3 set (1,911 to 2,170 Mb).

Without the tie-break (`off`) 8 right fits are lost and the false subclonal genome of V3
rises from 1,523 to 2,886 Mb, so the rule stays, restricted.
