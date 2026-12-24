# Log, round 2 (wafel 0.3.0rc1)

**Frozen commit under test: `64e41a99eae3a768d38ed95c3550b6cef042f583`** (`dev-0.3`, 24 December 2026).

- 2026-12-24: scoring frozen: `validation/real/workflow/bin/score.py` as in round 1 (commit 3e3f866, sha256 starts 5c7bf77a40e6dee5).
- 2026-12-24: Python 3.12.2 and the package versions of round 1 (numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, pysam 0.24.1, numba 0.68.1, matplotlib 3.11.2), in an environment of its own; the 0.2.0 one is untouched.
- 2026-12-24: all count tables of round 1 are on disk (undiluted, dilutions, stage 3 with the BAM's tags and with the read vote, tumour-only); nothing had to be rebuilt.
- 2026-12-24, E0: the 66 tables are listed by `scripts/make_tables.py`; the comparison is `scripts/g0.py`, committed before the first fit.
- 2026-12-24, deviation: E0 was started before all questions of section 4 were answered, since it depends on none of them (2 jobs).
- 2026-12-24, deviation: no separate agents yet. E0 has no choice of samples, windows or seeds in it.
- 2026-12-24, installation: 16 of 17 test files pass. `test_systematic.py::test_switches_at_0_2_0_values_reproduce_0_2_0` fails on rounding: calls differ from the stored reference by up to 6e-9 (allowed: relative 1e-9, absolute 1e-12), solutions by up to 5e-5. On this hardware 0.2.0 itself differs from the reference by the same amounts, and 0.3.0rc1 at the 0.2.0 settings equals 0.2.0 bit for bit. The test was not changed; proposed for the report: a looser tolerance. The mini-genome check gives the line of the handoff.
- 2026-12-24, deviation: the handoff says the tests must pass; E0 was started on the evidence above.
- 2026-12-24, **E0, G0 met**: 66 of 66 fits, purity, ploidy and subclonal megabases without any difference, all 66 segment tables identical; no tie was resolved differently. 0 failed, 1.0 core hour. Table: `results/e0_g0.tsv`.
- 2026-12-24: `score.py` on the stored fits gives the 0.2.0 column of section 8.1 for G1: 2 of 2, 11 of 12, 32 of 38.
- 2026-12-24, approved by Jonas: E1, E2, E4 on the chromosomes of X, E5 and E6 from stored counts, about 8 jobs and 22 core hours, cap 35.
- 2026-12-24, deviation: the fits run through batch scripts of the round 1 kind, not through the workflow; same command line, one process per fit.
- 2026-12-24, E4: windows drawn by `windows/pick_windows.py` (seed 20261224, truth tables only) and committed with `scripts/score_windows.py` before the first E4 fit; nobody chose them by hand. All three sets lie on X, as X2 does not exist yet; windows of different sets overlap in places, so the sets are not independent.
- 2026-12-24, E5: the track is the hg38 replication timing table distributed with Battenberg, mean of its 15 cell lines in 10 kb bins, column `timing`; chromosomes 1 to 22 and X.
- 2026-12-24: `scripts/gates.py` committed before any 0.3.0rc1 fit was scored; on the stored 0.2.0 fits it gives the 0.2.0 column of section 8.1 for G1 to G6.
- 2026-12-24, E1, E2, E4, E5, E6 done: 946 fits, 0 failed; with scoring and a rerun of 95 fits 8 jobs, 16.4 core hours (approved: 35).
- 2026-12-24, rule 11: gates recomputed by a separate agent from the fit outputs with its own code, without sight of `gates.py` or its output: same verdicts. 95 random fits rerun: identical.
- 2026-12-24, E4: two HG008 windows lie in centromeric sequence (`results/windows_callable.tsv`), found after scoring. The windows were not redrawn; both readings are in the report. Proposal: ask for 90% usable bins in the normal when windows are drawn for X2.
- 2026-12-24: `scripts/readings.py` and `scripts/undiluted_classes.py` were written after the gates had been read; they decide nothing.

## 2026-12-24, E3: plan, written before any run
- Approved by Jonas ("Run E3"): about 32 jobs, 85 core hours.
- Seeds 2 and 3: the 38 stage 3 mixtures (`e3/mixtures_seeds.csv`), new fixed normal per seed. X2, seed 1: 30 mixtures (`e3/mixtures_X2.csv`) on the round 1 base tables and normals. All counted twice, `--tag-mode tags` and `vcf`, with 0.3.0rc1.
- X2 comes from `scripts/pick_x2.py`, a fixed rule that reads the truth tables and the usable bins of the normal, no fit: COLO829 chr3 chr16 chr18 (14.5% of the known genome; 2+0, 2+2, 2+1), HG008 chr1 chr19 chr20 (9.8%; 2+0, 1+0, 2+1). The handoff has the referee both choose X2 (section 11) and take no part in choosing (rule 11); a rule without choice serves both. The usable-bin condition is added because of the two dead windows of E4.
- Pilot: one round 1 mixture (seed 1, HG008 0.7 at 20x, f 0 and 0.3) rebuilt; the tables must be identical to round 1 for both tag sources, else nothing else starts.
- Fits: `default`, `no_refit`, `switch`, `fixed` on both tag sources, `v020` on tags: 954.
- `scripts/gates_e3.py` committed before any E3 fit; with the seed 1 tables in place of every part it gives the seed 1 figures of the interim report.
- Pilot passed: the 8 tables (f 0 and 0.3, tags and vote, bins and hap) are identical to round 1.
- 6 of 22 mixing jobs failed between 13:24 and 13:27 with "No such file or directory" while writing the mixed BAM to scratch, on two nodes; other jobs on the same nodes and in the same minutes finished. No table of a failed step was kept. The six were resubmitted with one retry per mix and with finished tables skipped; same seeds and fractions. The four jobs waiting behind them were cancelled by the scheduler and submitted again.
- E3 done: 22 mixing jobs' worth of tables complete, 954 fits, 0 failed, 95 random fits rerun and identical. 85.1 core hours including the failed jobs (approved: about 85).
- `scripts/rules_pooled.py` was written after the output of `gates_e3.py` had been read. It adds no choice: `gates_e3.py` read the rules on stage 3 only, the handoff (section 10) asks for all mixtures of E1 to E4. On that pooling DR1 and DR3 go different ways in the two lines, so the interim recommendations for them are withdrawn.
- E3, rule 11: gates, flips and pooled rules recomputed by the separate agent from the raw fits: same verdicts. It found that `rules_pooled.py` left E4 out of the DR1 megabases (other column name); corrected, the script now stops on missing values.
- E3, found after scoring: X2 holds COLO829 chr18 and parts of HG008 chr20, which are called subclonal in unplanted controls. X2 was not redrawn. Proposal: draw chromosomes from truth tables and from the controls of another seed.
- 2026-12-24, correction: COLO829 chr18 was put to Jonas as an open question, but the round 1 report had already matched it (with 1p and 10p) to a published subclone. `scripts/g2_known_subclone.py` was written after the gates had been read; it gives G2 without chr18 as a second reading and decides nothing.
- 2026-12-24, decided by Jonas ("Keep it in"): COLO829 chr18 stays in the truth table. No table or gate changes.
- 2026-12-24, decided by Jonas, replaces the line above: COLO829 chr18 is left out of the clonal truth. `make_truth.py` blanks chr18 from 9.9 Mb (6,057 bins with truth, all 2+1; nothing else changes). All fits scored again with `score.py` unchanged; the old tables stay beside the new ones. No verdict changes. The planted fractions and true ploidies of the mixtures are untouched. `g2_known_subclone.py` is superseded and removed.
- 2026-12-24, decided by Jonas: `covariate_refit` stays on (DR1). It is the default already, no code changes.
- 2026-12-24, asked by Jonas: a choice of tag source from the data. `scripts/tag_choice.py` with its six rules was committed (f6a7fce) before any result; one job, 0.2 core hours. No default was changed.
- 2026-12-24, decided by Jonas: the BAM's tags are the haplotype source for now (DR3). All runs from here use `--tag-mode tags`. The choice per sample is not built here; it goes to the building agent as a suggestion (`SUGGESTIONS.md`).
- 2026-12-24, E4 on X2, before any fit: windows drawn by `windows/pick_windows.py` with the same seed, the truth without chr18, and at least 90% usable bins per window (the X windows come out unchanged without that option). No 2+1 window: COLO829 chr18 is out and no 2+1 run was drawn in HG008. `scripts/gates_e4.py` committed with them; on X it gives the 54 and 59 of 81 of the first report. One job, about 4 core hours, tables from E3 (BAM tags), base mixtures of round 1.
- 2026-12-24, E4 on X2 done: 240 fits, 0 failed, 24 random fits rerun and identical, one job, 4.5 core hours. G8 recounted with separate code: same.
