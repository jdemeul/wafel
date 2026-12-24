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
