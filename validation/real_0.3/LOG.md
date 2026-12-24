# Log, round 2 (wafel 0.3.0rc1)

**Frozen commit under test: `64e41a99eae3a768d38ed95c3550b6cef042f583`** (`dev-0.3`, 24 December 2026).

- 2026-12-24: scoring frozen: `validation/real/workflow/bin/score.py` as in round 1 (commit 3e3f866, sha256 starts 5c7bf77a40e6dee5).
- 2026-12-24: Python 3.12.2 and the package versions of round 1 (numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, pysam 0.24.1, numba 0.68.1, matplotlib 3.11.2), in an environment of its own; the 0.2.0 one is untouched.
- 2026-12-24: all count tables of round 1 are on disk (undiluted, dilutions, stage 3 with the BAM's tags and with the read vote, tumour-only); nothing had to be rebuilt.
- 2026-12-24, E0: the 66 tables are listed by `scripts/make_tables.py`; the comparison is `scripts/g0.py`, committed before the first fit.
- 2026-12-24, deviation: E0 was started before all questions of section 4 were answered, since it depends on none of them (2 jobs).
- 2026-12-24, deviation: no separate agents yet. E0 has no choice of samples, windows or seeds in it.
