# Real count tables: check D1

Scripts that run on the count tables of the undiluted COLO829 and HG008 lines (tumour
and normal, BAM tags, `wafel count` of 0.2.0). The tables themselves stay outside the
repository.

- `d1_check.py`: check D1 of `docs/dev/PLAN_0.3.md`. Fits both lines matched, without an
  SV file, with the wafel source tree given by `--src` and an optional `--config`, and
  compares the subclonal calls with those of 0.2.0 on the cluster
  (`validation/real/results/stage1_subclonal_calls.tsv`). With `--targets` it counts the
  megabases of the target set still called subclonal (`T_gate_share`: the plan asks for
  0.5 or less per line). Two fits, a few minutes.

      python benchmarks/realcounts/d1_check.py --src . --counts COUNT_TABLES \
          --old-calls validation/real/results/stage1_subclonal_calls.tsv \
          --targets benchmarks/realcounts/d1_targets.tsv --label NAME --outdir OUT [--config JSON]

- `d1_targets.tsv`: the target set, fixed before any fit with new code (plan, amendment
  of 23 December, night): megabases 0.2.0 called subclonal on clonal truth, split into
  `depth_only`, `towards_half` and `other`.
- `diagnose_counts.py` and `diagnosis_0.2.0.txt`: the looks at the count tables behind
  the revised design of WP3 and WP4.

D1 is reported, never tuned on.
