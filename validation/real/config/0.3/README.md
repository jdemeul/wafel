# Variants for round 2 (wafel 0.3.0rc1)

One JSON file per setting of `docs/HANDOFF_REAL_DATA_0.3.md`, for `wafel fit --config`.

| File | Variant | What it switches |
|---|---|---|
| `default.json` | `default` | nothing |
| `v020.json` | `v020` | every new setting back to its 0.2.0 value. Count tables must come from `--tag-mode tags` |
| `no_refit.json` | `no_refit` | megabase GC and covariates within segments off |
| `no_allowance.json` | `no_allowance` | depth-wave and switched-label allowances off, `robust_pieces` off |
| `switch.json` | `switch` | phase switches inside phase sets, rate 0.15 per Mb; `flip_frac` is then 0.03 by itself |
| `tiebreak_any.json` | `tiebreak_any` | the tie-break of 0.2.0, which may raise the ploidy |

`../../workflow/assets/variants_0.3.csv` lists the variants for the workflow. Three of them
use `default.json` or `switch.json` with other arguments: `no_breakpoints` (no SV file),
`fixed` and `switch_fixed` (purity and ploidy given) and `timing` (`--covariates`). The
column `covariates` is new: the `FIT` process of `workflow/main.nf` does not read it yet
(handoff, experiment E5).
