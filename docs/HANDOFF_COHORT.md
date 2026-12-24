# Handoff: wafel on a patient cohort, local only

Written 24 December 2026 for the agents on the cluster and for the lab member who
releases the results. Owner: Jonas Demeulemeester. This is stage 4 of the first plan and
E11 of `docs/HANDOFF_REAL_DATA_0.3.md`, written out. **Nothing here starts without
Jonas's go in his own words, naming the cohort.**

## 1. The job in one paragraph

Run wafel on a cohort of patient tumours and bring back one small folder of aggregate
tables that says how wafel behaves on real tumours: whether the two cell lines it was
built on are typical, how its versions differ, how it agrees with other data where that
exists, and whether tumour-only can be trusted. No sample-level data leaves the system
that holds the cohort, and the agent that does the work does not read any.

## 2. What this can and cannot show

| It can show | It cannot show |
|---|---|
| Whether the noise that 0.3.0 assumes (6% switched labels, the depth wave) is typical. The two constants were set from COLO829 and HG008 | Sensitivity or specificity. There is no truth |
| How wafel behaves at real purity: stroma, a growing tumour against a resting normal | Which caller is right where two disagree. Another caller is not truth |
| How often defaults and 0.2.0 settings give another purity or ploidy, and how often a fit is flagged | Anything about a single patient. No result is given for fewer than 5 samples |
| Tumour-only against the matched fit of the same tumour, at real purities | |
| Agreement with short-read callers, arrays or pathology, where the cohort has them | |

So the result is a description and a set of signals (section 8), not gates. Round 2 on
the cell lines decides the release; this decides whether its conclusions carry over.

## 3. Rules

The rules of `docs/HANDOFF_REAL_DATA.md`, section 2, hold. For patient data, added:

1. **Jonas confirms the governance, nobody else.** Whether the cohort's consent and
   approvals cover method development, and where its data may be processed, is his to
   say. Do not judge it yourself and do not start on an assumption.
2. **Everything is processed where the data already are.** No BAM, VCF, count table,
   wafel output, plot or log is copied to another system. Count tables are sample-level
   data here: they are derived from germline variants.
3. **The agent works blind.** Your own context is not on the lab's systems: what you
   read is sent to the model provider. So you do not open, print, list or search
   anything at sample level: not the samples file, the manifest or the key, not the
   cohort's folders, not a BAM, VCF or count table, not a wafel output, not a log of a
   sample's run, not `per_sample.tsv` or `per_pair.tsv`. You start fixed scripts and read
   three things only: exit codes, the trace of the workflow by run code (section 7),
   and the aggregate folder after its release (section 9).
4. **wafel's own outputs identify samples.** `run.json` holds the command line and the
   input paths, and file names carry the prefix. Nothing from an output folder is copied
   anywhere.
5. **Only the aggregate folder leaves**, made by `validation/cohort/cohort.py`, after
   its `check` has passed and the data steward has read it. It goes to Jonas. Whether it
   goes anywhere else (a chat, the repository, a paper) is his decision each time.
6. **Nothing from the cohort goes into the repository**: no aggregate, no count, no
   name of the cohort, no path. Work in a directory outside the clone.
7. **No tuning, and a third held back.** No setting is changed on what the cohort
   shows. `cohort.py manifest` holds back a third of the patients; they are not run
   until Jonas asks, so that a change the cohort suggests can be tested on tumours wafel
   has not been looked at on.
8. **If a step cannot be done blind, stop.** Say which step and why. The data steward
   does it by hand or Jonas decides. Rule 3 is his alone to relax, in his own words and
   for a named kind of file.

Rule 3 is a rule, not a barrier, when the agent runs under the account that owns the
data. Where the cluster allows it, the steward keeps the samples file and the key in a
directory that the agent's session cannot read.

## 4. Who does what

| Who | Does |
|---|---|
| Jonas | Names the cohort, confirms the governance, answers section 5, receives the aggregate folder |
| Data steward (a lab member Jonas names) | Writes the samples file, runs `cohort.py manifest`, keeps the key, looks at failures and at single samples where needed, reads the aggregate folder and releases it |
| Agent | Builds and rehearses the workflow on the cell lines, starts the runs, runs `collect`, `aggregate` and `check`, reports from the released aggregate folder |

## 5. Ask Jonas before anything

- Which cohort, and does its governance cover method development on this system?
- Who is the data steward?
- Which other data exist per tumour: short-read Battenberg or ASCAT, an array profile,
  a pathology estimate of purity? Tumour-only LRSomatic output next to the matched one?
  More than one sample of a patient?
- Who starts the runs: the agent through the scheduler, or the steward with the agent's
  scripts?
- Core-hour budget.
- Has round 2 fixed the configuration (DR1 to DR3)? If not, only stage A runs (section 8).

## 6. Set-up and rehearsal on public data

Use the frozen commit of round 2 and write it into your log. Then rehearse everything on
the round 1 material, which is public cell-line data, before any patient file is touched:

1. Treat the 50 mixtures of round 1 as a mock cohort: a samples file with invented ids,
   the published profile as the "other caller", the stored tumour-only counts, two
   mixtures of one line as "one patient".
2. Run every step of section 7 on it, with the same commands you will use later.
3. Every table of the template must come out filled, `check` must pass, and `check` must
   fail when you plant an id, a run code or a path in the folder.
4. The rehearsal's aggregate folder may go into the repository
   (`validation/cohort/rehearsal/`): it is the example of what a cohort run returns.

Tools: `validation/cohort/cohort.py` with its tests (`tests/test_cohort_tools.py`), and
`validation/cohort/README.md` for the columns of the samples file and the layout of the
fits. The workflow is yours to write, as an extension of `validation/real/workflow/`:

- one count of the tumour with `--tag-mode vcf` and one with `--tag-mode tags`, one of
  the normal, and where the manifest has tumour-only inputs, one tumour-only count;
- fits: `default`, `no_refit`, `no_allowance` (and `timing` if a track is used) on the
  vote counts, `v020` on the tags counts, `tumour_only` with default settings and no
  normal; settings from `validation/real/config/0.3/`;
- every process tag, file name and published folder by run code, never by a name or
  path of the manifest; fits published as `FITS/{run}/{variant}/{run}_{variant}.*`;
- only rows of the manifest with `set` equal to `main`;
- a trace with the fields `name, status, exit, realtime, peak_rss, attempt` only, and
  the console output of the workflow sent to a local file that you do not read
  (Nextflow prints commands and paths when a process fails);
- a table `costs.tsv` (`run, step, wall_s, peak_gb`) made from the trace.

## 7. The run

```bash
# steward, once; SEED is theirs and stays with the key
cohort.py manifest --samples samples.csv --out-manifest LOCAL/manifest.tsv --out-key KEYDIR/key.tsv --seed SEED

# agent or steward; console output to a local file
nextflow run cohort.nf --manifest LOCAL/manifest.tsv --fits LOCAL/fits ... > LOCAL/nextflow.log 2>&1

cohort.py collect   --manifest LOCAL/manifest.tsv --fits LOCAL/fits --costs LOCAL/costs.tsv \
                    --out-samples LOCAL/per_sample.tsv --out-pairs LOCAL/per_pair.tsv
cohort.py aggregate --samples LOCAL/per_sample.tsv --pairs LOCAL/per_pair.tsv --outdir LOCAL/aggregate
cohort.py check     --aggregate LOCAL/aggregate --manifest LOCAL/manifest.tsv --key KEYDIR/key.tsv
```

`check` is run by the steward if the key is out of the agent's reach.

When a run fails you see a run code and an exit status in the trace, nothing else.
Report "run S…, step, exit status" to the steward, who reads the local log. Do not open
the log, and do not rerun with more output to your own console. A run that keeps failing
is left out; `aggregate` counts it under "no default fit".

## 8. What is measured, fixed before any run

`cohort.py aggregate` writes eleven tables and one report from them. The template is the
code: no table is added, and no free text.

| Table | Content | Stage |
|---|---|---|
| T0 cohort | Numbers of runs, patients, with and without a normal, by depth and by group, fits and comparisons made | all |
| T1 noise | Quantiles of depth, tagged fraction, phase-set N50, `kappa`, `phi_b`, `sigma_wave`, `flip_frac_est`, megabase GC slope and variance, beside the two cell lines | A |
| T2 limits | Samples beyond each first-look limit, and with `flip_frac_est` above the assumed 0.06 or under half of it | A |
| T3 flags | Fits with each solution flag, per variant; samples with `one_phase_set`, `complex` or `het_desert` segments | A |
| T4 variants | Default against `v020`, `no_refit`, `no_allowance`: purity and ploidy agree, ploidy doubled or halved, share of the genome with the same total copy number, megabases called subclonal | A |
| T5 subclonal | Share of the genome called subclonal, per variant | A |
| T6 other data | Against each other caller, for default and `v020`: purity within 0.05 and 0.10, ploidy class, share with the same total and the same alleles, overlap of subclonal megabases; against pathology purity | B |
| T7 tumour-only | Tumour-only against the matched fit of the same tumour, by matched purity (under 0.4, 0.4 to 0.7, 0.7 or more) | C |
| T8 repeats | Samples of one patient against each other | D |
| T9 cost | Fit time, count time and memory, by depth | all |
| T10 signals | The five signals below | all |

Stage A needs only wafel and can run before round 2 has fixed the configuration; say in
the report which configuration `default` was. Stages B to D wait for it. If the defaults
change afterwards, refit `default` from the same counts.

Disclosure rules, built into the script: no cell describes fewer than 5 samples; a count
under 5 is written `<5`, one within 5 of its total `>`; quartiles need 10 samples, the
5th and 95th percentile 20; groups under 5 are merged; values have three significant
digits; no run code, id, path or genomic position appears. Where parts add up to a shown
total a hidden count can be worked out, and no result is given for such a part.

Signals. The limits are mine, set here before any cohort has been run. They are reasons
to look and ask, not pass marks, and none is computed from fewer than 10 samples.

| Signal | Raised when | It would mean |
|---|---|---|
| S1 | Over 25% of matched samples are beyond a first-look limit | The two cell lines were not typical; T2 says in what |
| S2a | `flip_frac_est` is above 0.06 in over 25% | The allowance for switched labels is too small for typical tumours: expect false subclonal calls and fractions that run low |
| S2b | `flip_frac_est` is under 0.03 in over 25% | The allowance is too generous: fractions run high, small subclones are missed |
| S3 | Default and `v020` disagree on purity or ploidy in over 10% | The changes move fits, not only subclonal calls; the steward looks at which |
| S4 | Tumour-only agrees with matched in under 80% at a matched purity of 0.7 or more | Tumour-only is not usable even at high purity |
| S5 | Agreement with the other caller is more than 10 points lower for default than for `v020` | The changes of 0.3.0 harm on real tumours |

A raised S2a or S2b is the case for estimating the label error per sample. That would
be a change to wafel, tested on the held-back third.

## 9. Release

1. `check` passes. It prints which file fails and why, never the string it found.
2. The steward reads the twelve files of the aggregate folder and confirms to Jonas in
   writing that they hold nothing at sample level.
3. The folder goes to Jonas.
4. Only then does the agent read the folder and write its summary for Jonas: what T1
   and T2 say about the cell lines, the signals, what could not be run. No numbers that
   are not in the folder.

Per-sample tables, fits, counts, the manifest and the logs stay where they are, under
the cohort's own rules for storage and deletion. The key stays with the steward.

## 10. What to hand back

- To Jonas, outside the repository: the released aggregate folder and the summary.
- In the repository, on your branch: the workflow, the rehearsal's aggregate folder, and
  a log of what was done that names no cohort, no sample and no path. Changes to
  `cohort.py` in their own commits with tests; the disclosure rules are not loosened.

## 11. What I expect, so that it can be proved wrong

- `sigma_wave` is larger than in the cell lines, where tumour and normal both grow. A
  growing tumour against blood or resting tissue should show the largest waves.
- Defaults and `v020` mostly agree on purity and ploidy and differ in megabases called
  subclonal.
- Tumour-only agrees with matched at high purity and fails below about 0.5.
- In heavily rearranged tumours many segments are `complex`, and doubled against halved
  solutions are the common disagreement with other callers.

Limits of the design: the cohort is one centre's and one library protocol's; samples
with another caller's profile are not a random part of it; and the held-back third
shares both.
