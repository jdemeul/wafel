# wafel 0.3.0, WP1: log of the simulator calibration

Changes to the simulator's real-like settings and the reason for each, in the order they
were made. Plan: `docs/dev/PLAN_0.3.md`, section 2. Results: `benchmarks/realike/CALIBRATION.md`.

## 23 December 2026

**Defaults.** The new parameters of `simulate.simulate` (`tag_burst_rate_per_mb`,
`tag_burst_len`, `tag_burst_flip`, `timing_sd`, `timing_corr_bp`) are off by default and
draw from their own random streams. Bins, hap, normal and truth tables of five benchmark
tasks (V1 tumour-only and matched, V2, V3, V8 matched) are identical to those of commit
827e594 (`benchmarks/realike/check_defaults.txt`).

**Definitions fixed before any calibration** (`benchmarks/wbench/phasing_stats.py`): a
100 kb window of one phase set with 20 or more tagged molecules is mixed when the minority
label holds more than 10% of them; switches are majority changes between consecutive
windows of a phase set that are not mixed. The real-data report does not define "mixed";
10% is the cut it used for 500 kb pieces in the same analysis.

**Measured values, not changed:** switch rate 0.15 per Mb, `eps_tag` 0.010 (BAM tags) and
0.003 (read vote), `timing_sd` 0.027 and 0.008.

**First choice of the burst parameters (calibration as the plan specifies, not a change
after a missed target).** Length 50 kb and flip 0.5 (bursts scramble labels and should not
add switches, since the measured switch counts are the same with tags and vote). The rate
was set from a sweep on the two V9a `dev` genomes at purity 1 with timing 0.008
(`benchmarks/realike/calibration/sweep1.tsv`): mixed windows, tri / hypo, 1.0 / 1.0%
without bursts, 3.6 / 3.6% at 0.4 per Mb, 5.8 / 5.5% at 0.7, 7.4 / 7.5% at 1.0 (BAM-tag
error); with the vote's error 0.9 / 1.0% without bursts, 1.4 / 1.5% at 0.1, 2.3 / 2.3% at
0.2. Chosen: 0.75 per Mb for `real_tags` (target 5 to 7%) and 0.25 per Mb for
`real_vote` (target 2 to 3%). Timing correlation lengths as in the plan, 1.5 and 20 Mb.

**Iteration 1** (V9 and V10 `dev`, 0.2.0 caller; tables in the git-ignored
benchmarks/results_realike/iter1, not kept): T1 missed (clonal truth called subclonal at
purity 1 with `real_tags`: 0.43, 6.71, 1.91 and 5.77% for tri and hypo at timing 0.008 and
0.027; on the haplotype fraction 202.5 of 424.6 Mb); T2 missed narrowly (oracle mean error
-0.0181 in 2+0 over 69 events, -0.0188 in 2+1 over 52); T3 met (117 of 177, 66%); T4 missed
on `kappa` (52 of 64 genomes in range, median 1.066, minimum 1.034; `phi_b` 64 of 64).

**Exploration of the burst parameters against T1 and T2** (`benchmarks/realike/explore_bursts.py`,
`calibration/explore_genomes.tsv`, `calibration/explore_events.tsv`; V9a tri and hypo at purity 1
and timing 0.008, and four V9b genomes at purity 0.7, 30x). Settings (rate per Mb, mean
length, flip): A 0.75, 50 kb, 0.5 (the calibrated profile); B 0.2, 500 kb, 0.1; C 0.2, 1 Mb,
0.06; D 0.15, 2 Mb, 0.05; E 0.15, 1 Mb, 0.1; F 0.3, 200 kb, 0.2. Clonal truth called
subclonal at purity 1, tri / hypo: A 12.4 / 54.7 Mb, B 23.4 / 51.3, C 16.2 / 28.3, D 4.3 /
15.6, E 11.9 / 47.4, F 23.8 / 77.9; T1 needs 229 Mb or more in each. Mixed windows, tri /
hypo: A 6.8 / 5.7%, B 2.3 / 2.3%, C 1.3 / 1.3%, D 1.0 / 1.1%, E 1.8 / 2.2%, F 3.7 / 3.8%. Oracle mean
error of the fraction in 2+0 / 2+1: A -0.0175 / -0.0153, B -0.0100 / -0.0077, F -0.0134 /
-0.0129, the others weaker. No setting comes near T1, and A gives the largest bias, so the
profile was not changed. Long weak bursts, which shift the haplotype fraction of whole
segments without making windows mixed, produce fewer false calls than short strong ones,
not more: the segmenter does not split them out and their shift is under the 0.01 margin.

**23 December, night: instructions of the main session after the real counts** (plan
amendment of commit eb7c57f).

- New parameter `timing_gc_corr` (default 0; output then identical: check_defaults.txt, and
  a cached V9a genome with timing 0.027 was reproduced exactly). First implementation as
  the amendment worded it, GC coupled to the long (20 Mb) component only: the measured
  statistic (r between 1 Mb windows of log depth ratio and GC, centred within segments of
  5 Mb or more, `wbench/depth_stats.py`) on the two V9a hypo genomes at purity 1 with
  timing 0.027 was 0.25 and 0.19 at 0.6, 0.32 and 0.29 at 0.9; the target 0.38 to 0.58 was
  out of reach, because centring within segments removes most of a 20 Mb component.
  Changed to coupling the whole field (x = c timing_sd z + sqrt(1 - c^2) x, SD kept): 0.36
  and 0.36 at 0.7, 0.445 and 0.447 at 0.85 (slopes 0.66 and 0.68 per unit GC; real HG008
  0.48 and 0.69). Chosen 0.85 for the hypo genomes with timing 0.027 in V9a and V9b, 0 for
  tri. Table: `calibration/gc_corr_sweep.tsv`. The 26 affected cached genomes were deleted
  and simulated again.
- Phasing check by piece cut (`phasing_stats.minority_by_cut`), on the cached V9a `dev`
  genomes at purity 1 with `real_tags` and the profile as calibrated (tri 0.008, tri 0.027,
  hypo 0.008, hypo 0.027): uncut 4.31, 3.70, 3.90, 4.08%; 500 kb 3.76, 3.04, 3.30, 3.45%;
  50 kb 2.87, 2.47, 2.56, 2.66%; 10 kb 2.52, 2.18, 2.28, 2.37% (real COLO829 / HG008: 3.9 /
  5.6, 2.9 / 3.9, 1.5 / 2.2, 0.9 / 1.4). Uncut and 50 kb are inside the targets (3 to 6.5%,
  1.2 to 2.8%) as a Mb-weighted mean; the 10 kb share is about twice the real one, which
  says the tag error inside pieces (eps_tag 0.010 plus the burst mass) is higher in
  simulation than in the real counts. Phase-set lengths were therefore not changed. For
  orientation, simulated phase sets by tagged molecules (tumour at purity 1, tri, 30x):
  200 to 1,000 molecules 6,309 sets, median 0.22 Mb; 1,000 to 5,000: 1,422, 0.65 Mb; over
  5,000: 3, 2.0 Mb (real normals: 2,730 / 3,024, 2,106 / 1,687 and 127 / 25 sets): the
  simulated phase sets are more often short.
