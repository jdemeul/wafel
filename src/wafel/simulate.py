"""Read-level simulation of bulk long-read tumour sequencing (docs/DESIGN.md, 4.2).

No sequences are generated. Molecules are drawn per parental haplotype as a Poisson
process with lognormal lengths, clipped at copy-number breakpoints and assembly gaps
(as split alignments are), haplotagged through explicit het SNPs and phaselets, and
binned exactly as ``count.count_bam`` bins real alignments (DESIGN 4.1). The output
tables therefore have the schema of ``count`` (``schema.BINS_COLUMNS``,
``schema.HAP_COLUMNS``), plus truth tables.

Generative model, per chromosome
--------------------------------
1. Truth intervals = profile segments split at gaps and pseudo-autosomal boundaries.
   Within an interval haplotype h (parental A or B) has germline copies g_h and
   fraction-weighted tumour copies t_h, so its share of the sample is
   c_h = (1 - purity) g_h + purity t_h (in copy units).
2. Molecule midpoints of haplotype h arrive at rate depth_per_copy * c_h / E[L] per bp,
   multiplied by a per-bin artefact factor (fixed pattern x replication-timing-like
   wave x GC effect x optional gamma noise) evaluated at the bin of the midpoint, so
   the artefact acts on the molecule, as GC and mappability biases do. Midpoints are
   drawn over the interval extended by half the longest plausible read on each side
   and every molecule is clipped to the interval: each base of the interval is then
   covered at exactly the expected depth (stationary process), and a molecule cut by
   a breakpoint becomes a split alignment with weight = clipped / full length.
3. Molecules whose clipped midpoint falls in a low-mappability bin fail MAPQ with that
   bin's probability; they increment ``n_lowmapq`` only.
4. Het SNPs (Poisson, outside ROH deserts, only where the germline is heterozygous
   and, in tumour-only mode, only where the tumour's minor-haplotype fraction is high
   enough for a germline caller) are cut into phaselets; a molecule is tagged through
   the covered het nearest to its midpoint, using that het's phaselet and label
   orientation (random per phaselet, flipped after each switch error), with tag error
   ``eps_tag``.

Optional systematic errors (all off by default, so that the default output is unchanged)
--------------------------------------------------------------------------------------
5. Tag bursts (``tag_burst_rate_per_mb``, ``tag_burst_len``, ``tag_burst_flip``):
   stretches inside a phaselet in which each tagged molecule's label is flipped with
   probability ``tag_burst_flip`` (1 inverts the stretch, 0.5 scrambles it). Burst starts
   are uniform along the chromosome (a start outside every phaselet is dropped), lengths
   exponential with mean ``tag_burst_len`` or drawn from a table of (lo, hi, weight)
   classes (uniform within a class), ends clipped at the phaselet's end. A molecule is in a
   burst when the het it is tagged through is. The same bursts apply to the matched
   normal (they are errors of the phasing, which both samples share).
6. Timing field (``timing_sd``, ``timing_corr_bp``): a smooth multiplicative depth factor
   exp(x) on the tumour only, x the sum of two independent stationary AR(1) components
   per chromosome with correlation lengths ``timing_corr_bp`` and variance
   ``timing_sd**2 / 2`` each. It stands for replication timing and other structure that
   the matched normal does not share. With ``timing_gc_corr`` the field is correlated
   with GC averaged over 1 Mb (its SD is kept). The realised factor is returned per bin in
   ``truth_bins.timing``; ``timing_covariate`` makes a covariate track from it.
Both draw from their own random streams (derived from ``seed``). Bursts therefore change
labels only. The timing field changes molecule rates, so the draws of the main stream
that follow (molecules, and the hets and phaselets of later chromosomes) differ; the truth
table does not.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numba
import numpy as np
import pandas as pd
from scipy.signal import lfilter

from wafel.schema import BINS_COLUMNS, HAP_COLUMNS
from wafel.segment import PARS, is_sex_chrom

# --------------------------------------------------------------------------- #
# named constants
# --------------------------------------------------------------------------- #
#: germline callers do not emit het calls where the minor allele is rarer than this
#: in the sequenced sample, so in tumour-only mode such regions become het deserts
MIN_CALLABLE_MINOR_FRAC = 0.15
#: reads longer than this quantile of the length distribution are not simulated;
#: the truncation removes a 1e-7 tail and bounds the interval extension
_READ_LEN_QUANTILE_Z = 5.2
#: N50 of exponential lengths is 1.678 x their mean (median of a Gamma(2) / mean)
_EXP_N50_OVER_MEAN = 1.678
#: hets farther apart than this many mean read lengths are never linked by reads
_PHASE_LINK_MAX_READS = 2.0
#: ROH deserts: lognormal lengths with this median (bp) and log-sd
_ROH_MEDIAN_BP = 2_000_000
_ROH_LOG_SD = 0.7
#: synthetic GC track: mean, and (sd, correlation length in bp) of a fine and an
#: isochore-scale AR(1) component; clipped to a plausible range
_GC_MEAN = 0.41
_GC_COMPONENTS = ((0.025, 100_000), (0.03, 1_500_000))
_GC_RANGE = (0.25, 0.65)
#: GC response: factor exp(-strength * ((gc - optimum) / _GC_WIDTH)^2); the optimum is
#: above the genome mean so the curve is asymmetric over the observed range
_GC_OPTIMUM_TUMOUR = 0.47
_GC_OPTIMUM_NORMAL = 0.44
_GC_WIDTH = 0.1
#: the matched normal's GC strength relative to the tumour's (different libraries)
_GC_NORMAL_REL = 0.5
#: replication-timing-like wave: two sinusoids per chromosome with periods in this range
_WAVE_PERIOD_BP = (3_000_000, 9_000_000)
#: low-mappability runs: mean run length in bins, and range of the per-bin MAPQ-fail rate
_LOWMAP_RUN_BINS = 3.0
_LOWMAP_FAIL = (0.2, 0.95)
#: sub-streams of the seed for the optional systematic errors (module docstring, 5 and 6)
_STREAM_TIMING = 1
_STREAM_BURSTS = 2
_STREAM_COVARIATE = 3

#: Inverted stretches of haplotype labels measured in clonal LOH of real tumour counts
#: (COLO829 and HG008, 30x HiFi, BAM tags from LongPhase; 10 kb bins, pieces = phase set
#: by segment): (lo bp, hi bp, stretches per Mb), the mean of the two lines per length
#: class. Measured classes: one 10 kb bin; 20 to 30 kb; 40 to 100 kb; 110 to 300 kb; 0.3 to
#: 1 Mb; over 1 Mb (1 stretch in 1,000 in COLO829, none in HG008). The bounds are the
#: classes widened by half a bin, so that a stretch of that length covers that many bins.
#: Total 1.05 per Mb, of which 22 to 25% reach the edge of their piece (single switches).
STRETCH_CLASSES = (
    (5_000, 15_000, 0.585),       # 10 kb: 0.63 / 0.54 per Mb
    (15_000, 35_000, 0.23),       # 20 to 30 kb: 0.21 / 0.25
    (35_000, 105_000, 0.145),     # 40 to 100 kb: 0.14 / 0.15
    (105_000, 305_000, 0.066),    # 110 to 300 kb: 0.055 / 0.077
    (305_000, 1_000_000, 0.022),  # 0.3 to 1 Mb: 0.016 / 0.028
    (1_000_000, 2_000_000, 0.0005),  # over 1 Mb: 0.001 / 0
)
#: burst rates are the measured stretch rates times this factor, because the switches
#: (0.15 per Mb) make stretches of their own: chosen so that the simulated stretch rate
#: matches the measured 1.05 per Mb (benchmarks/realike/CALIBRATION.md)
_STRETCH_BURST_SCALE = 0.85
#: real_vote: rate of the short stretches (up to 30 kb), the one free parameter, set so that
#: 2 to 3% of 100 kb windows are mixed; the longer ones are errors of the phasing, which
#: the vote shares, and keep their measured rates
_VOTE_SHORT_SCALE = 0.0


def _stretch_profile(short_scale: float) -> tuple[float, tuple]:
    tab = tuple((lo, hi, r * _STRETCH_BURST_SCALE * (short_scale if hi <= 35_000 else 1.0))
                for lo, hi, r in STRETCH_CLASSES)
    return float(sum(r for _, _, r in tab)), tab


_TAGS_RATE, _TAGS_TABLE = _stretch_profile(1.0)
_VOTE_RATE, _VOTE_TABLE = _stretch_profile(_VOTE_SHORT_SCALE)

#: Phasing-error profiles of real 30x HiFi data (COLO829 and HG008, matched, clonal LOH of
#: the undiluted lines); pass as ``simulate(**profile)``.
NOISE_PROFILES: dict[str, dict] = {
    # haplotags written into the BAM by the phasing pipeline
    "real_tags": dict(
        switch_rate_per_mb=0.15,          # measured 0.12 to 0.16 switches per Mb
        eps_tag=0.010,                    # molecules against their own 10 kb bin: 0.77 and 1.07%
        tag_burst_rate_per_mb=_TAGS_RATE,  # inverted stretches, STRETCH_CLASSES
        tag_burst_len=_TAGS_TABLE,
        tag_burst_flip=1.0,               # stretches are whole inversions, not scrambles
    ),
    # wafel's own read vote over the phased VCF (--tag-mode vcf)
    "real_vote": dict(
        switch_rate_per_mb=0.15,          # measured 0.12 to 0.16 per Mb, as with the BAM's tags
        eps_tag=0.003,                    # minority inside wafel's pieces 0.2 and 0.3% with the vote
        tag_burst_rate_per_mb=_VOTE_RATE,  # stretches of 40 kb or more as measured; shorter ones
        tag_burst_len=_VOTE_TABLE,        # at _VOTE_SHORT_SCALE of their measured rate
        tag_burst_flip=1.0,
    ),
}
#: correlation lengths (bp) of the two timing components: a choice, not a measurement
TIMING_CORR_BP = (1_500_000, 20_000_000)
#: GC is averaged over this length before it is correlated with the timing field
#: (``timing_gc_corr``), the scale at which the real depth follows GC
_GC_SMOOTH_BP = 1_000_000


# --------------------------------------------------------------------------- #
# genomes
# --------------------------------------------------------------------------- #
# hg38 lengths; centromeres from the UCSC cytoband 'acen' bands (rounded). For the
# acrocentric chromosomes the whole short arm is treated as gap (it is mostly N).
_HG38 = [
    ("chr1", 248_956_422, 121_700_000, 125_100_000),
    ("chr2", 242_193_529, 91_800_000, 96_000_000),
    ("chr3", 198_295_559, 87_800_000, 94_000_000),
    ("chr4", 190_214_555, 48_200_000, 51_800_000),
    ("chr5", 181_538_259, 46_100_000, 51_400_000),
    ("chr6", 170_805_979, 58_500_000, 62_600_000),
    ("chr7", 159_345_973, 58_100_000, 62_100_000),
    ("chr8", 145_138_636, 43_200_000, 47_200_000),
    ("chr9", 138_394_717, 42_200_000, 45_500_000),
    ("chr10", 133_797_422, 38_000_000, 41_600_000),
    ("chr11", 135_086_622, 51_000_000, 55_800_000),
    ("chr12", 133_275_309, 33_200_000, 37_800_000),
    ("chr13", 114_364_328, 0, 18_900_000),
    ("chr14", 107_043_718, 0, 18_200_000),
    ("chr15", 101_991_189, 0, 20_500_000),
    ("chr16", 90_338_345, 35_300_000, 38_400_000),
    ("chr17", 83_257_441, 22_700_000, 27_400_000),
    ("chr18", 80_373_285, 15_400_000, 21_500_000),
    ("chr19", 58_617_616, 24_200_000, 28_100_000),
    ("chr20", 64_444_167, 25_700_000, 30_400_000),
    ("chr21", 46_709_983, 0, 13_000_000),
    ("chr22", 50_818_468, 0, 17_400_000),
    ("chrX", 156_040_895, 58_100_000, 63_800_000),
    ("chrY", 57_227_415, 10_300_000, 10_600_000),
]
_MINI = [(c, 60_000_000, 25_000_000, 28_000_000) for c in ("chr1", "chr2", "chr3", "chrX")]


def genome(name: str = "hg38") -> pd.DataFrame:
    """Chromosome table (chrom, length, cen_start, cen_end) of a named genome.

    ``"hg38"``: 22 autosomes, X and Y. ``"mini"``: chr1-3 and chrX of 60 Mb each with
    a 3 Mb centromeric gap at 25-28 Mb, for tests. The genome name is stored in
    ``df.attrs["name"]`` (used to look up pseudo-autosomal regions).
    """
    tables = {"hg38": _HG38, "mini": _MINI}
    if name not in tables:
        raise ValueError(f"unknown genome {name!r}; choose from {sorted(tables)}")
    df = pd.DataFrame(tables[name], columns=["chrom", "length", "cen_start", "cen_end"])
    df.attrs["name"] = name
    return df


def _genome_name(genome_df: pd.DataFrame) -> str:
    name = genome_df.attrs.get("name")
    if name is None:
        raise ValueError("genome_df has no attrs['name']; build it with simulate.genome()")
    return name


def _pars(genome_df: pd.DataFrame, chrom: str) -> list[tuple[int, int]]:
    return PARS[_genome_name(genome_df)].get(chrom.removeprefix("chr"), [])


def _germline(chrom: str, sex: str) -> tuple[int, int]:
    """Germline copies of parental haplotypes (A, B) outside the PARs."""
    kind = is_sex_chrom(chrom)
    if kind is None:
        return 1, 1
    if sex == "XX":
        return (1, 1) if kind == "X" else (0, 0)
    return (1, 0) if kind == "X" else (0, 1)


# --------------------------------------------------------------------------- #
# random truth profiles
# --------------------------------------------------------------------------- #
class _Track:
    """Piecewise-constant pair of integer copy numbers along one chromosome."""

    def __init__(self, length: int, a: int, b: int):
        self.edges = np.array([0, length], dtype=np.int64)
        self.a = np.array([a], dtype=np.int64)
        self.b = np.array([b], dtype=np.int64)

    def split(self, pos: int) -> int:
        """Ensure ``pos`` is an edge; return its index."""
        i = int(np.searchsorted(self.edges, pos))
        if i < len(self.edges) and self.edges[i] == pos:
            return i
        k = i - 1
        self.edges = np.insert(self.edges, i, pos)
        self.a = np.insert(self.a, k, self.a[k])
        self.b = np.insert(self.b, k, self.b[k])
        return i

    def span(self, s: int, e: int) -> slice:
        i0, i1 = self.split(s), self.split(e)
        return slice(i0, i1)


def _arms(row) -> list[tuple[int, int]]:
    arms = []
    if row.cen_start > 0:
        arms.append((0, int(row.cen_start)))
    arms.append((int(row.cen_end), int(row.length)))
    return arms


def _draw_region(rng, genome_df, chroms, weights, p_arm, len_range) -> tuple[str, int, int]:
    """A whole arm (probability p_arm) or an interstitial region of log-uniform length."""
    ci = rng.choice(len(chroms), p=weights)
    row = genome_df.set_index("chrom").loc[chroms[ci]]
    arms = _arms(row)
    alen = np.array([e - s for s, e in arms], float)
    s, e = arms[rng.choice(len(arms), p=alen / alen.sum())]
    if rng.random() < p_arm:
        return chroms[ci], s, e
    lo, hi = len_range
    hi = min(hi, e - s)
    lo = min(lo, hi)
    length = int(np.exp(rng.uniform(np.log(lo), np.log(hi))))
    start = int(rng.integers(s, e - length + 1))
    return chroms[ci], start, start + length


def random_profile(
    rng: np.random.Generator,
    genome_df: pd.DataFrame,
    *,
    n_clonal: int = 20,
    n_subclonal: int = 6,
    ccfs: tuple[float, ...] = (0.3,),
    wgd: bool = False,
    p_arm: float = 0.5,
    sex: str = "XX",
    n_amp: int = 2,
    homdel: bool = True,
    focal_len: tuple[float, float] = (500_000, 40_000_000),
    subclonal_len: tuple[float, float] = (3_000_000, 40_000_000),
) -> pd.DataFrame:
    """Random truth copy-number profile.

    Clonal events (``n_clonal``) are gains (+1), losses (-1) and copy-neutral LOH of one
    parental haplotype over a whole arm (probability ``p_arm``) or an interstitial
    region of ``focal_len``; plus ``n_amp`` focal amplifications (+3..+8 copies,
    0.3-3 Mb) and, if ``homdel``, one homozygous deletion (0.1-1 Mb); losses (clonal
    and subclonal) never take a region to zero total copies, so that deletion is the
    only (0,0) region and ``homdel=False`` means none. With ``wgd`` all
    copy numbers are doubled at a random point of the event sequence, so events after
    it create odd states. Subclonal events (``n_subclonal``, CCFs cycled from ``ccfs``,
    non-overlapping) change one haplotype by one copy, relative to the clonal state, in
    a fraction CCF of tumour cells; lengths ``subclonal_len`` or whole arms.

    Returns columns chrom, start, end, cn_a1, cn_b1, frac1, cn_a2, cn_b2, frac2 (state 1
    has the larger cell fraction; clonal rows have NaN state 2 and frac2 = 0).
    Events on the Y chromosome are not generated.
    """
    if sex not in ("XX", "XY"):
        raise ValueError("sex must be 'XX' or 'XY'")
    gname = _genome_name(genome_df)
    tracks: dict[str, _Track] = {}
    for row in genome_df.itertuples():
        a, b = _germline(row.chrom, sex)
        tr = _Track(int(row.length), a, b)
        for s, e in PARS[gname].get(row.chrom.removeprefix("chr"), []):
            sl = tr.span(s, min(e, int(row.length)))
            tr.a[sl], tr.b[sl] = 1, 1
        tracks[row.chrom] = tr
    ev_chroms = [c for c in genome_df.chrom if is_sex_chrom(c) != "Y"]
    lens = genome_df.set_index("chrom").loc[ev_chroms].eval("length - (cen_end - cen_start)")
    w = (lens / lens.sum()).to_numpy()

    def apply(kind: str, chrom: str, s: int, e: int):
        tr = tracks[chrom]
        sl = tr.span(s, e)
        a, b = tr.a[sl], tr.b[sl]
        hap = int(rng.integers(2))
        x, y = (a, b) if hap == 0 else (b, a)  # x: the haplotype changed
        if kind in ("loss", "cnloh") and np.all(x == 0):
            x, y = y, x
        if kind == "gain":
            x += 1
        elif kind == "loss":
            # never take a region to zero total copies: apart from the one explicit
            # focal homozygous deletion, no viable clone is nullisomic over Mb
            x -= ((x > 0) & (x + y > 1)).astype(x.dtype)
        elif kind == "cnloh":
            y += x
            x[:] = 0
        elif kind == "amp":
            x += int(rng.integers(3, 9))
        elif kind == "homdel":
            x[:] = 0
            y[:] = 0

    events = []
    kinds = rng.choice(["gain", "loss", "cnloh"], size=n_clonal, p=[0.4, 0.4, 0.2])
    for k in kinds:
        events.append((str(k),) + _draw_region(rng, genome_df, ev_chroms, w, p_arm, focal_len))
    for _ in range(n_amp):
        events.append(("amp",) + _draw_region(rng, genome_df, ev_chroms, w, 0.0, (300_000, 3_000_000)))
    if homdel:
        events.append(("homdel",) + _draw_region(rng, genome_df, ev_chroms, w, 0.0, (100_000, 1_000_000)))
    order = rng.permutation(len(events))
    wgd_at = int(rng.integers(0, len(events) + 1)) if wgd else -1
    for i, ei in enumerate(order):
        if i == wgd_at:
            for tr in tracks.values():
                tr.a *= 2
                tr.b *= 2
        apply(*events[ei])
    if wgd_at == len(events):
        for tr in tracks.values():
            tr.a *= 2
            tr.b *= 2

    # subclonal events, non-overlapping
    sub: list[tuple[str, int, int, int, int, float]] = []  # chrom, s, e, hap, delta, ccf
    for i in range(n_subclonal):
        ccf = float(ccfs[i % len(ccfs)])
        for _attempt in range(200):
            chrom, s, e = _draw_region(rng, genome_df, ev_chroms, w, p_arm * 0.5, subclonal_len)
            if all(c != chrom or e <= s2 or s >= e2 for c, s2, e2, *_ in sub):
                break
        else:
            raise RuntimeError("could not place non-overlapping subclonal events")
        tr = tracks[chrom]
        sl = tr.span(s, e)
        hap = int(rng.integers(2))
        delta = 1 if rng.random() < 0.5 else -1
        cur = tr.a[sl] if hap == 0 else tr.b[sl]
        other = tr.b[sl] if hap == 0 else tr.a[sl]
        if delta < 0 and np.any((cur == 0) | (cur + other < 2)):
            # a loss must leave at least one copy everywhere (no subclonal nullisomy)
            if np.all((other > 0) & (cur + other >= 2)):
                hap = 1 - hap
            else:
                delta = 1
        sub.append((chrom, s, e, hap, delta, ccf))

    rows = []
    for chrom, tr in tracks.items():
        edges = tr.edges
        sub_c = [x for x in sub if x[0] == chrom]
        cuts = np.unique(np.concatenate([edges] + [[x[1], x[2]] for x in sub_c]).astype(np.int64))
        for s, e in zip(cuts[:-1], cuts[1:]):
            k = int(np.searchsorted(edges, s, side="right") - 1)
            a, b = int(tr.a[k]), int(tr.b[k])
            ev = [x for x in sub_c if x[1] <= s and e <= x[2]]
            if not ev:
                rows.append((chrom, int(s), int(e), a, b, 1.0, np.nan, np.nan, 0.0))
                continue
            _, _, _, hap, delta, ccf = ev[0]
            a2, b2 = (a + delta, b) if hap == 0 else (a, b + delta)
            if ccf > 0.5:
                rows.append((chrom, int(s), int(e), a2, b2, ccf, a, b, 1.0 - ccf))
            else:
                rows.append((chrom, int(s), int(e), a, b, 1.0 - ccf, a2, b2, ccf))
    prof = pd.DataFrame(rows, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1",
                                       "cn_a2", "cn_b2", "frac2"])
    return _merge_profile(prof)


def _merge_profile(prof: pd.DataFrame) -> pd.DataFrame:
    """Merge adjacent rows with identical states."""
    keys = ["cn_a1", "cn_b1", "frac1", "cn_a2", "cn_b2", "frac2"]
    vals = prof[keys].fillna(-1).to_numpy()
    same = np.r_[False, (prof.chrom.to_numpy()[1:] == prof.chrom.to_numpy()[:-1])
                 & (prof.start.to_numpy()[1:] == prof.end.to_numpy()[:-1])
                 & np.all(vals[1:] == vals[:-1], axis=1)]
    grp = np.cumsum(~same)
    out = prof.groupby(grp, sort=False).agg(
        chrom=("chrom", "first"), start=("start", "first"), end=("end", "last"),
        **{k: (k, "first") for k in keys})
    return out.reset_index(drop=True)


# --------------------------------------------------------------------------- #
# simulation
# --------------------------------------------------------------------------- #
@dataclass
class SimResult:
    """Simulated count tables (as ``count`` produces) and truth."""

    bins: pd.DataFrame
    hap: pd.DataFrame
    normal_bins: pd.DataFrame | None
    truth_segments: pd.DataFrame
    """Profile split at gaps' edges / PARs, with germ_a, germ_b, n_maj1, n_min1, n_maj2,
    n_min2 (major = haplotype with more fraction-weighted tumour copies), and the
    expected r (relative to the autosomal median, as ``normalise`` scales it), b
    (major-haplotype fraction) and fa (parental-A fraction)."""
    truth_phaselets: pd.DataFrame
    """chrom, start, end, ps, flipped (True when H1 is parental B at the phaselet start)."""
    params: dict
    truth_switches: pd.DataFrame = field(default_factory=pd.DataFrame)
    """chrom, pos, ps of simulated switch errors (labels flip from pos to phaselet end)."""
    truth_bins: pd.DataFrame = field(default_factory=pd.DataFrame)
    """Per-bin artefacts: chrom, start, end, fixed (shared fixed-pattern factor),
    f_tumour / f_normal (total multiplicative rate factors, genome mean 1; NaN without a
    normal) and fail_p (MAPQ-fail probability); with ``timing_sd`` > 0 also timing (the
    realised timing factor, mean 1 over bins with valid sequence; already in f_tumour)."""
    truth_bursts: pd.DataFrame = field(default_factory=pd.DataFrame)
    """chrom, start, end, ps of simulated tag bursts (empty without them)."""


def _ar1(rng, n: int, sd: float, corr_bins: float) -> np.ndarray:
    phi = np.exp(-1.0 / max(corr_bins, 1e-9))
    e = rng.normal(0.0, sd * np.sqrt(1 - phi**2), n)
    x0 = rng.normal(0.0, sd)  # stationary initial state
    return lfilter([1.0], [1.0, -phi], e, zi=[phi * x0])[0]


@numba.njit(cache=True)
def _depth_by_bases(starts, ends, bin_size, n_bins):
    """Aligned bases per bin of intervals [start, end)."""
    out = np.zeros(n_bins, dtype=np.float64)
    for i in range(starts.shape[0]):
        s = starts[i]
        e = ends[i]
        b = s // bin_size
        while s < e:
            be = (b + 1) * bin_size
            stop = e if e < be else be
            if b < n_bins:
                out[b] += stop - s
            s = stop
            b += 1
    return out


def _intervals(prof_c: pd.DataFrame, length: int, gaps: list[tuple[int, int]],
               pars: list[tuple[int, int]]) -> pd.DataFrame:
    """Profile rows of one chromosome split at gap and PAR edges, gaps removed."""
    cuts = [0, length]
    for s, e in gaps + pars:
        cuts += [s, e]
    cuts = np.unique(np.clip(np.r_[cuts, prof_c.start, prof_c.end], 0, length))
    s, e = cuts[:-1], cuts[1:]
    mid = (s + e) // 2
    k = np.searchsorted(prof_c.end.to_numpy(), mid, side="right")
    if np.any(k >= len(prof_c)) or np.any(prof_c.start.to_numpy()[np.minimum(k, len(prof_c) - 1)] > mid):
        raise ValueError(f"profile does not tile chromosome {prof_c.chrom.iloc[0]}")
    out = prof_c.iloc[k].reset_index(drop=True).copy()
    out["start"], out["end"] = s, e
    out["gap"] = np.zeros(len(out), bool)
    out["par"] = np.zeros(len(out), bool)
    for gs, ge in gaps:
        out.loc[(out.start >= gs) & (out.end <= ge), "gap"] = True
    for ps_, pe in pars:
        out.loc[(out.start >= ps_) & (out.end <= pe), "par"] = True
    return out


def _bins_frame(chrom, length, bin_size, gaps):
    starts = np.arange(0, length, bin_size, dtype=np.int64)
    ends = np.minimum(starts + bin_size, length)
    n_valid = ends - starts
    for gs, ge in gaps:
        ov = np.clip(np.minimum(ends, ge) - np.maximum(starts, gs), 0, None)
        n_valid = n_valid - ov
    return starts, ends, n_valid


def _artefacts(rng, n_bins, bin_size, gc, *, fixed, wave_amp, gc_strength, gc_opt,
               overdispersion, lowmap_frac):
    """Per-bin multiplicative factor on molecule rate, and per-bin MAPQ-fail probability."""
    f = fixed.copy()
    if wave_amp > 0:
        x = (np.arange(n_bins) + 0.5) * bin_size
        wave = np.zeros(n_bins)
        for _ in range(2):
            period = rng.uniform(*_WAVE_PERIOD_BP)
            wave += np.sin(2 * np.pi * x / period + rng.uniform(0, 2 * np.pi))
        f *= 1.0 + wave_amp * wave / 2.0
    gcv = np.where(np.isfinite(gc), gc, _GC_MEAN)
    f *= np.exp(-gc_strength * ((gcv - gc_opt) / _GC_WIDTH) ** 2)
    if overdispersion > 0:
        f *= rng.gamma(1.0 / overdispersion, overdispersion, n_bins)
    fail = np.zeros(n_bins)
    if lowmap_frac > 0:
        n_runs = rng.poisson(lowmap_frac * n_bins / _LOWMAP_RUN_BINS)
        for s in rng.integers(0, n_bins, n_runs):
            ln = rng.geometric(1.0 / _LOWMAP_RUN_BINS)
            fail[s:s + ln] = rng.uniform(*_LOWMAP_FAIL)
    return f, fail


def _draw_molecules(rng, ivals, rates_ab, f, bin_size, n_bins, len_mu, len_sigma, w_half):
    """Draw and clip molecules for every (interval, haplotype).

    Returns clipped start, end, full length, haplotype (0 = A, 1 = B).
    """
    out_s, out_e, out_l, out_h = [], [], [], []
    for (s, e), rate_pair in zip(ivals, rates_ab):
        for h in (0, 1):
            lam = rate_pair[h]
            if lam <= 0:
                continue
            lo, hi = s - w_half, e + w_half
            b0, b1 = int(np.floor(lo / bin_size)), int(np.ceil(hi / bin_size))
            bidx = np.arange(b0, b1)
            seg_lo = np.maximum(bidx * bin_size, lo)
            seg_hi = np.minimum((bidx + 1) * bin_size, hi)
            fac = f[np.clip(bidx, 0, n_bins - 1)]
            counts = rng.poisson(lam * fac * (seg_hi - seg_lo))
            tot = int(counts.sum())
            if tot == 0:
                continue
            m = np.repeat(seg_lo, counts) + rng.random(tot) * np.repeat(seg_hi - seg_lo, counts)
            L = np.exp(len_mu + len_sigma * rng.standard_normal(tot))
            L = np.minimum(L, 2 * w_half)
            ms = m - L / 2
            me = m + L / 2
            keep = (me > s) & (ms < e)
            cs = np.maximum(np.floor(ms[keep]), s).astype(np.int64)
            ce = np.minimum(np.floor(me[keep]), e).astype(np.int64)
            ok = ce > cs
            out_s.append(cs[ok])
            out_e.append(ce[ok])
            out_l.append(L[keep][ok])
            out_h.append(np.full(int(ok.sum()), h, dtype=np.int8))
    if not out_s:
        z = np.zeros(0, np.int64)
        return z, z, np.zeros(0), np.zeros(0, np.int8)
    return (np.concatenate(out_s), np.concatenate(out_e), np.concatenate(out_l),
            np.concatenate(out_h))


def _phasing(rng, het, chrom_len, phaselet_n50, read_len_mean, switch_rate_per_mb):
    """Phaselet id per het, phaselet table and per-het label orientation."""
    n = het.size
    if n == 0:
        return (np.zeros(0, np.int64), np.zeros((0, 2), np.int64), np.zeros(0, bool),
                np.zeros(0, bool), np.zeros((0, 2), np.int64))
    d = np.diff(het)
    rate = _EXP_N50_OVER_MEAN / phaselet_n50
    brk = (d > _PHASE_LINK_MAX_READS * read_len_mean) | (rng.random(n - 1) < -np.expm1(-rate * d))
    pid = np.r_[0, np.cumsum(brk)].astype(np.int64)
    n_ps = int(pid[-1]) + 1
    first = np.r_[0, np.flatnonzero(brk) + 1]
    last = np.r_[np.flatnonzero(brk), n - 1]
    spans = np.c_[het[first], het[last] + 1]
    flipped = rng.random(n_ps) < 0.5
    n_sw = rng.poisson(switch_rate_per_mb * chrom_len / 1e6)
    sw = np.sort(rng.integers(0, chrom_len, n_sw))
    # labels flip at het positions > switch position within the same phaselet
    cum_het = np.searchsorted(sw, het, side="left")           # switches strictly before het
    cum_start = np.searchsorted(sw, spans[pid, 0], side="right")  # switches at/before start
    parity = ((cum_het - cum_start) % 2).astype(bool)
    orient = flipped[pid] ^ parity
    # switches that affect at least one het of a phaselet
    sw_ps = np.searchsorted(spans[:, 0], sw, side="right") - 1
    inside = (sw_ps >= 0) & (sw > spans[np.maximum(sw_ps, 0), 0]) & (sw < spans[np.maximum(sw_ps, 0), 1] - 1)
    return pid, spans, flipped, orient, np.c_[sw[inside], sw_ps[inside]]


def _burst_lengths(rng, n, spec):
    """n burst lengths (bp): exponential with mean ``spec`` (a number), or from a table of
    (lo, hi, weight) rows: a row drawn with probability proportional to its weight, the
    length uniform in [lo, hi)."""
    if np.ndim(spec) == 0:
        return rng.exponential(float(spec), n)
    tab = np.asarray(spec, float).reshape(-1, 3)
    k = rng.choice(len(tab), size=n, p=tab[:, 2] / tab[:, 2].sum())
    return tab[k, 0] + rng.random(n) * (tab[k, 1] - tab[k, 0])


def _bursts(rng, chrom_len, spans, rate_per_mb, length_spec):
    """Tag bursts of one chromosome: (k, 3) array of start, end, phaselet index."""
    n = rng.poisson(rate_per_mb * chrom_len / 1e6)
    st = np.sort(rng.integers(0, chrom_len, n))
    ln = _burst_lengths(rng, n, length_spec)
    if spans.shape[0] == 0 or n == 0:
        return np.zeros((0, 3), np.int64)
    k = np.searchsorted(spans[:, 0], st, side="right") - 1
    ok = (k >= 0) & (st < spans[np.maximum(k, 0), 1])
    k, st, ln = k[ok], st[ok], ln[ok]
    en = np.minimum(st + np.maximum(ln, 1.0).astype(np.int64), spans[k, 1])
    return np.c_[st, en, k].astype(np.int64)


def _tag(rng, cs, ce, hap, het, pid, orient, eps_tag, bursts=None, burst_flip=0.0, rng_b=None):
    """Phaselet index (-1 untagged) and H1 flag for each molecule.

    With ``bursts`` ((k, >=2) array of [start, end) intervals, sorted and disjoint or
    not), a tagged molecule whose het lies in a burst has its label flipped with
    probability ``burst_flip``, drawn from ``rng_b``.
    """
    n = cs.size
    ps_idx = np.full(n, -1, np.int64)
    is_h1 = np.zeros(n, bool)
    if het.size == 0 or n == 0:
        return ps_idx, is_h1
    i0 = np.searchsorted(het, cs, side="left")
    i1 = np.searchsorted(het, ce, side="left")
    cov = i1 > i0
    m = (cs + ce) / 2.0
    j = np.searchsorted(het, m, side="left")
    jl = np.clip(j - 1, i0, i1 - 1)
    jr = np.clip(j, i0, i1 - 1)
    jl_c = np.clip(jl, 0, het.size - 1)
    jr_c = np.clip(jr, 0, het.size - 1)
    pick = np.where(np.abs(het[jl_c] - m) <= np.abs(het[jr_c] - m), jl_c, jr_c)
    ps_idx[cov] = pid[pick[cov]]
    lab = (hap == 0) ^ orient[pick]
    err = rng.random(n) < eps_tag
    is_h1 = cov & (lab ^ err)
    if bursts is not None and len(bursts) and burst_flip > 0:
        inb = np.zeros(n, bool)
        hp = het[pick]
        for bs, be in bursts[:, :2]:
            inb |= (hp >= bs) & (hp < be)
        flip = rng_b.random(n) < burst_flip
        is_h1 = is_h1 ^ (cov & inb & flip)
    return ps_idx, is_h1


def _sample_tables(chrom, starts, ends, gc, n_valid, n_het, cs, ce, L, hap, fail_p, ps_idx,
                   is_h1, ps_ids, bin_size, rng):
    nb = starts.size
    w = np.minimum((ce - cs) / L, 1.0)  # integer clipping can add < 1 bp
    mid_bin = np.minimum(((cs + ce) // 2) // bin_size, nb - 1)
    fail = rng.random(cs.size) < fail_p[mid_bin]
    ok = ~fail
    depth = _depth_by_bases(cs[ok], ce[ok], bin_size, nb)
    n_reads = np.bincount(mid_bin[ok], weights=w[ok], minlength=nb)
    n_low = np.bincount(mid_bin[fail], minlength=nb).astype(float)
    tagged = ok & (ps_idx >= 0)
    h1 = tagged & is_h1
    h2 = tagged & ~is_h1
    n_h1 = np.bincount(mid_bin[h1], weights=w[h1], minlength=nb)
    n_h2 = np.bincount(mid_bin[h2], weights=w[h2], minlength=nb)
    bins = pd.DataFrame({
        "chrom": chrom, "start": starts, "end": ends, "gc": gc, "n_valid": n_valid,
        "depth": depth, "n_reads": n_reads, "n_lowmapq": n_low, "n_h1": n_h1,
        "n_h2": n_h2, "n_het": n_het,
    })
    # hap rows: (bin, phase set)
    if tagged.any():
        n_ps = max(int(ps_ids.size), 1)
        key = mid_bin[tagged] * n_ps + ps_idx[tagged]
        uk, inv = np.unique(key, return_inverse=True)
        a1 = np.bincount(inv, weights=(w[tagged] * is_h1[tagged]), minlength=uk.size)
        a2 = np.bincount(inv, weights=(w[tagged] * ~is_h1[tagged]), minlength=uk.size)
        kb = uk // n_ps
        hap_df = pd.DataFrame({"chrom": chrom, "start": starts[kb], "end": ends[kb],
                               "ps": ps_ids[uk % n_ps], "n_h1": a1, "n_h2": a2})
    else:
        hap_df = pd.DataFrame({c: [] for c in HAP_COLUMNS})
    return bins, hap_df


def _gc_smooth(gc: np.ndarray, n: int) -> np.ndarray:
    """Running mean of the bin GC over n bins (bins without valid sequence left out)."""
    ok = np.isfinite(gc)
    k = np.ones(n)
    num = np.convolve(np.where(ok, gc, 0.0), k, mode="same")
    den = np.convolve(ok.astype(float), k, mode="same")
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def _apply_timing(tracks, comps, timing_sd, gc_corr, bin_size):
    """Turn the timing components into the field exp(x) and multiply it into the tumour's
    rate factor (in place: ``comps[chrom]`` becomes the field). x is the sum of the
    components; with ``gc_corr`` != 0 it becomes gc_corr * timing_sd * z +
    sqrt(1 - gc_corr^2) * x, z the 1 Mb running mean of GC standardised over the genome's
    valid bins, so the field keeps its SD and has correlation gc_corr with 1 Mb GC."""
    if gc_corr != 0.0:
        n = max(round(_GC_SMOOTH_BP / bin_size), 1)
        sm = {c: _gc_smooth(t[3], n) for c, t in tracks.items()}
        allv = np.concatenate([v[np.isfinite(v)] for v in sm.values()])
        mu, sd = float(allv.mean()), float(allv.std())
        for c, parts in comps.items():
            z = np.nan_to_num((sm[c] - mu) / sd, nan=0.0)
            comps[c] = [gc_corr * timing_sd * z + np.sqrt(1.0 - gc_corr**2) * sum(parts)]
    for c in list(comps):
        field_c = np.exp(sum(comps[c]))
        comps[c] = field_c
        st, en, nv, gc, f_t, fail_t, f_n = tracks[c]
        tracks[c] = (st, en, nv, gc, f_t * field_c, fail_t, f_n)


def _weighted_median(x, w):
    o = np.argsort(x)
    cw = np.cumsum(w[o])
    return float(x[o][np.searchsorted(cw, 0.5 * cw[-1])])


def simulate(
    profile: pd.DataFrame,
    genome_df: pd.DataFrame,
    *,
    purity: float = 0.7,
    depth: float = 30.0,
    bin_size: int = 10_000,
    read_len_mean: float = 15_000,
    read_len_sigma: float = 0.25,
    phaselet_n50: float = 400_000,
    het_spacing: float = 1_200,
    roh_frac: float = 0.01,
    eps_tag: float = 0.005,
    switch_rate_per_mb: float = 0.02,
    fixed_pattern_sd: float = 0.03,
    wave_amp: float = 0.01,
    gc_bias: float = 0.2,
    lowmap_frac: float = 0.01,
    overdispersion: float = 0.0,
    normal_depth: float | None = None,
    tumour_only: bool = True,
    sex: str = "XX",
    seed: int = 1,
    tag_burst_rate_per_mb: float = 0.0,
    tag_burst_len: float | tuple = 50_000,
    tag_burst_flip: float = 0.5,
    timing_sd: float = 0.0,
    timing_corr_bp: tuple[float, float] = TIMING_CORR_BP,
    timing_gc_corr: float = 0.0,
) -> SimResult:
    """Simulate bins and hap tables of a tumour (and optionally its matched normal).

    ``depth`` is the sample's mean depth over the non-gap genome of chromosomes present
    in the germline; ``normal_depth`` likewise for the normal. ``tumour_only`` controls
    where het SNPs are callable (see module docstring). Deterministic given ``seed``.
    Tag bursts and the timing field (module docstring, 5 and 6) are off by default;
    ``NOISE_PROFILES`` holds measured phasing-error settings.
    """
    if not 0.0 <= tag_burst_flip <= 1.0:
        raise ValueError("tag_burst_flip must be in [0, 1]")
    if tag_burst_rate_per_mb < 0 or timing_sd < 0:
        raise ValueError("burst rate and timing_sd must be >= 0")
    if np.ndim(tag_burst_len) == 0:
        if tag_burst_len <= 0:
            raise ValueError("tag_burst_len must be > 0")
    else:
        tab = np.asarray(tag_burst_len, float).reshape(-1, 3)
        if np.any(tab[:, 0] <= 0) or np.any(tab[:, 1] < tab[:, 0]) or np.any(tab[:, 2] < 0) or tab[:, 2].sum() <= 0:
            raise ValueError("tag_burst_len table rows must be (lo > 0, hi >= lo, weight >= 0)")
    if len(timing_corr_bp) != 2 or min(timing_corr_bp) <= 0:
        raise ValueError("timing_corr_bp must be two positive lengths")
    if not -1.0 <= timing_gc_corr <= 1.0:
        raise ValueError("timing_gc_corr must be in [-1, 1]")
    rng_t = np.random.default_rng([seed, _STREAM_TIMING]) if timing_sd > 0 else None
    rng_b = np.random.default_rng([seed, _STREAM_BURSTS]) if tag_burst_rate_per_mb > 0 else None
    if sex not in ("XX", "XY"):
        raise ValueError("sex must be 'XX' or 'XY'")
    if not 0.0 <= purity <= 1.0:
        raise ValueError("purity must be in [0, 1]")
    rng = np.random.default_rng(seed)
    gname = _genome_name(genome_df)
    len_mu = np.log(read_len_mean) - read_len_sigma**2 / 2
    w_half = 0.5 * np.exp(len_mu + _READ_LEN_QUANTILE_Z * read_len_sigma)

    # ---- truth intervals and copy-number units ---------------------------
    ivals_all = []
    for row in genome_df.itertuples():
        prof_c = profile[profile.chrom == row.chrom].sort_values("start")
        if prof_c.empty:
            raise ValueError(f"profile has no rows for {row.chrom}")
        gaps = [(int(row.cen_start), int(row.cen_end))] if row.cen_end > row.cen_start else []
        pars = [(s, min(e, int(row.length))) for s, e in PARS[gname].get(row.chrom.removeprefix("chr"), [])]
        if is_sex_chrom(row.chrom) == "Y":
            gaps = gaps + pars  # Y PARs are hard-masked in analysis sets
        iv = _intervals(prof_c, int(row.length), gaps, pars if is_sex_chrom(row.chrom) == "X" else [])
        g = np.array([(1, 1) if p else _germline(row.chrom, sex) for p in iv.par])
        iv["germ_a"], iv["germ_b"] = g[:, 0], g[:, 1]
        ivals_all.append(iv)
    iv = pd.concat(ivals_all, ignore_index=True)
    f2 = iv.frac2.fillna(0.0)
    iv["t_a"] = iv.frac1 * iv.cn_a1 + f2 * iv.cn_a2.fillna(0.0)
    iv["t_b"] = iv.frac1 * iv.cn_b1 + f2 * iv.cn_b2.fillna(0.0)
    iv["c_a"] = (1 - purity) * iv.germ_a + purity * iv.t_a
    iv["c_b"] = (1 - purity) * iv.germ_b + purity * iv.t_b
    iv["len"] = iv.end - iv.start
    present = (~iv.gap) & ((iv.germ_a + iv.germ_b) > 0)
    mean_c = float(np.average((iv.c_a + iv.c_b)[present], weights=iv.len[present]))
    mean_g = float(np.average((iv.germ_a + iv.germ_b)[present], weights=iv.len[present]))
    depth_per_copy = depth / mean_c
    ndepth_per_copy = (normal_depth / mean_g) if normal_depth is not None else 0.0
    auto = (~iv.gap) & np.array([is_sex_chrom(c) is None for c in iv.chrom])
    med_c = _weighted_median((iv.c_a + iv.c_b)[auto].to_numpy(), iv.len[auto].to_numpy().astype(float))

    # ---- per-bin tracks and artefacts (normalised genome-wide) -------------
    tracks, fixed_by_chrom, timing_by_chrom = {}, {}, {}
    for row in genome_df.itertuples():
        chrom, length = row.chrom, int(row.length)
        ivc = iv[iv.chrom == chrom]
        gaps = [(int(r.start), int(r.end)) for r in ivc[ivc.gap].itertuples()]
        starts, ends, n_valid = _bins_frame(chrom, length, bin_size, gaps)
        nb = starts.size
        gc = _GC_MEAN + sum(_ar1(rng, nb, sd, cl / bin_size) for sd, cl in _GC_COMPONENTS)
        gc = np.clip(gc, *_GC_RANGE)
        gc = np.where(n_valid > 0, gc, np.nan)
        fixed = np.exp(rng.normal(0.0, fixed_pattern_sd, nb)) if fixed_pattern_sd > 0 else np.ones(nb)
        f_t, fail_t = _artefacts(rng, nb, bin_size, gc, fixed=fixed, wave_amp=wave_amp,
                                 gc_strength=gc_bias, gc_opt=_GC_OPTIMUM_TUMOUR,
                                 overdispersion=overdispersion, lowmap_frac=lowmap_frac)
        if rng_t is not None:  # timing field components (applied to f_t after this loop)
            timing_by_chrom[chrom] = [_ar1(rng_t, nb, timing_sd / np.sqrt(2.0), cl / bin_size)
                                      for cl in timing_corr_bp]
        f_n = None
        if normal_depth is not None:
            f_n, _ = _artefacts(rng, nb, bin_size, gc, fixed=fixed, wave_amp=0.0,
                                gc_strength=gc_bias * _GC_NORMAL_REL, gc_opt=_GC_OPTIMUM_NORMAL,
                                overdispersion=overdispersion, lowmap_frac=0.0)
        tracks[chrom] = (starts, ends, n_valid, gc, f_t, fail_t, f_n)
        fixed_by_chrom[chrom] = fixed
    if timing_by_chrom:
        _apply_timing(tracks, timing_by_chrom, timing_sd, timing_gc_corr, bin_size)
    valid_f = np.concatenate([t[4][t[2] > 0] for t in tracks.values()])
    f_mean_t = float(valid_f.mean())
    f_mean_n = (float(np.concatenate([t[6][t[2] > 0] for t in tracks.values()]).mean())
                if normal_depth is not None else 1.0)

    # ---- per chromosome ----------------------------------------------------
    bins_l, hap_l, nbins_l, phl, swl, bul = [], [], [], [], [], []
    n_mol = 0
    for row in genome_df.itertuples():
        chrom, length = row.chrom, int(row.length)
        ivc = iv[iv.chrom == chrom]
        starts, ends, n_valid, gc, f_t, fail_t, f_n = tracks[chrom]
        nb = starts.size

        # het SNPs: Poisson, minus ROH, gaps, hemizygous and (tumour-only) uncallable
        n_h = rng.poisson(length / het_spacing)
        het = np.unique(rng.integers(0, length, n_h))
        keep = np.ones(het.size, bool)
        roh_mean = _ROH_MEDIAN_BP * np.exp(_ROH_LOG_SD**2 / 2)
        for _ in range(rng.poisson(roh_frac * length / roh_mean)):
            ln = int(_ROH_MEDIAN_BP * np.exp(_ROH_LOG_SD * rng.standard_normal()))
            s = int(rng.integers(0, max(length - ln, 1)))
            keep &= ~((het >= s) & (het < s + ln))
        ki = np.searchsorted(ivc.end.to_numpy(), het, side="right")
        ki = np.minimum(ki, len(ivc) - 1)
        r_iv = ivc.iloc[ki]
        keep &= ~r_iv.gap.to_numpy() & (r_iv.germ_a.to_numpy() == 1) & (r_iv.germ_b.to_numpy() == 1)
        if tumour_only:
            ca, cb = r_iv.c_a.to_numpy(), r_iv.c_b.to_numpy()
            with np.errstate(invalid="ignore", divide="ignore"):
                minor = np.minimum(ca, cb) / (ca + cb)
            keep &= np.nan_to_num(minor, nan=0.0) >= MIN_CALLABLE_MINOR_FRAC
        het = het[keep]
        pid, spans, flipped, orient, sw = _phasing(rng, het, length, phaselet_n50,
                                                   read_len_mean, switch_rate_per_mb)
        ps_ids = spans[:, 0] + 1
        n_het = np.bincount(het // bin_size, minlength=nb).astype(float)[:nb]
        phl.append(pd.DataFrame({"chrom": chrom, "start": spans[:, 0], "end": spans[:, 1],
                                 "ps": ps_ids, "flipped": flipped}))
        swl.append(pd.DataFrame({"chrom": chrom, "pos": sw[:, 0], "ps": ps_ids[sw[:, 1]] if len(sw) else []}))
        bu = None
        if rng_b is not None:
            bu = _bursts(rng_b, length, spans, tag_burst_rate_per_mb, tag_burst_len)
            bul.append(pd.DataFrame({"chrom": chrom, "start": bu[:, 0], "end": bu[:, 1],
                                     "ps": ps_ids[bu[:, 2]] if len(bu) else np.zeros(0, np.int64)}))

        live = ivc[~ivc.gap]
        ivals = list(zip(live.start.to_numpy(), live.end.to_numpy()))
        f_norm = f_t / f_mean_t
        rates = np.c_[live.c_a, live.c_b] * depth_per_copy / read_len_mean
        cs, ce, L, hap = _draw_molecules(rng, ivals, rates, f_norm, bin_size, nb, len_mu,
                                         read_len_sigma, w_half)
        n_mol += cs.size
        ps_idx, is_h1 = _tag(rng, cs, ce, hap, het, pid, orient, eps_tag, bu, tag_burst_flip, rng_b)
        b_df, h_df = _sample_tables(chrom, starts, ends, gc, n_valid, n_het, cs, ce, L, hap,
                                    fail_t, ps_idx, is_h1, ps_ids, bin_size, rng)
        bins_l.append(b_df)
        hap_l.append(h_df)

        if normal_depth is not None:
            fail_n = fail_t  # mappability is a property of the reference
            f_n = f_n / f_mean_n
            rates_n = np.c_[live.germ_a, live.germ_b] * ndepth_per_copy / read_len_mean
            ncs, nce, nL, nhap = _draw_molecules(rng, ivals, rates_n, f_n, bin_size, nb,
                                                 len_mu, read_len_sigma, w_half)
            nps, nh1 = _tag(rng, ncs, nce, nhap, het, pid, orient, eps_tag, bu, tag_burst_flip, rng_b)
            nb_df, _ = _sample_tables(chrom, starts, ends, gc, n_valid, n_het, ncs, nce, nL,
                                      nhap, fail_n, nps, nh1, ps_ids, bin_size, rng)
            nbins_l.append(nb_df)

    tb = []
    for chrom, (starts, ends, n_valid, gc, f_t, fail_t, f_n) in tracks.items():
        tb.append(pd.DataFrame({"chrom": chrom, "start": starts, "end": ends,
                                "fixed": fixed_by_chrom[chrom], "f_tumour": f_t / f_mean_t,
                                "f_normal": (f_n / f_mean_n) if f_n is not None else np.nan,
                                "fail_p": fail_t}))
    truth_bins = pd.concat(tb, ignore_index=True)
    timing_sd_realised = 0.0
    if timing_by_chrom:
        tf = np.concatenate([timing_by_chrom[c] for c in tracks])
        valid = np.concatenate([t[2] > 0 for t in tracks.values()])
        truth_bins["timing"] = tf / float(tf[valid].mean())
        timing_sd_realised = float(truth_bins["timing"].to_numpy()[valid].std())
    bursts_df = (pd.concat(bul, ignore_index=True) if bul
                 else pd.DataFrame({"chrom": [], "start": [], "end": [], "ps": []}))
    bins = pd.concat(bins_l, ignore_index=True)[BINS_COLUMNS]
    hap = pd.concat(hap_l, ignore_index=True)[HAP_COLUMNS]
    hap["ps"] = hap["ps"].astype(np.int64)
    normal_bins = pd.concat(nbins_l, ignore_index=True)[BINS_COLUMNS] if nbins_l else None
    phaselets = pd.concat(phl, ignore_index=True)
    switches = pd.concat(swl, ignore_index=True)

    # ---- truth table ---------------------------------------------------------
    t = iv[~iv.gap].copy()
    maj_a = t.t_a >= t.t_b
    for k in ("1", "2"):
        ca, cb = t[f"cn_a{k}"], t[f"cn_b{k}"]
        t[f"n_maj{k}"] = np.where(maj_a, ca, cb)
        t[f"n_min{k}"] = np.where(maj_a, cb, ca)
    tot = t.c_a + t.c_b
    with np.errstate(invalid="ignore", divide="ignore"):
        t["r"] = tot / med_c
        t["fa"] = t.c_a / tot
        t["b"] = np.maximum(t.c_a, t.c_b) / tot
    t["depth"] = tot * depth_per_copy
    truth = t[["chrom", "start", "end", "cn_a1", "cn_b1", "frac1", "cn_a2", "cn_b2", "frac2",
               "germ_a", "germ_b", "n_maj1", "n_min1", "n_maj2", "n_min2", "r", "b", "fa",
               "depth"]].reset_index(drop=True)

    tl = t.len.to_numpy().astype(float)
    present_t = (t.germ_a + t.germ_b).to_numpy() > 0
    ploidy = float(np.average((t.t_a + t.t_b).to_numpy()[present_t], weights=tl[present_t]))
    psi = (med_c - 2 * (1 - purity)) / purity if purity > 0 else np.nan
    plen = (phaselets.end - phaselets.start).to_numpy()
    o = np.sort(plen)[::-1]
    n50 = float(o[np.searchsorted(np.cumsum(o), 0.5 * o.sum())]) if o.size else np.nan
    params = dict(
        purity=purity, ploidy=ploidy, psi=psi, median_c=med_c, mean_c=mean_c,
        depth=depth, depth_diploid=2 * depth_per_copy, normal_depth=normal_depth,
        sex=sex, seed=seed, genome=gname, bin_size=bin_size, read_len_mean=read_len_mean,
        read_len_sigma=read_len_sigma, kappa_reads=float(np.exp(read_len_sigma**2)),
        phaselet_n50_target=phaselet_n50, phaselet_n50=n50, n_phaselets=len(phaselets),
        het_spacing=het_spacing, roh_frac=roh_frac, eps_tag=eps_tag,
        switch_rate_per_mb=switch_rate_per_mb, fixed_pattern_sd=fixed_pattern_sd,
        wave_amp=wave_amp, gc_bias=gc_bias, lowmap_frac=lowmap_frac,
        overdispersion=overdispersion, tumour_only=tumour_only, n_molecules=n_mol,
        min_callable_minor_frac=MIN_CALLABLE_MINOR_FRAC,
        tag_burst_rate_per_mb=tag_burst_rate_per_mb,
        tag_burst_len=(float(tag_burst_len) if np.ndim(tag_burst_len) == 0
                       else tuple(tuple(float(v) for v in r) for r in np.asarray(tag_burst_len, float).reshape(-1, 3))),
        tag_burst_flip=tag_burst_flip, n_bursts=len(bursts_df),
        timing_sd=timing_sd, timing_corr_bp=tuple(float(x) for x in timing_corr_bp),
        timing_gc_corr=timing_gc_corr,
        timing_sd_realised=timing_sd_realised,
    )
    return SimResult(bins=bins, hap=hap, normal_bins=normal_bins, truth_segments=truth,
                     truth_phaselets=phaselets, params=params, truth_switches=switches,
                     truth_bins=truth_bins, truth_bursts=bursts_df)


def timing_covariate(res: SimResult, corr: float, seed: int = 1) -> pd.DataFrame:
    """Covariate track (chrom, start, end, rt) made from the simulated timing field.

    rt is the standardised log timing factor mixed with independent smooth noise of the
    same two correlation lengths, so that its correlation with the true log factor over
    bins with valid sequence is exactly ``corr`` (the noise is made orthogonal to the
    field before mixing). Bins without valid sequence get NaN. Needs ``timing_sd`` > 0.
    """
    if not -1.0 <= corr <= 1.0:
        raise ValueError("corr must be in [-1, 1]")
    tb = res.truth_bins
    if "timing" not in tb:
        raise ValueError("the simulation has no timing field (timing_sd = 0)")
    rng = np.random.default_rng([int(res.params["seed"]), _STREAM_COVARIATE, round(1000 * (corr + 1.0))])
    bin_size = int(res.params["bin_size"])
    valid = (res.bins["n_valid"].to_numpy() > 0)
    x = np.log(tb["timing"].to_numpy())
    noise = np.empty(x.size)
    for idx in tb.groupby("chrom", sort=False).indices.values():
        noise[idx] = sum(_ar1(rng, idx.size, 1.0, cl / bin_size) for cl in res.params["timing_corr_bp"])
    xv = x[valid] - x[valid].mean()
    nv = noise[valid] - noise[valid].mean()
    z = xv / xv.std()
    nv = nv - z * (np.dot(nv, z) / np.dot(z, z))
    nz_ = nv / nv.std()
    rt = np.full(x.size, np.nan)
    rt[valid] = corr * z + np.sqrt(max(1.0 - corr * corr, 0.0)) * nz_
    return pd.DataFrame({"chrom": tb["chrom"].to_numpy(), "start": tb["start"].to_numpy(),
                         "end": tb["end"].to_numpy(), "rt": rt})


def flat_profile(genome_df: pd.DataFrame, sex: str = "XX") -> pd.DataFrame:
    """Profile with the germline state everywhere (no copy-number change)."""
    rows = []
    gname = _genome_name(genome_df)
    for row in genome_df.itertuples():
        a, b = _germline(row.chrom, sex)
        cuts = [0, int(row.length)]
        pars = PARS[gname].get(row.chrom.removeprefix("chr"), [])
        for s, e in pars:
            cuts += [s, min(e, int(row.length))]
        cuts = sorted(set(cuts))
        for s, e in zip(cuts[:-1], cuts[1:]):
            in_par = any(s >= ps_ and e <= pe for ps_, pe in pars)
            aa, bb = (1, 1) if in_par and sex == "XY" and is_sex_chrom(row.chrom) == "X" else (a, b)
            rows.append((row.chrom, s, e, aa, bb, 1.0, np.nan, np.nan, 0.0))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1",
                                       "cn_a2", "cn_b2", "frac2"])


def with_event(profile: pd.DataFrame, chrom: str, start: int, end: int, *, cn_a1: int,
               cn_b1: int, frac1: float = 1.0, cn_a2: float = np.nan, cn_b2: float = np.nan,
               frac2: float = 0.0) -> pd.DataFrame:
    """Return ``profile`` with [start, end) on ``chrom`` set to the given state(s)."""
    rows = []
    for r in profile.itertuples(index=False):
        if r.chrom != chrom or r.end <= start or r.start >= end:
            rows.append(tuple(r))
            continue
        if r.start < start:
            rows.append((r.chrom, r.start, start) + tuple(r)[3:])
        rows.append((chrom, max(r.start, start), min(r.end, end), cn_a1, cn_b1, frac1,
                     cn_a2, cn_b2, frac2))
        if r.end > end:
            rows.append((r.chrom, end, r.end) + tuple(r)[3:])
    return pd.DataFrame(rows, columns=profile.columns)
