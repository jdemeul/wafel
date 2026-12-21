"""Synthetic segment-level data drawn from the wafel model, for fit / subclonal tests.

``synth_genome`` turns a list of segment specifications into the tables that
``segment.py`` produces (segments + phaselet pieces), plus the noise dict and the
truth. ``realistic_spec`` builds a ~3 Gb genome of 100-400 segments.

Model (docs/DESIGN.md section 3): molecules per segment ~ Poisson(depth * r * L / read
length); r_hat ~ Normal(r, depth_se(r, molecules, kappa)); haplotagged molecules ~
Binomial(molecules, tag_frac) split over phaselets (exponential lengths with the
requested N50) in proportion to length; each phaselet has a random orientation and
beta-binomial H1 counts at p_obs(b).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from wafel import lik
from wafel.schema import PIECE_COLUMNS, SEGMENT_COLUMNS

#: approximate hg38 chromosome lengths in Mb (autosomes + X)
CHROM_MB = {
    "chr1": 248, "chr2": 242, "chr3": 198, "chr4": 190, "chr5": 181, "chr6": 171, "chr7": 159,
    "chr8": 145, "chr9": 138, "chr10": 134, "chr11": 135, "chr12": 133, "chr13": 114,
    "chr14": 107, "chr15": 102, "chr16": 90, "chr17": 83, "chr18": 80, "chr19": 59,
    "chr20": 64, "chr21": 47, "chr22": 51, "chrX": 156,
}
#: exponential phaselet lengths: length-weighted median (N50) = 1.678 x mean
N50_OVER_MEAN = 1.678

PALETTE = {(1, 1): 0.55, (2, 1): 0.12, (1, 0): 0.15, (2, 0): 0.05, (2, 2): 0.04,
           (3, 1): 0.03, (3, 2): 0.02, (4, 1): 0.02}
PALETTE_WGD = {(2, 2): 0.35, (2, 1): 0.12, (3, 1): 0.1, (2, 0): 0.1, (3, 2): 0.1,
               (4, 2): 0.06, (1, 1): 0.06, (3, 3): 0.05, (1, 0): 0.03, (4, 1): 0.03}


@dataclass
class SegSpec:
    """One segment: a mixture of tumour states (copies of haplotypes A and B)."""

    length: int
    states: list = field(default_factory=lambda: [(1, 1)])
    fracs: list = field(default_factory=lambda: [1.0])
    chrom: str | None = None
    phased: bool = True          # False: no heterozygous sites -> no haplotagged molecules
    normal_cn: int = 2
    tag_frac: float | None = None  # overrides the genome-wide haplotagged fraction
    desert: bool | None = None     # None: a phased diploid segment with tag_frac < 0.2


def as_spec(x) -> SegSpec:
    """Coerce (length, state) or (length, state1, state2, tau) to a SegSpec.

    ``tau`` is the tumour-cell fraction of ``state2``.
    """
    if isinstance(x, SegSpec):
        return x
    if len(x) == 2:
        return SegSpec(int(x[0]), [tuple(x[1])], [1.0])
    if len(x) == 4:
        tau = float(x[3])
        return SegSpec(int(x[0]), [tuple(x[1]), tuple(x[2])], [1.0 - tau, tau])
    raise ValueError(f"cannot interpret segment spec {x!r}")


def spec_mean_ploidy(spec) -> float:
    spec = [as_spec(s) for s in spec]
    tot = np.array([sum(f * (a + b) for (a, b), f in zip(s.states, s.fracs)) for s in spec])
    w = np.array([s.length for s in spec], float)
    return float(np.sum(tot * w) / w.sum())


def synth_genome(rng: np.random.Generator, purity: float, psi: float | None, spec, depth: float = 30.0,
                 read_len: float = 15_000.0, phaselet_n50: float = 300_000.0, kappa: float = 1.2,
                 rho_bb: float = 1e-4, eps: float = 0.005, tag_frac: float = 0.95,
                 bin_size: int = 10_000, min_tagged: float = 30.0, normal_depth: float | None = None,
                 desert_max_tag_frac: float = 0.2):
    """Draw (segments, pieces, noise, truth) from the model.

    ``psi`` None uses the length-weighted mean tumour ploidy (so mean r is about 1).
    With ``normal_depth`` the depth ratio carries the normal's sampling noise too and
    ``n_reads_normal`` is filled. Counts are drawn with phi_b = 1 (noise["phi_b"]).
    """
    spec = [as_spec(s) for s in spec]
    if psi is None:
        psi = spec_mean_ploidy(spec)
    mean_len = phaselet_n50 / N50_OVER_MEAN
    seg_rows, piece_rows, truth_rows = [], [], []
    pos: dict[str, int] = {}
    for sid, s in enumerate(spec):
        chrom = s.chrom or "chr1"
        start = pos.get(chrom, 0)
        end = start + int(s.length)
        pos[chrom] = end
        fr = np.asarray(s.fracs, float)
        st = np.asarray(s.states, float)
        n_a, n_b = float(fr @ st[:, 0]), float(fr @ st[:, 1])
        r_exp = float(lik.total_ratio(n_a + n_b, purity, psi, s.normal_cn))
        b_a = float(lik.major_fraction(n_a, n_b, purity))  # fraction of haplotype A
        m = int(rng.poisson(depth / read_len * s.length * r_exp))
        mn = float(rng.poisson(normal_depth / read_len * s.length * s.normal_cn / 2.0)) \
            if normal_depth else np.nan
        nn = mn if normal_depth else None
        se_true = float(lik.depth_se(r_exp, m, kappa, nn))
        r_hat = float(r_exp + rng.normal(0.0, se_true))
        se_r = float(lik.depth_se(r_hat, m, kappa, nn))
        tf = s.tag_frac if s.tag_frac is not None else (tag_frac if s.phased else 0.0)
        n_tag = int(rng.binomial(m, tf)) if m > 0 else 0
        # phaselets
        cuts = [start]
        while cuts[-1] < end:
            cuts.append(cuts[-1] + max(int(rng.exponential(mean_len)), 1000))
        cuts[-1] = end
        cuts = np.asarray(cuts)
        lens = np.diff(cuts).astype(float)
        counts = rng.multinomial(n_tag, lens / lens.sum()) if n_tag > 0 else np.zeros(len(lens), int)
        a_list, n_list = [], []
        for k, nk in enumerate(counts):
            if nk == 0:
                continue
            flip = rng.random() < 0.5
            p = float(lik.p_obs(1.0 - b_a if flip else b_a, eps))
            if rho_bb > 0:
                sbb = 1.0 / rho_bb - 1.0
                p = rng.beta(p * sbb, (1.0 - p) * sbb)
            a = int(rng.binomial(nk, p))
            a_list.append(a)
            n_list.append(nk)
            piece_rows.append(dict(segment_id=sid, chrom=chrom, start=int(cuts[k]), end=int(cuts[k + 1]),
                                   ps=int(cuts[k]), n_h1=float(a), n_h2=float(nk - a)))
        phased = n_tag >= min_tagged
        if phased:
            mle = lik.baf_mle(np.asarray(a_list, float), np.asarray(n_list, float), rho_bb, eps)
            b, se_b, lrt_bal, p_bal = mle["b"], mle["se"], mle["lrt_balanced"], mle["p_balanced"]
        else:
            b, se_b, lrt_bal, p_bal = np.nan, np.nan, np.nan, 1.0
        desert = s.desert if s.desert is not None else bool(
            s.phased and s.normal_cn == 2 and m > 0 and n_tag / m < desert_max_tag_frac)
        seg_rows.append(dict(segment_id=sid, chrom=chrom, start=start, end=end,
                             n_bins=int(s.length // bin_size), n_reads=float(m), n_reads_normal=mn,
                             r=r_hat, se_r=se_r,
                             n_tagged=float(n_tag), n_pieces=len(a_list),
                             tag_frac=n_tag / m if m > 0 else np.nan, phased=bool(phased),
                             b=b, se_b=se_b, lrt_balanced=lrt_bal, p_balanced=p_bal, desert=desert,
                             normal_cn=int(s.normal_cn)))
        order = np.argsort(-fr, kind="stable")
        s1 = st[order[0]]
        s2 = st[order[1]] if len(order) > 1 else (np.nan, np.nan)
        truth_rows.append(dict(segment_id=sid, chrom=chrom, start=start, end=end,
                               n_maj1=s1[0], n_min1=s1[1], frac1=fr[order[0]],
                               n_maj2=s2[0], n_min2=s2[1],
                               frac2=fr[order[1]] if len(order) > 1 else 0.0,
                               n_states=len(fr), n_a=n_a, n_b=n_b, r_exp=r_exp,
                               b_exp=max(b_a, 1.0 - b_a), subclonal=bool(np.sum(fr > 0) > 1)))
    segments = pd.DataFrame(seg_rows, columns=SEGMENT_COLUMNS)
    pieces = pd.DataFrame(piece_rows, columns=PIECE_COLUMNS)
    truth = pd.DataFrame(truth_rows)
    truth.attrs["purity"] = purity
    truth.attrs["psi"] = psi
    return segments, pieces, dict(kappa=kappa, phi_b=1.0, rho_bb=rho_bb), truth


def _draw_state(rng, palette: dict, avoid=None) -> tuple[int, int]:
    states = list(palette)
    p = np.array([palette[s] for s in states], float)
    p /= p.sum()
    while True:
        s = states[rng.choice(len(states), p=p)]
        if s != avoid:
            return s


def _neighbour(rng, s: tuple[int, int]) -> tuple[int, int]:
    """A state differing from s by one copy of one allele (keeping n_maj >= n_min)."""
    a, b = s
    opts = [(a + 1, b)]
    if a - 1 >= b and a - 1 >= 0:
        opts.append((a - 1, b))
    if b >= 1:
        opts.append((a, b - 1))
    if b + 1 <= a:
        opts.append((a, b + 1))
    return opts[rng.integers(len(opts))]


def realistic_spec(rng: np.random.Generator, n_segments: int = 250, wgd: bool = False,
                   frac_subclonal: float = 0.0, tau: float = 0.3, male: bool = False,
                   min_len: float = 1e6) -> list[SegSpec]:
    """A ~3.1 Gb genome cut into about ``n_segments`` segments with mixed clonal states.

    Adjacent segments on a chromosome never share a state. Subclonal segments (chosen at
    random until ``frac_subclonal`` of the length) mix their clonal state with a
    one-allele neighbour at tumour-cell fraction ``tau``. Male X is one-copy, unphased.
    """
    palette = PALETTE_WGD if wgd else PALETTE
    total = sum(CHROM_MB.values())
    spec: list[SegSpec] = []
    for chrom, mb in CHROM_MB.items():
        length = int(mb * 1e6)
        k = max(1, int(round(n_segments * mb / total)))
        while True:
            cuts = np.sort(rng.uniform(0, length, k - 1).astype(int))
            bounds = np.r_[0, cuts, length]
            if np.all(np.diff(bounds) >= min_len):
                break
        prev = None
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            if male and chrom == "chrX":
                s = (2, 0) if prev == (1, 0) and rng.random() < 0.3 else (1, 0)
                spec.append(SegSpec(int(hi - lo), [s], [1.0], chrom=chrom, phased=False, normal_cn=1))
            else:
                s = _draw_state(rng, palette, avoid=prev)
                spec.append(SegSpec(int(hi - lo), [s], [1.0], chrom=chrom))
            prev = s
    if frac_subclonal > 0:
        lengths = np.array([s.length for s in spec], float)
        order = rng.permutation(len(spec))
        acc = 0.0
        for i in order:
            if acc >= frac_subclonal * lengths.sum():
                break
            if spec[i].normal_cn != 2:
                continue
            s1 = spec[i].states[0]
            spec[i].states = [s1, _neighbour(rng, s1)]
            spec[i].fracs = [1.0 - tau, tau]
            acc += lengths[i]
    return spec


def synth_realistic(rng: np.random.Generator, purity: float, n_segments: int = 250, wgd: bool = False,
                    frac_subclonal: float = 0.0, tau: float = 0.3, male: bool = False, **kw):
    """Convenience: realistic_spec + synth_genome with psi = mean tumour ploidy."""
    spec = realistic_spec(rng, n_segments=n_segments, wgd=wgd, frac_subclonal=frac_subclonal,
                          tau=tau, male=male)
    return synth_genome(rng, purity, None, spec, **kw)
