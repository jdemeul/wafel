"""Designed genomes: clonal anchor chromosomes plus one chromosome per subclonal event.

The simulator accepts any chromosome table built like ``simulate.genome()``; we build one
whose ``attrs['name']`` is "mini" (no pseudo-autosomal regions) and whose chromosomes have
no centromeric gap, so that every designed event sits in the middle of an uninterrupted
chromosome with clonal flanks on both sides.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

MB = 1_000_000
FLANK_MB = 5
"""Clonal background on each side of a designed event (Mb)."""

#: event type -> (background state, derived state), as (copies of haplotype A, of B)
EVENT_TYPES = {
    "gain": ((1, 1), (2, 1)),          # single-copy gain 1+1 -> 2+1
    "loss": ((1, 1), (1, 0)),          # loss 1+1 -> 1+0
    "cnloh": ((1, 1), (2, 0)),         # copy-neutral LOH 1+1 -> 2+0
    "gain_imb": ((2, 1), (3, 1)),      # gain on an imbalanced background 2+1 -> 3+1
}

#: clonal anchors (chromosome length Mb, [(start Mb, end Mb, a, b), ...]); the rest is 1+1.
#: 110 of 220 Mb aberrant, with odd (1+0, 2+1), LOH (2+0) and balanced-gain (2+2) states,
#: so purity and ploidy are identifiable without the designed events.
ANCHORS = [
    (80, [(30, 60, 1, 0)]),
    (80, [(20, 50, 2, 1), (50, 80, 2, 0)]),
    (60, [(0, 20, 2, 2)]),
]


def _profile_rows(chrom, length, pieces, default=(1, 1)):
    """Clonal rows tiling [0, length) from (start, end, a, b) pieces (bp)."""
    rows, pos = [], 0
    for s, e, a, b in sorted(pieces):
        if s > pos:
            rows.append((chrom, pos, s, default[0], default[1], 1.0, np.nan, np.nan, 0.0))
        rows.append((chrom, s, e, a, b, 1.0, np.nan, np.nan, 0.0))
        pos = e
    if pos < length:
        rows.append((chrom, pos, length, default[0], default[1], 1.0, np.nan, np.nan, 0.0))
    return rows


def designed_genome(events: list[dict], anchors=ANCHORS, flank_mb: float = FLANK_MB):
    """Genome table, truth profile and event table for a list of designed events.

    ``events``: dicts with keys ``type`` (EVENT_TYPES), ``ccf`` and ``length_mb`` (plus any
    labels, copied to the event table). Each event gets its own chromosome of
    length_mb + 2 x flank_mb with the event in the middle; the flanks carry the event's
    background state. Returns (genome_df, profile, events_df).
    """
    g_rows, p_rows, e_rows = [], [], []
    k = 0
    for length_mb, pieces in anchors:
        k += 1
        chrom, length = f"chr{k}", int(length_mb * MB)
        g_rows.append((chrom, length, 0, 0))
        p_rows += _profile_rows(chrom, length, [(int(s * MB), int(e * MB), a, b) for s, e, a, b in pieces])
    for ev in events:
        k += 1
        chrom = f"chr{k}"
        L = int(round(ev["length_mb"] * MB))
        fl = int(round(flank_mb * MB))
        length = L + 2 * fl
        bg, dv = EVENT_TYPES[ev["type"]]
        ccf = float(ev["ccf"])
        g_rows.append((chrom, length, 0, 0))
        p_rows.append((chrom, 0, fl, bg[0], bg[1], 1.0, np.nan, np.nan, 0.0))
        if ccf > 0.5:
            p_rows.append((chrom, fl, fl + L, dv[0], dv[1], ccf, bg[0], bg[1], 1.0 - ccf))
        else:
            p_rows.append((chrom, fl, fl + L, bg[0], bg[1], 1.0 - ccf, dv[0], dv[1], ccf))
        p_rows.append((chrom, fl + L, length, bg[0], bg[1], 1.0, np.nan, np.nan, 0.0))
        e_rows.append(dict(ev, chrom=chrom, start=fl, end=fl + L,
                           bg_a=bg[0], bg_b=bg[1], dv_a=dv[0], dv_b=dv[1]))
    genome_df = pd.DataFrame(g_rows, columns=["chrom", "length", "cen_start", "cen_end"])
    genome_df.attrs["name"] = "mini"
    prof = pd.DataFrame(p_rows, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1",
                                         "cn_a2", "cn_b2", "frac2"])
    return genome_df, prof, pd.DataFrame(e_rows)


def loh_genome():
    """Genome for the tumour-only versus matched-normal LOH experiment (V5).

    Six chromosomes: clonal deletion-LOH (1+0) and copy-neutral LOH (2+0) regions of
    several lengths, an amplified LOH (3+0), plus gains and a diploid chromosome.
    Returns (genome_df, profile).
    """
    spec = [
        (80, [(10, 40, 1, 0), (55, 75, 2, 1)]),
        (80, [(10, 50, 2, 0)]),
        (60, [(20, 30, 1, 0), (40, 45, 2, 0)]),
        (60, [(0, 20, 2, 2), (30, 50, 3, 0)]),
        (60, [(15, 25, 2, 0)]),
        (60, []),
    ]
    g_rows, p_rows = [], []
    for k, (length_mb, pieces) in enumerate(spec, start=1):
        chrom, length = f"chr{k}", int(length_mb * MB)
        g_rows.append((chrom, length, 0, 0))
        p_rows += _profile_rows(chrom, length, [(int(s * MB), int(e * MB), a, b) for s, e, a, b in pieces])
    genome_df = pd.DataFrame(g_rows, columns=["chrom", "length", "cen_start", "cen_end"])
    genome_df.attrs["name"] = "mini"
    prof = pd.DataFrame(p_rows, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1",
                                         "cn_a2", "cn_b2", "frac2"])
    return genome_df, prof


# --------------------------------------------------------------------------- #
# V8: homozygous deletions
# --------------------------------------------------------------------------- #
HOMDEL_SMALL_KB = [30, 50, 100, 250, 500]
HOMDEL_LARGE_KB = [1000, 3000]
HOMDEL_FLANK_MB = 4.0
"""Background on each side of a deletion (each deletion has its own chromosome)."""
CHUNK_MB = 30
"""Anchor and filler sequence is cut into chromosomes of at most 30 Mb: the exact pass-2
segmentation is superlinear in chromosome length, so short chromosomes keep V8 cheap."""
FILLER_MB = 600
"""Diploid filler: keeps clonal homozygous deletion near 1% of the genome, well below the
2% acceptance cap (Config.max_homdel_frac)."""


def homdel_genome(rep: int):
    """Genome for V8 (homozygous deletions). Every deletion sits in the middle of its own
    chromosome with 4 Mb of background on each side.

    - clonal 0+0 deletions of 30, 50, 100, 250 and 500 kb, three times each, on a 1+1
      background and three times each on a 1+0 (LOH) background;
    - 1 Mb on both backgrounds; 3 Mb on one background only (1+1 when ``rep`` is even, 1+0
      when odd), so that about 1% of the genome is at zero copies;
    - clonal anchors: 2+1 (30 Mb), 2+2 (20 Mb in a 30 Mb chromosome), and the 1+0
      background chromosomes themselves, so purity and ploidy are identifiable;
    - a 1+0 arm (two 15 Mb chromosomes) with subclonal deletions of the last copy
      (1+0 -> 0+0): 1 and 3 Mb, at CCF 0.3 and 0.6 (which size gets which CCF alternates
      with ``rep``);
    - diploid filler.
    Returns (genome_df, profile, homdels, subdels): homdels has chrom, start, end, size_kb,
    background ("1+1" or "1+0"), bg_total; subdels is an event table for
    evaluate.event_metrics.
    """
    g_rows, p_rows, hd = [], [], []
    k = [0]

    def chrom_name():
        k[0] += 1
        return f"chr{k[0]}"

    def clonal_chrom(length_mb, pieces, default=(1, 1)):
        c = chrom_name()
        L = int(length_mb * MB)
        g_rows.append((c, L, 0, 0))
        p_rows.extend(_profile_rows(c, L, [(int(a * MB), int(b * MB), x, y) for a, b, x, y in pieces], default))
        return c

    fl = int(HOMDEL_FLANK_MB * MB)
    for bg in ((1, 1), (1, 0)):
        sizes = HOMDEL_SMALL_KB * 3 + [1000]
        if (bg == (1, 1)) == (rep % 2 == 0):
            sizes = sizes + [3000]
        for kb in sizes:
            c = chrom_name()
            n = int(kb * 1000)
            L = n + 2 * fl
            g_rows.append((c, L, 0, 0))
            p_rows.extend(_profile_rows(c, L, [(fl, fl + n, 0, 0)], default=bg))
            hd.append(dict(chrom=c, start=fl, end=fl + n, size_kb=kb, background="+".join(map(str, bg)),
                           bg_total=sum(bg)))
    clonal_chrom(30, [(0, 30, 2, 1)])
    clonal_chrom(30, [(0, 20, 2, 2)])
    sub = []
    ccf_by_size = {1000: 0.3, 3000: 0.6} if rep % 2 == 0 else {1000: 0.6, 3000: 0.3}
    for kb in (1000, 3000):
        c = chrom_name()
        L = int(15 * MB)
        s0 = int(6 * MB)
        e0 = s0 + kb * 1000
        cc = ccf_by_size[kb]
        g_rows.append((c, L, 0, 0))
        p_rows.append((c, 0, s0, 1, 0, 1.0, np.nan, np.nan, 0.0))
        if cc > 0.5:
            p_rows.append((c, s0, e0, 0, 0, cc, 1, 0, 1.0 - cc))
        else:
            p_rows.append((c, s0, e0, 1, 0, 1.0 - cc, 0, 0, cc))
        p_rows.append((c, e0, L, 1, 0, 1.0, np.nan, np.nan, 0.0))
        sub.append(dict(type="del_last", ccf=cc, length_mb=kb / 1000, size_kb=kb, copy=0, chrom=c,
                        start=s0, end=e0, bg_a=1, bg_b=0, dv_a=0, dv_b=0))
    left = FILLER_MB
    while left > 0:
        clonal_chrom(min(CHUNK_MB, left), [])
        left -= CHUNK_MB
    genome_df = pd.DataFrame(g_rows, columns=["chrom", "length", "cen_start", "cen_end"])
    genome_df.attrs["name"] = "mini"
    prof = pd.DataFrame(p_rows, columns=["chrom", "start", "end", "cn_a1", "cn_b1", "frac1",
                                         "cn_a2", "cn_b2", "frac2"])
    return genome_df, prof, pd.DataFrame(hd), pd.DataFrame(sub)
