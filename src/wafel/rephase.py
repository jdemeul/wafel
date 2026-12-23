"""Orient phaselet pieces and stitch them into haplotype blocks (docs/DESIGN.md, 4.7).

Within a phase set (phaselet) the H1/H2 labels are consistent, but between phase sets
they are arbitrary, so the likelihood marginalises over each piece's orientation. Once
a segment's major-haplotype fraction b is known, every piece of an allelically
imbalanced segment has a posterior orientation: the probability that its H1 is the
segment's major haplotype (:func:`wafel.lik.orientation_posterior`).

Stitching
---------
Confidently oriented pieces of an imbalanced segment all agree on which haplotype is
the major one, so they are phased relative to each other through the copy-number
imbalance. Segments are then linked to one another through phase sets: if phase set P
has confident pieces in segments S and T, then "major of S" and "major of T" are the
same physical haplotype exactly when the two pieces have the same orientation. This is
union-find with parity over segments; each connected component is a haplotype block
whose haplotype A is the major haplotype of its first (genome-order) segment.

Between consecutive confident pieces of one phase set, a link is only drawn when the
pieces lie in different segments (two pieces of one phase set in the same segment with
opposite orientations are a phase switch error, which segmentation has already split).
Links between the same two segments are pooled by vote, the strongest pairs are
joined first and a link that contradicts an earlier, stronger one is discarded (and
counted), so a single switch error near a segment boundary cannot flip a block.

Nothing is reported as placed that is not confidently oriented: pieces of balanced or
unphased segments, and weakly informative pieces, get ``hap_block = -1``.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import lik
from .io import chrom_sort_key
from .schema import Config

#: a piece is confidently oriented when the posterior that H1 is the major haplotype is
#: above this (or below 1 - this): a 1% error per piece, the same cut segmentation uses
#: to separate switch-error pieces
CONFIDENT_POSTERIOR = 0.99

#: output columns (order on disk)
PHASELET_COLUMNS = ["chrom", "start", "end", "ps", "segment_id", "n_h1", "n_h2",
                    "post_h1_major", "confident", "hap_block", "flip"]


class _ParityUnionFind:
    """Union-find in which each node carries its parity relative to its root."""

    def __init__(self, n: int):
        self.parent = np.arange(n)
        self.parity = np.zeros(n, np.int8)   # parity to parent

    def find(self, x: int) -> tuple[int, int]:
        """(root, parity of x relative to the root), with path compression."""
        path = []
        while self.parent[x] != x:
            path.append(x)
            x = self.parent[x]
        root = x
        # compress: walk back, accumulating parity to the root
        acc = 0
        for node in reversed(path):
            acc ^= int(self.parity[node])
            self.parity[node] = acc
            self.parent[node] = root
        return root, (int(self.parity[path[0]]) if path else 0)

    def union(self, a: int, b: int, rel: int) -> bool:
        """Join a and b with parity(a) xor parity(b) == rel. False if contradicted."""
        ra, pa = self.find(a)
        rb, pb = self.find(b)
        if ra == rb:
            return (pa ^ pb) == rel
        # attach the later root under the earlier one so that roots stay in genome order
        if rb < ra:
            ra, rb, pa, pb = rb, ra, pb, pa
        self.parent[rb] = ra
        self.parity[rb] = pa ^ pb ^ rel
        return True


#: segment flags under which pieces are never oriented: no allelic imbalance to orient
#: by (balanced), or the few tagged molecules are not evidence of the haplotypes
#: (deserts: clonal LOH in the tumour, or a germline run of homozygosity)
UNPLACED_FLAGS = frozenset({"balanced", "het_desert", "roh"})


def _imbalanced(calls: pd.DataFrame) -> np.ndarray:
    """Segments whose haplotype fraction orients pieces: phased, b > 0.5, none of
    UNPLACED_FLAGS and not a desert."""
    b = calls["b"].to_numpy(float)
    phased = calls["phased"].to_numpy(bool)
    flags = calls["flags"].fillna("").astype(str) if "flags" in calls.columns else \
        pd.Series([""] * len(calls))
    excluded = flags.str.split(";").map(lambda f: bool(UNPLACED_FLAGS & set(f))).to_numpy(bool).copy()
    if "desert" in calls.columns:
        excluded = excluded | calls["desert"].fillna(False).to_numpy(bool)
    return phased & np.isfinite(b) & (b > 0.5) & ~excluded


def rephase(calls: pd.DataFrame, pieces: pd.DataFrame, noise: dict,
            cfg: Config | None = None) -> pd.DataFrame:
    """Posterior orientation of every piece and haplotype blocks stitched across segments.

    Parameters
    ----------
    calls : the calls table (``FitResult.calls``): needs segment_id, chrom, start, b,
        phased and flags.
    pieces : the pieces keyed to the same segment ids (``FitResult.pieces``).
    noise : dict with ``phi_b`` (the estimated dispersion factor of the haplotype
        fraction) and ``rho_bb`` (``normalise.estimate_noise``). Piece counts are
        converted with :func:`wafel.lik.effective_counts` before any likelihood; the
        output keeps the raw counts.
    cfg : :class:`Config` (``eps_tag``).

    Returns
    -------
    One row per piece (``PHASELET_COLUMNS``), in genome order: ``post_h1_major`` is the
    posterior that the piece's H1 is its segment's major haplotype (0.5 in balanced or
    unphased segments); ``confident`` when it is beyond ``CONFIDENT_POSTERIOR``;
    ``hap_block`` the stitched block (-1 if not placed); ``flip`` True when H1 of the
    piece is haplotype B of its block. ``df.attrs`` holds the number of blocks, links
    used and links discarded as contradictory.
    """
    cfg = cfg or Config()
    for c in ("segment_id", "chrom", "start", "b", "phased"):
        if c not in calls.columns:
            raise ValueError(f"calls lack column {c!r}")
    for c in ("segment_id", "chrom", "start", "end", "ps", "n_h1", "n_h2"):
        if c not in pieces.columns:
            raise ValueError(f"pieces lack column {c!r}")
    for k in ("phi_b", "rho_bb"):
        if k not in noise:
            raise ValueError(f"noise lacks {k!r} (use normalise.estimate_noise)")
    rho_bb = float(noise["rho_bb"])
    phi_b = float(noise["phi_b"])

    seg = calls.copy()
    seg["_key"] = [chrom_sort_key(str(c)) for c in seg["chrom"]]
    seg = seg.sort_values(["_key", "start"], kind="stable").reset_index(drop=True)
    seg_idx = pd.Series(np.arange(len(seg)), index=seg["segment_id"].to_numpy())
    if seg_idx.index.duplicated().any():
        raise ValueError("calls have duplicated segment_id values")
    imb = _imbalanced(seg)

    pc = pieces[["chrom", "start", "end", "ps", "segment_id", "n_h1", "n_h2"]].copy()
    missing = ~pc["segment_id"].isin(seg_idx.index)
    if missing.any():
        raise ValueError(f"{int(missing.sum())} pieces refer to segment ids not in calls")
    pc["_seg"] = seg_idx.loc[pc["segment_id"].to_numpy()].to_numpy()
    pc["_key"] = [chrom_sort_key(str(c)) for c in pc["chrom"]]
    pc = pc.sort_values(["_key", "start", "end"], kind="stable").reset_index(drop=True)

    a = pc["n_h1"].to_numpy(float)
    n = a + pc["n_h2"].to_numpy(float)
    si = pc["_seg"].to_numpy(np.int64)
    b_seg = seg["b"].to_numpy(float)[si]
    on = imb[si] & (n > 0)
    post = np.full(len(pc), 0.5)
    if on.any():
        a_eff, n_eff = lik.effective_counts(a[on], n[on], phi_b)
        if cfg.switch_rate > 0:
            chain = pc.loc[on].groupby(["_seg", "chrom", "ps"], sort=False).ngroup()
            mid = (pc["start"] + pc["end"]).to_numpy(float)[on] / 2
            post[on] = lik.chain_orientation_posterior(a_eff, n_eff, b_seg[on], chain, mid, rho_bb,
                                                       cfg.eps_tag, cfg.switch_rate)
        else:
            post[on] = lik.orientation_posterior(a_eff, n_eff, b_seg[on], rho_bb, cfg.eps_tag)
    conf = on & ((post > CONFIDENT_POSTERIOR) | (post < 1.0 - CONFIDENT_POSTERIOR))
    sign = np.where(post > 0.5, 0, 1)   # 0: H1 is the segment's major haplotype

    # ---- links between segments through phase sets --------------------------
    votes: dict[tuple[int, int], list[float]] = {}   # (S, T) -> [weight rel 0, weight rel 1]
    cidx = np.flatnonzero(conf)
    if cidx.size:
        cp = pc.iloc[cidx]
        for _, grp in cp.groupby(["chrom", "ps"], sort=False):
            rows = grp.index.to_numpy()        # already in genome order
            for u, v in zip(rows[:-1], rows[1:]):
                s, t = int(si[u]), int(si[v])
                if s == t:
                    continue                    # same segment: switch error or re-split
                if s > t:
                    s, t = t, s
                rel = int(sign[u] ^ sign[v])
                w = float(min(n[u], n[v]))      # evidence: the weaker of the two pieces
                                                # (raw counts; phi scales all alike)
                votes.setdefault((s, t), [0.0, 0.0])[rel] += w

    uf = _ParityUnionFind(len(seg))
    order = sorted(votes.items(), key=lambda kv: -abs(kv[1][0] - kv[1][1]))
    n_used = n_conflict = n_tied = 0
    for (s, t), (w0, w1) in order:
        if w0 == w1:
            n_tied += 1
            continue
        if uf.union(s, t, 0 if w0 > w1 else 1):
            n_used += 1
        else:
            n_conflict += 1

    # ---- blocks: components of segments with at least one confident piece ----
    has_conf = np.zeros(len(seg), bool)
    has_conf[si[conf]] = True
    root = np.full(len(seg), -1)
    par = np.zeros(len(seg), np.int64)
    for i in np.flatnonzero(has_conf):
        root[i], par[i] = uf.find(int(i))
    # number blocks in genome order of their first segment; A = major of that segment
    block_of_root: dict[int, int] = {}
    first_par: dict[int, int] = {}
    for i in np.flatnonzero(has_conf):         # segments are in genome order
        r = int(root[i])
        if r not in block_of_root:
            block_of_root[r] = len(block_of_root)
            first_par[r] = int(par[i])
    seg_block = np.full(len(seg), -1)
    seg_major_is_b = np.zeros(len(seg), bool)
    for i in np.flatnonzero(has_conf):
        r = int(root[i])
        seg_block[i] = block_of_root[r]
        seg_major_is_b[i] = bool(par[i] ^ first_par[r])

    hap_block = np.where(conf, seg_block[si], -1)
    h1_is_major = sign == 0
    flip = conf & (h1_is_major == seg_major_is_b[si])   # H1 is B: major is B and H1 major, or ...

    out = pd.DataFrame({
        "chrom": pc["chrom"].astype(str).to_numpy(),
        "start": pc["start"].to_numpy(np.int64),
        "end": pc["end"].to_numpy(np.int64),
        "ps": pc["ps"].to_numpy(np.int64),
        "segment_id": pc["segment_id"].to_numpy(np.int64),
        "n_h1": pc["n_h1"].to_numpy(float),
        "n_h2": pc["n_h2"].to_numpy(float),
        "post_h1_major": post,
        "confident": conf,
        "hap_block": hap_block.astype(np.int64),
        "flip": flip,
    })[PHASELET_COLUMNS]
    out.attrs.update(dict(n_blocks=len(block_of_root), n_links_used=n_used,
                          n_links_conflicting=n_conflict, n_links_tied=n_tied,
                          n_confident=int(conf.sum()), n_pieces=len(out)))
    return out


def block_spans(phaselets: pd.DataFrame) -> pd.DataFrame:
    """Extent of each haplotype block: chrom, hap_block, start, end, n_pieces, length.

    The extent runs from the first to the last confidently placed piece of the block;
    pieces in between that are not placed (balanced segments, weak pieces) are not
    phased by it.
    """
    placed = phaselets[phaselets["hap_block"] >= 0]
    if placed.empty:
        return pd.DataFrame(columns=["chrom", "hap_block", "start", "end", "n_pieces", "length"])
    g = placed.groupby("hap_block", sort=True).agg(chrom=("chrom", "first"), start=("start", "min"),
                                                   end=("end", "max"), n_pieces=("ps", "size"))
    g = g.reset_index()
    g["length"] = g["end"] - g["start"]
    return g[["chrom", "hap_block", "start", "end", "n_pieces", "length"]]


def n50(lengths) -> float:
    """Length-weighted median (N50) of a set of lengths; NaN if empty."""
    x = np.sort(np.asarray(lengths, float))[::-1]
    if x.size == 0:
        return float("nan")
    c = np.cumsum(x)
    return float(x[np.searchsorted(c, 0.5 * c[-1])])
