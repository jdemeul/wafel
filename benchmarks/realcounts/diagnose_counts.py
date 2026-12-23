#!/usr/bin/env python
"""What the real count tables show about wafel's false subclonal calls (plan 0.3.0, amendment
of 23 December 2026, night).

Inputs, none of them in the repository:
  --fit DIR      output of `wafel fit` (0.2.0, matched) for COLO829 and HG008, as written by
                 d1_check.py: <line>.segments.tsv, .solutions.tsv, .bins.tsv.gz, .run.json
  --counts DIR   the count tables <line>-PB_{T,N}.hap.tsv.gz
  --old-calls    validation/real/results/stage1_subclonal_calls.tsv (branch real-data)
  --src TREE     wafel source tree whose expected_rb is used (0.2.0)

Sections printed:
  1  large subclonal calls on clonal truth: do depth and haplotypes agree on one subclone?
  2  the two estimates of sigma_wave on the normalised bins
  3  haplotype balance per phase set: the normal, and balanced tumour segments
  4  share of molecules on the minority side of their piece in LOH, pieces uncut and cut
  5  depth ratio against GC averaged over 1 Mb, within and between segments
  6  emulation of the planned rules on the 0.2.0 segments (margins only, no refit)
  7  LOH: stretches whose labels are inverted against the rest of their piece, by length
With --targets-out the classes of section 6 are written as the target table of check D1.

Run through the Claude Science submit tool or plain python; about one minute.
"""
import argparse
import json
import sys

import numpy as np
import pandas as pd

AUTO = [f"chr{i}" for i in range(1, 23)]
LINES = ("COLO829", "HG008")
# regions the real-data report judges to hold real subclones (hg38)
REAL = {"COLO829": [("chr1", 0, 123400000), ("chr10", 0, 39800000), ("chr18", 0, 80373285), ("chr8", 0, 145138636)],
        "HG008": [("chr1", 123400000, 248956422), ("chr2", 93900000, 242193529), ("chr10", 0, 133797422)]}


def mad_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def one(v):
    return float(np.atleast_1d(v)[0])


def overlap_mb(df, chrom, start, end):
    k = df[(df.chrom == chrom) & (df.end > start) & (df.start < end)]
    return float((np.minimum(k.end, end) - np.maximum(k.start, start)).sum() / 1e6)


def segment_deviations(seg, rho, psi, expected_rb):
    """Phased autosomal segments with their nearest clonal state and deviations from it."""
    s = seg.copy()
    s["Mb"] = (s.end - s.start) / 1e6
    keep = (s.chrom.isin(AUTO) & s.phased & s.b.notna() & (s.normal_cn == 2) & s.n_maj_raw.notna()
            & s.n_min_raw.notna() & ~s["flags"].fillna("").str.contains("high_cn|desert"))
    s = s[keep].copy()
    rows = []
    for t in s.itertuples():
        am, an = max(t.n_maj_raw, 0.0), max(t.n_min_raw, 0.0)
        cands = {(max(a, b_), min(a, b_)) for a in (np.floor(am), np.ceil(am)) for b_ in (np.floor(an), np.ceil(an))}
        best = None
        for a, b_ in cands:
            r_e, b_e = (one(v) for v in expected_rb(a, b_, rho, psi, 2))
            d = ((t.r - r_e) / max(t.se_r, 1e-4)) ** 2 + ((t.b - b_e) / max(t.se_b, 1e-4)) ** 2
            if best is None or d < best[0]:
                best = (d, a, b_, r_e, b_e)
        _, a, b_, r_e, b_e = best
        rows.append((a, b_, r_e, b_e, t.r / max(r_e, 0.05) - 1, t.b - b_e))
    s[["cm", "cn", "r_e", "b_e", "dev_r", "dev_b"]] = np.array(rows)
    return s


def section1(calls, sol, expected_rb):
    print("\n## 1. Subclonal calls of 5 Mb or more with most of their length on clonal truth (cluster's 0.2.0 calls)")
    print("   f_r, f_b: share of cells in the one-copy neighbour state that depth alone and haplotypes alone ask for")
    for line in LINES:
        rho, psi = float(sol[line].purity), float(sol[line].psi)
        c = calls[(calls.line == line) & (calls["mode"] == "TN") & (calls.share_on_clonal_truth >= 0.5)
                  & calls.truth_maj.notna() & (calls.Mb >= 5)].copy()
        out = []
        fs = np.linspace(0, 1, 1001)
        for row in c.itertuples():
            a, b = row.truth_maj, row.truth_min
            r_e, b_e = (one(v) for v in expected_rb(a, b, rho, psi, 2))
            best = None
            for (da, db), name in (((1, 0), "gain_maj"), ((-1, 0), "loss_maj"), ((0, 1), "gain_min"), ((0, -1), "loss_min")):
                x, y = a + da, b + db
                if x < 0 or y < 0:
                    continue
                rr, bb = expected_rb((1 - fs) * a + fs * x, (1 - fs) * b + fs * y, rho, psi, 2)
                f_r = (row.r - r_e) / (rr[-1] - r_e)
                k = int(np.argmin(np.abs(bb - row.b)))
                k2 = int(round(float(np.clip(f_r, 0, 1)) * 1000))
                mis = abs(bb[k2] - row.b) + (0 if 0 <= f_r <= 1 else 1)
                if best is None or mis < best[0]:
                    best = (mis, name, f_r, fs[k], abs(bb[k2] - row.b))
            out.append(dict(chrom=row.chrom, start=row.start, end=row.end, Mb=row.Mb, truth=f"{a:.0f}+{b:.0f}",
                            r=row.r, b=row.b, depth_only=row.depth_only, dev_r=row.r / r_e - 1, dev_b=row.b - b_e,
                            neighbour=best[1], f_r=best[2], f_b=best[3], b_misfit_at_f_r=best[4]))
        df = pd.DataFrame(out).sort_values("Mb", ascending=False)
        print(f"\n{line}: {len(df)} calls, {df.Mb.sum():.0f} Mb")
        print(df.round(3).to_string(index=False))


def wave_estimates(bins, segments, kappa, col="ratio"):
    """(lag estimate, within-segment estimate) of the relative SD of 1 Mb window means."""
    b = bins.copy()
    b["w1"] = b.start // 1_000_000
    w = b.groupby(["chrom", "w1"]).agg(m=(col, "mean"), gc=("gc", "mean"), n=(col, "size"),
                                       reads=("n_reads", "sum"), readsn=("n_reads_normal", "sum")).reset_index()
    w = w[w.n >= 50].copy()
    sv = float(np.median(kappa * (1 / w.reads + 1 / w.readsn)))
    lag = w.merge(w.assign(w1=w.w1 - 5), on=["chrom", "w1"], suffixes=("", "_b"))
    v_lag = max(mad_sd(np.log(lag.m_b / lag.m)) ** 2 / 2 - sv, 0)
    w["seg"] = -1
    for t in segments[(segments.end - segments.start) >= 3e6].itertuples():
        k = (w.chrom == t.chrom) & (w.w1 * 1e6 >= t.start) & ((w.w1 + 1) * 1e6 <= t.end)
        w.loc[k, "seg"] = t.segment_id
    big = segments[(segments.end - segments.start) >= 10e6].segment_id
    k = w[w.seg.isin(big)]
    dev = np.log(k.m) - np.log(k.groupby("seg").m.transform("median"))
    v_in = max(mad_sd(dev) ** 2 - sv, 0)
    return float(np.sqrt(v_lag)), float(np.sqrt(v_in)), float(np.sqrt(sv)), w


def merge_haps(counts, line, seg):
    T = pd.read_csv(f"{counts}/{line}-PB_T.hap.tsv.gz", sep="\t")
    N = pd.read_csv(f"{counts}/{line}-PB_N.hap.tsv.gz", sep="\t")
    m = T[T.chrom.isin(AUTO)].merge(N[N.chrom.isin(AUTO)], on=["chrom", "start", "end", "ps"], how="outer",
                                    suffixes=("_t", "_n")).fillna(0.0)
    for c in ("seg", "cm", "cn"):
        m[c] = np.nan
    m["call"] = ""
    for chrom, sc in seg.sort_values(["chrom", "start"]).groupby("chrom"):
        k = m.chrom == chrom
        idx = np.searchsorted(sc.start.values, m.loc[k, "start"].values, side="right") - 1
        ii = np.clip(idx, 0, len(sc) - 1)
        ok = (idx >= 0) & (m.loc[k, "start"].values < sc.end.values[ii])
        m.loc[k, "seg"] = np.where(ok, sc.segment_id.values[ii], np.nan)
        m.loc[k, "cm"] = np.where(ok, sc.cm.values[ii], np.nan)
        m.loc[k, "cn"] = np.where(ok, sc.cn.values[ii], np.nan)
        m.loc[k, "call"] = np.where(ok, sc.call.values[ii], "")
    return m


def inverted_stretches(loh):
    """Runs of 10 kb bins whose majority label is opposite to that of their piece (phase set by segment)."""
    d = loh.copy()
    d["n"] = d.n_h1_t + d.n_h2_t
    d = d[d.n > 0].sort_values(["seg", "ps", "start"])
    runs, tot_mol, tot_mb, minor_bin, n_pieces = [], 0.0, 0.0, 0.0, 0
    for _, g in d.groupby(["seg", "ps"], sort=False):
        if g.n.sum() < 200 or len(g) < 5:
            continue
        n_pieces += 1
        h1, h2, n, st = g.n_h1_t.values, g.n_h2_t.values, g.n.values, g.start.values
        a = h1 if h1.sum() >= h2.sum() else h2
        inv = (a / n < 0.5) & (n >= 6)
        tot_mol += n.sum()
        tot_mb += len(g) * 0.01
        minor_bin += np.minimum(a, n - a).sum()
        i = 0
        while i < len(g):
            if inv[i]:
                j = i
                while j + 1 < len(g) and inv[j + 1] and st[j + 1] - st[j] <= 30000:
                    j += 1
                runs.append(dict(kb=(st[j] + 10000 - st[i]) / 1e3, mol=n[i:j + 1].sum(), edge=(i == 0) or (j == len(g) - 1)))
                i = j + 1
            else:
                i += 1
    R = pd.DataFrame(runs)
    print(f"## 7. LOH, {n_pieces} pieces of 200 molecules or more, {tot_mb:.0f} Mb: minority against the bin's own majority "
          f"{minor_bin / tot_mol * 100:.2f}%; inverted stretches {len(R)} ({len(R) / tot_mb:.2f} per Mb) holding "
          f"{R.mol.sum() / tot_mol * 100:.2f}% of the molecules; at the edge of their piece {R.edge.mean() * 100:.0f}% "
          f"({R[R.edge].mol.sum() / R.mol.sum() * 100:.0f}% of their molecules)")
    cls = pd.cut(R.kb, [0, 10, 30, 100, 300, 1000, 1e9], labels=["10 kb", "20-30 kb", "40-100 kb", "110-300 kb", "0.3-1 Mb", ">1 Mb"])
    t = R.groupby(cls, observed=False).agg(n=("kb", "size"), mol=("mol", "sum"))
    t["share_of_stretches_%"] = t.n / len(R) * 100
    t["per_Mb"] = t.n / tot_mb
    t["share_of_all_molecules_%"] = t.mol / tot_mol * 100
    print(t.drop(columns="mol").round(3).to_string())
    print("   length quantiles 50/75/90/99% (kb):", [float(R.kb.quantile(q)) for q in (.5, .75, .9, .99)])
    per = d.groupby(["seg", "ps"]).agg(h1=("n_h1_t", "sum"), h2=("n_h2_t", "sum"))
    per["n"] = per.h1 + per.h2
    per = per[per.n >= 500]
    per["minor"] = np.minimum(per.h1, per.h2) / per.n
    hi = per.minor > 0.1
    print(f"   pieces of 500 molecules or more: {len(per)}; minority share median {per.minor.median() * 100:.2f}%, 90% "
          f"{per.minor.quantile(.9) * 100:.2f}%; above 10%: {hi.mean() * 100:.1f}% of pieces, holding "
          f"{(per.minor * per.n)[hi].sum() / (per.minor * per.n).sum() * 100:.0f}% of the minority molecules")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fit", required=True)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--old-calls", required=True)
    ap.add_argument("--src", required=True)
    ap.add_argument("--targets-out", default=None)
    args = ap.parse_args()
    sys.path.insert(0, f"{args.src}/src")
    from wafel.subclonal import expected_rb
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 300)
    pd.set_option("display.max_columns", 40)

    calls = pd.read_csv(args.old_calls, sep="\t")
    sol = {l: pd.read_csv(f"{args.fit}/{l}.solutions.tsv", sep="\t").iloc[0] for l in LINES}
    for l in LINES:
        print(f"{l}: purity {sol[l].purity:.4f}, ploidy {sol[l].ploidy:.3f}")
    section1(calls, sol, expected_rb)

    summary, targets = [], []
    for line in LINES:
        print(f"\n================ {line}")
        rho, psi = float(sol[line].purity), float(sol[line].psi)
        sall = pd.read_csv(f"{args.fit}/{line}.segments.tsv", sep="\t")
        s = segment_deviations(sall, rho, psi, expected_rb)
        noise = json.load(open(f"{args.fit}/{line}.run.json"))["noise"]
        b = pd.read_csv(f"{args.fit}/{line}.bins.tsv.gz", sep="\t")
        b = b[b.chrom.isin(AUTO) & ~b["mask"] & np.isfinite(b.ratio) & np.isfinite(b.gc)].copy()

        # ---- 2. wave estimates
        s_lag, s_in, s_samp, w = wave_estimates(b, sall, noise["kappa"])
        print(f"## 2. sigma_wave, relative SD of 1 Mb window means: windows 5 Mb apart {s_lag:.4f}, within segments of "
              f"10 Mb or more {s_in:.4f}; sampling SD of one window {s_samp:.4f}")

        # ---- 3. haplotype balance
        m = merge_haps(args.counts, line, s)
        g = m.groupby(["chrom", "ps"]).agg(h1n=("n_h1_n", "sum"), h2n=("n_h2_n", "sum"), start=("start", "min"),
                                           end=("end", "max")).reset_index()
        g["nn"] = g.h1n + g.h2n
        g["pn"] = g.h1n / g.nn
        print("## 3. haplotype balance per phase set")
        for lo, hi in ((200, 1000), (1000, 5000), (5000, 1e9)):
            k = g[(g.nn >= lo) & (g.nn < hi)]
            z = (k.pn - 0.5) / np.sqrt(0.25 / k.nn)
            print(f"   normal, {lo:.0f} to {hi:.0f} tagged molecules: {len(k)} phase sets, median length "
                  f"{((k.end - k.start) / 1e6).median():.2f} Mb, SD of z by MAD {mad_sd(z):.2f} (binomial: 1)")
        bal = m[(m.cm == m.cn) & (m.cm >= 1) & m.seg.notna()]
        gb = bal.groupby(["seg", "ps"]).agg(h1n=("n_h1_n", "sum"), h2n=("n_h2_n", "sum"), h1t=("n_h1_t", "sum"),
                                            h2t=("n_h2_t", "sum"), call=("call", "first")).reset_index()
        gb["nn"] = gb.h1n + gb.h2n
        gb["nt"] = gb.h1t + gb.h2t
        k = gb[(gb.nn >= 1000) & (gb.nt >= 1000)].copy()
        k["pn"] = k.h1n / k.nn
        k["pt"] = k.h1t / k.nt
        exp_abs = lambda n: float(np.mean(0.5 * np.sqrt(2 / np.pi) / np.sqrt(n)))
        for name in ("clonal", "subclonal"):
            kk = k[k.call == name]
            if len(kk) > 20:
                print(f"   tumour, balanced segments called {name}: {len(kk)} pieces of 1,000 molecules or more; mean distance "
                      f"from 0.5 {abs(kk.pt - 0.5).mean():.4f} (binomial {exp_abs(kk.nt):.4f}); the normal in the same pieces "
                      f"{abs(kk.pn - 0.5).mean():.4f} (binomial {exp_abs(kk.nn):.4f}); correlation tumour with normal "
                      f"{np.corrcoef(kk.pt - 0.5, kk.pn - 0.5)[0, 1]:.2f}")

        # ---- 4. minority share in LOH
        loh = m[(m.cn == 0) & (m.cm >= 1) & m.seg.notna()].copy()
        loh["seg_mb"] = loh.seg.map(s.set_index("segment_id").Mb)

        def pooled(df, cut):
            key = ["seg", "ps"] + ([df.start // cut] if cut else [])
            a = df.groupby(key).agg(h1=("n_h1_t", "sum"), h2=("n_h2_t", "sum"))
            return float(np.minimum(a.h1, a.h2).sum() / (a.h1 + a.h2).sum())
        print("## 4. share of tagged molecules on the minority side of their piece, segments with an LOH state")
        for nm, df in (("all", loh), ("10 Mb or more", loh[loh.seg_mb >= 10]), ("under 3 Mb", loh[loh.seg_mb < 3])):
            txt = "; ".join(f"{'uncut' if not c else str(int(c / 1e3)) + ' kb'} {pooled(df, c) * 100:.2f}%"
                            for c in (0, 2_000_000, 1_000_000, 500_000, 250_000, 100_000, 50_000, 10_000))
            print(f"   {nm} ({df.seg.nunique()} segments): {txt}")

        # ---- 7. inverted stretches in LOH (printed here, numbered 7)
        inverted_stretches(loh)

        # ---- 5. megabase GC
        ws = w[w.seg >= 0].copy()
        ws["y"] = np.log(ws.m) - np.log(ws.groupby("seg").m.transform("mean"))
        ws["x"] = ws.gc - ws.groupby("seg").gc.transform("mean")
        ok = ws.y.abs() < 0.3
        slope = float(np.polyfit(ws.x[ok], ws.y[ok], 1)[0])       # segments of 3 Mb or more: used in section 6
        seglen = (sall.set_index("segment_id").end - sall.set_index("segment_id").start)
        ok5 = ok & (ws.seg.map(seglen) >= 5e6)
        w5 = ws[ok5].copy()
        w5["y"] = np.log(w5.m) - np.log(w5.groupby("seg").m.transform("mean"))
        w5["x"] = w5.gc - w5.groupby("seg").gc.transform("mean")
        slope5 = float(np.polyfit(w5.x, w5.y, 1)[0])
        r_in = float(np.corrcoef(w5.x, w5.y)[0, 1])
        bi = {c: d for c, d in b.groupby("chrom")}
        gseg = []
        for t in s.itertuples():
            d = bi[t.chrom]
            kk = d[(d.start >= t.start) & (d.end <= t.end)]
            gseg.append(kk.gc.mean() if len(kk) else np.nan)
        s["gc"] = gseg
        q = s[(s.Mb >= 3) & (s.dev_b.abs() < 0.01) & (s.dev_r.abs() < 0.2)]
        print(f"## 5. log depth ratio against 1 Mb GC: within segments of 5 Mb or more ({len(w5)} windows of 1 Mb) slope "
              f"{slope5:.3f} per unit GC, r {r_in:.2f} (segments of 3 Mb or more: slope {slope:.3f}); between segments of 3 Mb or more with b within 0.01 of a clonal value "
              f"({len(q)} segments, {q.Mb.sum():.0f} Mb) r {np.corrcoef(q.gc, q.dev_r)[0, 1]:.2f}, SD of their depth "
              f"deviation {q.dev_r.std():.4f}")

        # ---- 6. emulation of the planned rules, margins only
        gc0 = float(w.gc.mean())
        w["ratio_c"] = w.m * np.exp(-slope * (w.gc - gc0))
        bc = b.copy()
        bc["gc1"] = bc.groupby(["chrom", bc.start // 1_000_000]).gc.transform("mean")
        bc["ratio_c"] = bc.ratio * np.exp(-slope * (bc.gc1 - gc0))
        a_lag, a_in, _, _ = wave_estimates(bc, sall, noise["kappa"], col="ratio_c")
        print(f"## 6. after a linear correction for 1 Mb GC: sigma_wave {a_lag:.4f} (5 Mb apart), {a_in:.4f} (within segments)")
        s["dev_r_c"] = (1 + s.dev_r) * np.exp(-slope * (s.gc - gc0)) - 1
        cl = s[(s.call == "clonal") & (s.Mb >= 1)]
        o = np.argsort(cl.dev_r_c.values)
        cw = np.cumsum(cl.Mb.values[o]) / cl.Mb.sum()
        s["dev_r_c"] -= float(cl.dev_r_c.values[o][np.searchsorted(cw, 0.5)])
        sub = s[s.call == "subclonal"].copy()
        old = calls[(calls.line == line) & (calls["mode"] == "TN") & (calls.share_on_clonal_truth >= 0.5)]

        def cls(t):
            k = old[(old.chrom == t.chrom) & (old.end > t.start) & (old.start < t.end)]
            if not len(k):
                return "not_on_clonal_truth", None
            ov = (np.minimum(k.end, t.end) - np.maximum(k.start, t.start)).values
            if ov.sum() < 0.5 * (t.end - t.start):
                return "not_on_clonal_truth", None
            j = k.iloc[int(np.argmax(ov))]
            if bool(j.depth_only):
                return "depth_only", j
            if pd.notna(j.truth_maj) and j.truth_maj != j.truth_min and t.dev_b < 0 and abs(t.dev_r) < 0.05:
                return "towards_half", j
            return "other", j
        cc = [cls(t) for t in sub.itertuples()]
        sub["cls"] = [c[0] for c in cc]
        for t, (c, j) in zip(sub.itertuples(), cc):
            if j is not None:
                targets.append(dict(line=line, chrom=t.chrom, start=int(t.start), end=int(t.end), Mb=round(t.Mb, 2), cls=c,
                                    truth_maj=j.truth_maj, truth_min=j.truth_min, r=round(t.r, 4), b=round(t.b, 4),
                                    dev_r=round(t.dev_r, 4), dev_b=round(t.dev_b, 4)))
        rules = {"0.2.0": (0.0, 0.0, False), "wave margin": (max(s_lag, s_in), 0.0, False),
                 "GC + wave margin": (max(a_lag, a_in), 0.0, True),
                 "GC + wave margin + flip 0.03": (max(a_lag, a_in), 0.03, True),
                 "GC + wave margin + flip 0.06": (max(a_lag, a_in), 0.06, True)}
        for label, (sw, flip, corrected) in rules.items():
            mr = max(0.03, 3 * sw)
            dr = (sub.dev_r_c if corrected else sub.dev_r).abs()
            far_b = (sub.dev_b >= 0.01) | (-sub.dev_b >= 0.01 + 2 * flip * (sub.b_e - 0.5))
            keep = (dr >= mr) | far_b
            row = dict(line=line, rule=label, margin_r=round(mr, 3), subclonal_Mb=round(sub[keep].Mb.sum()))
            for c in ("depth_only", "towards_half", "other", "not_on_clonal_truth"):
                row[c] = f"{sub[keep & (sub.cls == c)].Mb.sum():.0f}/{sub[sub.cls == c].Mb.sum():.0f}"
            for chrom, a, e in REAL[line]:
                row["real_" + chrom] = f"{overlap_mb(sub[keep], chrom, a, e):.0f}/{overlap_mb(sub, chrom, a, e):.0f}"
            summary.append(row)
    print("\n## 6. megabases still called subclonal / called by 0.2.0, by class (autosomes, phased segments)")
    print(pd.DataFrame(summary).to_string(index=False))
    if args.targets_out:
        pd.DataFrame(targets).to_csv(args.targets_out, sep="\t", index=False)
        print(f"\nwrote {len(targets)} target segments to {args.targets_out}")


if __name__ == "__main__":
    main()
