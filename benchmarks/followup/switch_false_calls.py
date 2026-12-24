"""Why does the switch model (Config.switch_rate > 0) add false subclonal calls? (P4 of 0.3.0)

For a sample of benchmark V3 genomes (simulated as the benchmark does: tumour-only, a
third of the genome at one cell fraction, the simulator's default phase switches), the
caller is run under several settings, each with the true purity and ploidy (the oracle
fit, so that only the calling differs). For every segment it records the truth it lies
on, its test against the best clonal state (p, deviations, which evidence the call rests
on) and the call. Segments of the designed events are left out.

    python benchmarks/followup/switch_false_calls.py --every 8 --out switch_segments.csv

Settings: v020 (all 0.3.0 switches off, switch_rate 0), v020_switch (the same with
switch_rate 0.15: what the cluster measured), A (0.3.0 defaults, switch_rate 0.15,
flip_frac 0.03), B (0.3.0 defaults, switch_rate 0, flip_frac 0.06).
"""
from __future__ import annotations

import argparse
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from wafel import fit, subclonal as sc  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import evaluate as ev  # noqa: E402
from wbench import experiments as X  # noqa: E402

OFF = dict(parsimony_tiebreak="any", covariate_refit=False, systematic_allowance=False, robust_pieces=False)
SETTINGS = {
    "v020": dict(OFF, switch_rate=0.0),
    "v020_switch": dict(OFF, switch_rate=0.15),
    "A": dict(switch_rate=0.15, flip_frac=0.03),
    "B": dict(switch_rate=0.0, flip_frac=0.06),
}


def _truth_of(seg: pd.DataFrame, truth: pd.DataFrame, edf: pd.DataFrame | None) -> pd.DataFrame:
    """Per segment: the truth row covering most of it, the share it covers, and whether
    the segment touches a designed event."""
    rows = []
    for s in seg.itertuples():
        t = truth[(truth["chrom"] == s.chrom) & (truth["end"] > s.start) & (truth["start"] < s.end)]
        ov = (np.minimum(t["end"], s.end) - np.maximum(t["start"], s.start)).to_numpy(float)
        k = int(np.argmax(ov)) if len(t) else -1
        ev_hit = False
        if edf is not None and len(edf):
            e = edf[(edf["chrom"] == s.chrom) & (edf["end"] > s.start) & (edf["start"] < s.end)]
            ev_hit = len(e) > 0
        if k < 0:
            rows.append(dict(t_state="", t_clonal=False, t_share=0.0, event=ev_hit))
            continue
        r = t.iloc[k]
        rows.append(dict(t_state=f"{int(r['n_maj1'])}+{int(r['n_min1'])}", t_clonal=not (r["frac2"] > 0),
                         t_share=float(ov[k] / (s.end - s.start)), event=ev_hit))
    return pd.DataFrame(rows)


def run_one(task: dict) -> list[dict]:
    _, edf, res, _, _ = X._run_events(task)
    out = []
    for name, over in SETTINGS.items():
        cfg = replace(Config(), **over)
        t0 = time.perf_counter()
        chain = ev.run_chain(res, cfg)
        orc = ev.run_oracle(chain, res.params, cfg)
        calls = orc.calls.reset_index(drop=True)
        prep = sc.systematic_view(sc.prepare(chain["segs"], chain["pieces"], chain["noise"], cfg), cfg)
        inp = fit._grid_input(prep.seg, cfg)
        psi = fit._psi_for_ploidy(inp, float(res.params["purity"]), float(res.params["ploidy"]))
        ct = sc.clonal_test(prep, float(res.params["purity"]), psi, cfg)
        tt = _truth_of(prep.seg, res.truth_segments, edf)
        for i, s in enumerate(prep.seg.itertuples()):
            mid = (s.start + s.end) // 2
            cc = calls[(calls["chrom"] == s.chrom) & (calls["start"] <= mid) & (calls["end"] > mid)]
            call = cc["call"].iloc[0] if len(cc) else ""
            flags = cc["flags"].iloc[0] if len(cc) else ""
            out.append(dict(key=f"{task['type']}_{task['ccf']}_{task['depth']}_{task['purity']}_{task['rep']}",
                            setting=name, chrom=s.chrom, start=s.start, end=s.end, mb=(s.end - s.start) / 1e6,
                            kind=int(prep.kind[i]), n_pieces=int(s.n_pieces), in_test=bool(ct.in_test[i]),
                            p=float(ct.p[i]), q=float(ct.q[i]), dev_b=float(ct.dev_b[i]), dev_r=float(ct.dev_r[i]),
                            margin_r=float(ct.margin_r), b_hat=float(prep.b_hat[i]), sub_test=bool(ct.subclonal[i]),
                            call=call, flags=flags, sigma_wave=float(chain["noise"].get("sigma_wave", np.nan)),
                            t_fit_s=round(time.perf_counter() - t0, 1), **tt.iloc[i].to_dict()))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--every", type=int, default=8, help="take every n-th V3 task")
    ap.add_argument("--out", type=Path, default=HERE / "switch_segments.csv")
    a = ap.parse_args()
    tasks = X.tasks_v3(False)[:: a.every]
    rows = []
    for k, t in enumerate(tasks, 1):
        rows += run_one(t)
        print(f"{k} of {len(tasks)} genomes", flush=True)
        pd.DataFrame(rows).to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
