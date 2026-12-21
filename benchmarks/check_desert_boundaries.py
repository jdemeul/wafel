"""Which called boundaries on the V1 calibration genomes have no true copy-number boundary
nearby, and are they het-desert edges?  Run: python3 benchmarks/check_desert_boundaries.py"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbench import evaluate as ev, experiments as ex  # noqa: E402

from wafel import simulate as sim  # noqa: E402
from wafel.schema import Config  # noqa: E402

v1 = pd.read_csv(Path(__file__).resolve().parent / "results" / "v1.tsv", sep="\t")
called = unmatched = desert = 0
for _, t in v1[v1.profile == "aberrant"].iterrows():
    g, prof = ex._mini_clonal_profile(int(t.seed), False)
    matched = t["mode"] == "matched"
    res = sim.simulate(prof, g, purity=t.purity, depth=t.depth, tumour_only=not matched,
                       normal_depth=30.0 if matched else None, seed=int(t.seed))
    c = ev.run_chain(res, Config())["fr"].calls.reset_index(drop=True)
    tb = ev.truth_boundaries(ev._present(res.truth_segments))
    for i in range(len(c) - 1):
        a, b = c.iloc[i], c.iloc[i + 1]
        if a.chrom != b.chrom or b.start - a.end > Config().max_gap:
            continue
        called += 1
        tt = tb.get(a.chrom, np.zeros(0))
        if tt.size == 0 or np.min(np.abs(tt - (a.end + b.start) / 2)) > ev.BP_TOL:
            unmatched += 1
            desert += bool(a.desert) or bool(b.desert)
print(f"called boundaries {called}; without a true boundary within tolerance {unmatched}; "
      f"of those at a het-desert edge {desert}; other {unmatched - desert}")
