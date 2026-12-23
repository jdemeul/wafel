"""Phasing statistics of simulated clonal LOH at purity 1, for calibrating the tag-error
profiles against the real-data measurements (definitions: wbench/phasing_stats.py).

    python benchmarks/realike/calibrate_phasing.py --out TABLE.tsv [--pieces] \
        --setting NAME:key=value,key=value ...

Each setting is applied on top of simulator defaults to the V9a `dev` genomes at purity 1
(both archetypes, timing_sd 0.008; the copy-number truth, hets and phaselets are those of
the benchmark genomes). ``--profile real_tags`` adds a setting equal to a named profile.
With --pieces the genome is also segmented to measure the minor share inside wafel's
pieces (about 10 s more per genome). One row per genome and setting.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from wafel import simulate as sim  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import evaluate as ev  # noqa: E402
from wbench import phasing_stats as ps  # noqa: E402
from wbench import realike as R  # noqa: E402


def _parse(s: str) -> tuple[str, dict]:
    name, _, kv = s.partition(":")
    out = {}
    for item in filter(None, kv.split(",")):
        k, v = item.split("=")
        out[k] = float(v)
    return name, out


def genomes():
    return [t for t in R.tasks_v9a("dev") if t["purity"] == 1.0 and t["tags"] == "real_tags" and t["timing_sd"] == 0.008]


def run(settings: dict[str, dict], pieces: bool) -> pd.DataFrame:
    import numpy as np
    rows = []
    for t in genomes():
        rng = np.random.default_rng(t["seed"])
        g, prof, _ = R.archetype_profile(rng, t["archetype"])
        for name, kw in settings.items():
            res = sim.simulate(prof, g, purity=1.0, depth=30, tumour_only=False, normal_depth=R.NORMAL_DEPTH,
                               seed=t["seed"], timing_sd=t["timing_sd"], **kw)
            pc = ev.run_chain(res, Config())["pieces"] if pieces else None
            st = ps.phasing_stats(res.hap, res.truth_segments, pc)
            rows.append(dict(setting=name, archetype=t["archetype"], seed=t["seed"], **kw, **st))
            print(name, t["archetype"], {k: round(v, 3) if isinstance(v, float) else v for k, v in st.items()},
                  flush=True)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--setting", action="append", default=[])
    ap.add_argument("--profile", action="append", default=[])
    ap.add_argument("--pieces", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    settings = dict(_parse(s) for s in a.setting)
    for p in a.profile:
        settings[p] = dict(sim.NOISE_PROFILES[p])
    df = run(settings, a.pieces)
    df.to_csv(a.out, sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
