"""Gate F5 of 0.3.0 against the field that is left after the covariate correction.

For every cached V9a genome: the robust SD (1.4826 MAD) of the 1 Mb window means of the
true log timing field (cache track ``timing``) minus the correction the covariate refit
applied (log of expected depth after the refit over before it, centred), over the windows
estimate_waves uses (unmasked autosomal bins, at least half a window). Next to it the
sigma_wave estimates of the final segmentation, both lag variants. Table: one row per
genome.

    python benchmarks/followup/f5_residual_field.py --cache-dir DIR --out f5_residual_field.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from wafel import normalise as nz, pipeline  # noqa: E402
from wafel.schema import Config  # noqa: E402
from wbench import realike as RL  # noqa: E402

MAD = 1.4826


def robust_sd(x: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    return float(MAD * np.median(np.abs(x - np.median(x))))


def one(path, cfg: Config) -> dict:
    c = RL.load(path)
    task = c["task"]
    het = replace_het(cfg, c["normal_bins"] is not None)
    first = nz.normalise(c["bins"], normal_bins=c["normal_bins"], cfg=het)
    bins, noise, segs, _ = pipeline.segment_tables(c["bins"], c["hap"], het, normal_bins=c["normal_bins"])
    b = bins.reset_index(drop=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = np.log(b["expected"].to_numpy(float) / first["expected"].to_numpy(float))
    tim = c["covariates"]["timing"].to_numpy(float) if c.get("covariates") is not None else np.ones(len(b))
    field = np.log(tim)
    use = (~b["mask"].to_numpy(bool)) & nz._autosomal(b["chrom"]) & np.isfinite(corr) & np.isfinite(field)
    corr = corr - np.median(corr[use])
    df = pd.DataFrame({"c": b["chrom"].to_numpy()[use], "w": b["start"].to_numpy()[use] // 1_000_000,
                       "f": field[use], "r": field[use] - corr[use], "one": 1})
    k = int(round(1_000_000 / float(np.median(b["end"] - b["start"]))))
    g = df.groupby(["c", "w"]).agg(f=("f", "mean"), r=("r", "mean"), n=("one", "sum"))
    g = g[g["n"] >= 0.5 * k]
    return dict(key=task.get("key"), archetype=task.get("archetype"), purity=task.get("purity"),
                tags=task.get("tags"), timing_sd=task.get("timing_sd"),
                timing_sd_realised=c["params"].get("timing_sd_realised", np.nan),
                field_sd_1mb=robust_sd(g["f"].to_numpy()), residual_sd_1mb=robust_sd(g["r"].to_numpy()),
                sigma_wave=noise.get("sigma_wave"), sigma_wave_lag_segment=noise.get("sigma_wave_lag_segment"),
                sigma_wave_lag_chromosome=noise.get("sigma_wave_lag_chromosome"),
                sigma_wave_seg=noise.get("sigma_wave_seg"), n_windows=int(len(g)))


def replace_het(cfg: Config, matched: bool) -> Config:
    from dataclasses import replace
    return replace(cfg, het_source="normal" if matched else "tumour")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache-dir", default=None)
    ap.add_argument("--set", default="dev")
    ap.add_argument("--out", type=Path, default=HERE / "f5_residual_field.csv")
    a = ap.parse_args()
    rows = []
    for t in RL.GRIDS["v9a"](a.set):
        rows.append(one(RL.cache_path(t, a.cache_dir), Config()))
        pd.DataFrame(rows).to_csv(a.out, index=False)
        print(len(rows), flush=True)


if __name__ == "__main__":
    main()
