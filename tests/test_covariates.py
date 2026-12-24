"""Tests of Config.covariate_refit: depth covariates fitted within segments (GC over
1 Mb and --covariates)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from wafel import normalise as nz
from wafel import simulate as S
from wafel.schema import Config

MB = 1_000_000


@pytest.fixture(scope="module")
def mini_matched():
    g = S.genome("mini")
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 25_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr3", 30_000_000, 50_000_000, cn_a1=3, cn_b1=1)
    return S.simulate(prof, g, seed=2, purity=0.7, normal_depth=30.0, tumour_only=False)


def _norm_seg(res, cfg, bins=None):
    from wafel import segment as sg
    b = nz.normalise(res.bins if bins is None else bins, normal_bins=res.normal_bins, cfg=cfg)
    noise = nz.estimate_noise(b, res.hap, cfg)
    segs, _ = sg.segment(b, res.hap, cfg, noise=noise)
    return b, noise, segs


def test_covariate_refit_recovers_planted_effects(mini_matched):
    res = mini_matched
    cfg = Config(genome="mini")
    bins = res.bins.copy()
    codes = pd.factorize(bins["chrom"])[0]
    gc1 = nz.window_mean(bins["gc"].to_numpy(float), bins["n_valid"].to_numpy(float), codes,
                         bins["start"].to_numpy(np.int64), 10_000, nz.COV_GC_WINDOW_BP)
    # a smooth "timing" covariate, and depth following it and 1 Mb GC in the tumour only
    x = bins["start"].to_numpy(float) / MB
    timing = np.sin(x / 4.0 + codes)
    effect = np.exp(0.8 * (gc1 - np.nanmean(gc1)) + 0.03 * timing)
    bins["depth"] = np.round(bins["depth"] * np.nan_to_num(effect, nan=1.0))
    bins["n_reads"] = bins["n_reads"] * np.nan_to_num(effect, nan=1.0)
    b, noise, segs = _norm_seg(res, cfg, bins)
    table = bins[["chrom", "start", "end"]].assign(timing=timing)
    covs = nz.bin_covariates(b, table)
    out = nz.covariate_refit(b, segs, cfg, covs)
    info = out.attrs["covariates"]
    print(info)
    assert info["names"] == ["gc_1mb", "timing"]
    assert abs(info["slopes"]["timing"] - 0.03) < 3 * info["se"]["timing"] + 0.005
    assert info["slopes"]["gc_1mb"] > 0.4
    assert info["variance_explained"] > 0.2 and info["n_windows"] > 100
    # the corrected ratio no longer follows the covariates (1 Mb windows)
    def corr(df, x):
        ok = ~df["mask"].to_numpy(bool) & np.isfinite(x)
        key = [df["chrom"].to_numpy()[ok], df["start"].to_numpy()[ok] // MB]
        w = pd.DataFrame({"d": df["depth"].to_numpy()[ok], "e": df["expected"].to_numpy()[ok], "x": x[ok]})
        g = w.groupby(key).agg(d=("d", "sum"), e=("e", "sum"), x=("x", "mean"))
        return float(np.corrcoef(np.log(g["d"] / g["e"]), g["x"])[0, 1])
    assert abs(corr(out, timing)) < 0.5 * abs(corr(b, timing))
    assert abs(corr(out, gc1)) < 0.5 * abs(corr(b, gc1))
    unm = ~out["mask"].to_numpy(bool)
    assert np.median(out["ratio"].to_numpy(float)[unm & nz._autosomal(out["chrom"])]) == pytest.approx(1.0, abs=1e-6)


def test_bin_covariates_overlap_mean():
    bins = pd.DataFrame({"chrom": ["c1"] * 4, "start": [0, 10, 20, 30], "end": [10, 20, 30, 40]})
    table = pd.DataFrame({"chrom": ["c1", "c1"], "start": [5, 15], "end": [15, 25], "t": [1.0, 3.0]})
    out = nz.bin_covariates(bins, table)
    np.testing.assert_allclose(out["t"].to_numpy(), [1.0, 2.0, 3.0, np.nan])


@pytest.mark.parametrize("matched", [True, False])
def test_covariates_through_the_cli_and_run_json(mini_matched, tmp_path, matched):
    """wafel fit --covariates, matched and tumour-only; slopes, SE, variance explained and
    window count are recorded under normalisation.covariates of run.json."""
    import json

    from wafel import cli, io
    res = mini_matched
    io.write_table(res.bins, tmp_path / "t.bins.tsv.gz")
    io.write_table(res.hap, tmp_path / "t.hap.tsv.gz")
    io.write_table(res.normal_bins, tmp_path / "n.bins.tsv.gz")
    cov = res.bins[["chrom", "start", "end"]].iloc[::10].copy()
    cov["end"] = cov["start"] + 100_000
    cov["timing"] = np.sin(cov["start"] / 7e6)
    cov.to_csv(tmp_path / "cov.tsv", sep="\t", index=False)
    argv = ["fit", "--bins", str(tmp_path / "t.bins.tsv.gz"), "--hap", str(tmp_path / "t.hap.tsv.gz"),
            "--covariates", str(tmp_path / "cov.tsv"), "--genome", "mini", "--sex", "XX",
            "--outdir", str(tmp_path), "--prefix", "x", "--no-plots", "-q"]
    if matched:
        argv += ["--normal-bins", str(tmp_path / "n.bins.tsv.gz")]
    assert cli.main(argv) == 0
    doc = json.loads((tmp_path / "x.run.json").read_text())
    c = doc["normalisation"]["covariates"]
    assert c["names"] == ["gc_1mb", "timing"] and c["n_windows"] > 50
    assert set(c["slopes"]) == set(c["se"]) == {"gc_1mb", "timing"}
    assert doc["inputs_used"]["covariates"].endswith("cov.tsv")
    assert "covariates" in doc["timings"]
    # off: no refit, nothing recorded, a warning that the table was ignored
    cfg = tmp_path / "off.json"
    cfg.write_text(json.dumps({"covariate_refit": False}))
    assert cli.main(argv + ["--config", str(cfg), "--prefix", "y"]) == 0
    doc = json.loads((tmp_path / "y.run.json").read_text())
    assert "covariates" not in doc["normalisation"]
    assert any("ignored" in w for w in doc["warnings"])


def test_read_covariates_errors(tmp_path):
    from wafel import io
    p = tmp_path / "c.tsv"
    p.write_text("chrom\tstart\tend\nchr1\t0\t10\n")
    with pytest.raises(ValueError, match="no value columns"):
        io.read_covariates(p)
    p.write_text("chr\tstart\tend\tx\nchr1\t0\t10\t1\n")
    with pytest.raises(ValueError, match="chrom"):
        io.read_covariates(p)
