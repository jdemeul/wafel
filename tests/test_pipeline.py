"""End-to-end tests of wafel.pipeline: tables (simulate.py) and BAMs (simulate_bam.py)."""
import wafel
import json
import warnings

import numpy as np
import pandas as pd
import pytest

from wafel import io, pipeline
from wafel import simulate as S
from wafel.schema import CALL_COLUMNS, SEGMENT_COLUMNS, SOLUTION_COLUMNS, Config
from wafel.simulate_bam import simulate_bam

warnings.filterwarnings("ignore", message="too few phased")

#: the designed subclonal event: (1,1) in 60% and (2,1) in 40% of tumour cells
SUB = ("chr10", 50_000_000, 70_000_000)
SUB_CCF = 0.4
RUN_JSON_KEYS = {"wafel_version", "versions", "command_line", "config", "mode", "sex",
                 "sex_source", "noise", "qc", "purity", "ploidy", "psi", "fit_flags",
                 "solution", "overrides", "timings", "warnings", "outputs"}


# --------------------------------------------------------------------------- #
# table level: accuracy on a hg38-sized genome
# --------------------------------------------------------------------------- #
def _hg38_profile(g):
    """Clonal gains, LOH and an amplification plus one 20 Mb subclonal gain at CCF 0.4.

    On hg38 rather than the 4 x 60 Mb 'mini' genome: there a 20 Mb event is 9% of the
    genome, which makes the WGD-with-odd-state reading of a CCF-0.4 gain as plausible as
    the true one (fit flags it as alt_lower_ploidy_subclonal); on a real genome it is
    0.7% and the ranking resolves it.
    """
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 120_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr3", 0, 87_000_000, cn_a1=1, cn_b1=0)
    prof = S.with_event(prof, "chr5", 60_000_000, 120_000_000, cn_a1=2, cn_b1=0)
    prof = S.with_event(prof, "chr8", 50_000_000, 140_000_000, cn_a1=3, cn_b1=1)
    prof = S.with_event(prof, "chr17", 30_000_000, 33_000_000, cn_a1=6, cn_b1=1)
    prof = S.with_event(prof, *SUB, cn_a1=1, cn_b1=1, frac1=1 - SUB_CCF, cn_a2=2, cn_b2=1,
                        frac2=SUB_CCF)
    return prof


@pytest.fixture(scope="module", params=["tumour_only", "matched"])
def hg38_run(request):
    g = S.genome("hg38")
    matched = request.param == "matched"
    res = S.simulate(_hg38_profile(g), g, seed=1, purity=0.7, depth=30,
                     tumour_only=not matched, normal_depth=30.0 if matched else None)
    out = pipeline.run_from_tables(res.bins, res.hap, normal_bins=res.normal_bins,
                                   command_line=["test"])
    return res, out


def _clonal_state_accuracy(truth: pd.DataFrame, calls: pd.DataFrame) -> float:
    """bp fraction of truth (clonal, germline-present) where the call has the same clonal
    (n_maj, n_min); total-only calls are compared on total copy number."""
    good = tot = 0.0
    t = truth[(truth["frac2"] == 0) & ((truth["germ_a"] + truth["germ_b"]) > 0)]
    for r in t.itertuples():
        c = calls[(calls["chrom"] == r.chrom) & (calls["end"] > r.start) & (calls["start"] < r.end)]
        for x in c.itertuples():
            ov = min(r.end, x.end) - max(r.start, x.start)
            if x.call != "clonal":
                continue
            if np.isnan(x.n_min1) or np.isnan(x.n_maj1):     # alleles unknown: totals only
                ok = x.n_tot1 == r.n_maj1 + r.n_min1
            else:
                ok = (x.n_maj1, x.n_min1) == (r.n_maj1, r.n_min1)
            good += ov * ok
        tot += r.end - r.start
    return good / tot


def test_purity_and_clonal_states(hg38_run):
    res, out = hg38_run
    print(f"{out.info['mode']}: purity {out.fit.rho:.3f} (truth 0.7), ploidy {out.fit.ploidy:.2f} "
          f"(truth {res.params['ploidy']:.2f}), flags {out.fit.flags}")
    assert abs(out.fit.rho - 0.7) <= 0.03
    acc = _clonal_state_accuracy(res.truth_segments, out.calls)
    print(f"clonal state accuracy {acc:.3f}")
    assert acc >= 0.90
    assert out.info["mode"] == ("tumour_normal" if res.normal_bins is not None else "tumour_only")
    assert out.sex == "XX" and out.info["sex_source"].startswith("inferred")


def test_designed_subclonal_gain(hg38_run):
    _, out = hg38_run
    c = out.calls
    chrom, s, e = SUB
    mid = (s + e) // 2
    row = c[(c["chrom"] == chrom) & (c["start"] <= mid) & (c["end"] > mid)].iloc[0]
    print(row[["start", "end", "n_maj1", "n_min1", "frac1", "n_maj2", "n_min2", "frac2",
               "frac1_lo", "frac1_hi", "call", "flags"]].to_dict())
    assert row["call"] == "subclonal"
    assert abs(row["start"] - s) <= 200_000 and abs(row["end"] - e) <= 200_000
    states = {(row["n_maj1"], row["n_min1"]): row["frac1"], (row["n_maj2"], row["n_min2"]): row["frac2"]}
    assert set(states) == {(1.0, 1.0), (2.0, 1.0)}
    # frac1 belongs to the larger population; check the truth lies in its interval
    true_frac1 = 1 - SUB_CCF if (row["n_maj1"], row["n_min1"]) == (1.0, 1.0) else SUB_CCF
    # one event, one 95% interval: widened to ~99% (x 2.576 / 1.96) so the test is not
    # a 1-in-20 coin flip; interval coverage is measured properly in the benchmarks
    half = (row["frac1_hi"] - row["frac1_lo"]) / 2 * (2.576 / 1.96)
    centre = (row["frac1_hi"] + row["frac1_lo"]) / 2
    assert abs(true_frac1 - centre) <= half


def test_phaselets_and_blocks(hg38_run):
    _, out = hg38_run
    ph = out.phaselets
    assert len(ph) == len(out.pieces)
    assert ph.attrs["n_confident"] > 0
    assert out.info["phasing"]["block_n50"] > 10 * out.info["phasing"]["piece_n50"]


# --------------------------------------------------------------------------- #
# table level: outputs, run.json, overrides on the mini genome
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def mini_sim():
    g = S.genome("mini")
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr1", 0, 25_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr2", 5_000_000, 20_000_000, cn_a1=1, cn_b1=0)
    prof = S.with_event(prof, "chr3", 30_000_000, 50_000_000, cn_a1=3, cn_b1=1)
    return S.simulate(prof, g, seed=2, purity=0.7, normal_depth=30.0, tumour_only=False)


@pytest.fixture(scope="module")
def mini_run(mini_sim, tmp_path_factory):
    cfg = Config(genome="mini", fdr=0.01)
    out = pipeline.run_from_tables(mini_sim.bins, mini_sim.hap, normal_bins=mini_sim.normal_bins,
                                   cfg=cfg, sex="XX", command_line=["wafel", "fit", "--x"])
    d = tmp_path_factory.mktemp("mini_out")
    written = pipeline.write_outputs(out, d, "m", plots=False)
    return out, d, written


def test_outputs_written_and_readable(mini_run):
    out, d, written = mini_run
    for key in ("bins", "hap", "normal_bins", "segments", "solutions", "alternatives",
                "phaselets", "run_json"):
        assert key in written
    assert written["segments"].endswith("m.segments.tsv")
    assert written["phaselets"].endswith("m.phaselets.tsv.gz")
    assert not any(k.endswith("_png") for k in written)
    seg = io.read_table(d / "m.segments.tsv")
    assert list(seg.columns[:len(SEGMENT_COLUMNS + CALL_COLUMNS)]) == SEGMENT_COLUMNS + CALL_COLUMNS
    assert len(seg) == len(out.calls)
    np.testing.assert_allclose(seg["n_maj1"], out.calls["n_maj1"])
    assert seg["phased"].dtype == bool
    bins = io.read_table(d / "m.bins.tsv.gz")
    assert {"expected", "ratio", "mask"} <= set(bins.columns) and bins["mask"].dtype == bool
    assert list(io.read_table(d / "m.solutions.tsv").columns) == SOLUTION_COLUMNS
    ph = io.read_table(d / "m.phaselets.tsv.gz")
    assert len(ph) == len(out.phaselets) and ph["confident"].dtype == bool
    assert len(io.read_table(d / "m.normal.bins.tsv.gz")) == len(out.bins)
    io.read_table(d / "m.alternatives.tsv")


def test_run_json(mini_run):
    out, d, _ = mini_run
    doc = json.loads((d / "m.run.json").read_text())   # strict JSON: no NaN tokens
    assert RUN_JSON_KEYS <= set(doc)
    assert doc["wafel_version"] == wafel.__version__
    assert set(doc["versions"]) >= {"python", "numpy", "scipy", "pandas", "pysam", "numba", "matplotlib"}
    assert doc["mode"] == "tumour_normal"
    assert doc["het_source"] == {"value": "normal", "source": "mode"}
    assert doc["config"]["het_source"] == "normal"
    assert "het_source" not in doc["overrides"] and "het_source" not in doc["overrides"]["config"]
    assert doc["command_line"] == "wafel fit --x"
    assert doc["overrides"]["sex"] == {"value": "XX", "source": "argument"}
    assert doc["overrides"]["config"] == {"genome": {"value": "mini", "default": "hg38"},
                                          "fdr": {"value": 0.01, "default": 0.05}}
    assert "purity" not in doc["overrides"]
    assert doc["config"]["fdr"] == 0.01
    assert {"normalise", "noise", "segment", "fit", "rephase", "write_tables"} <= set(doc["timings"])
    assert doc["noise"]["kappa"] >= 1.0
    assert abs(doc["purity"] - 0.7) < 0.05


def test_manual_purity_ploidy_recorded(mini_sim):
    out = pipeline.run_from_tables(mini_sim.bins, mini_sim.hap, cfg=Config(genome="mini"),
                                   purity=0.65, ploidy=2.3)
    assert out.fit.rho == pytest.approx(0.65)
    assert "manual" in out.fit.flags
    assert out.info["overrides"]["purity"] == 0.65 and out.info["overrides"]["ploidy"] == 2.3
    assert out.info["mode"] == "tumour_only"
    assert out.info["het_source"] == {"value": "tumour", "source": "mode"}


def test_het_source_override(mini_sim):
    out = pipeline.run_from_tables(mini_sim.bins, mini_sim.hap, normal_bins=mini_sim.normal_bins,
                                   cfg=Config(genome="mini"), het_source="tumour")
    assert out.info["het_source"] == {"value": "tumour", "source": "argument"}
    assert out.info["overrides"]["het_source"] == "tumour"
    assert out.info["config"]["het_source"] == "tumour"
    with pytest.raises(ValueError, match="het_source"):
        pipeline.run_from_tables(mini_sim.bins, mini_sim.hap, cfg=Config(genome="mini"),
                                 het_source="blood")


def test_tumour_only_high_purity_cnloh_is_het_desert():
    """At purity 0.95 tumour-only, a clonal copy-neutral LOH loses its het calls: it must
    come out as (2, 0) with flag het_desert, not as a balanced 1+1."""
    g = S.genome("mini")
    prof = S.flat_profile(g)
    prof = S.with_event(prof, "chr2", 10_000_000, 50_000_000, cn_a1=2, cn_b1=0)   # 40 Mb CN-LOH
    prof = S.with_event(prof, "chr1", 0, 20_000_000, cn_a1=2, cn_b1=1)
    prof = S.with_event(prof, "chr1", 35_000_000, 50_000_000, cn_a1=3, cn_b1=1)
    prof = S.with_event(prof, "chr3", 30_000_000, 55_000_000, cn_a1=1, cn_b1=0)
    res = S.simulate(prof, g, seed=1, purity=0.95, tumour_only=True)
    out = pipeline.run_from_tables(res.bins, res.hap, cfg=Config(genome="mini"))
    assert out.info["mode"] == "tumour_only" and out.info["het_source"]["value"] == "tumour"
    assert abs(out.fit.rho - 0.95) <= 0.03
    c = out.calls
    loh = c[(c["chrom"] == "chr2") & (c["end"] > 10_000_000) & (c["start"] < 50_000_000)]
    covered = 0
    for x in loh.itertuples():
        ov = min(x.end, 50_000_000) - max(x.start, 10_000_000)
        if ov < 1_000_000:
            continue
        assert x.n_min1 == 0 and x.n_maj1 == 2 and x.n_tot1 == 2, x
        assert "het_desert" in x.flags.split(";") and x.desert
        covered += ov
    assert covered >= 0.9 * 37_000_000      # 40 Mb minus the 3 Mb centromere gap
    # the (1, 0) loss on chr3 is a desert too, and reported with n_min = 0
    x = c[(c["chrom"] == "chr3") & (c["start"] <= 40_000_000) & (c["end"] > 40_000_000)].iloc[0]
    assert (x["n_maj1"], x["n_min1"]) == (1.0, 0.0)
    # deserts are never placed in haplotype blocks
    ph = out.phaselets
    des = c.loc[c["desert"], "segment_id"]
    assert (ph.loc[ph["segment_id"].isin(des), "hap_block"] == -1).all()


def test_sex_precedence_and_warning_capture(mini_sim):
    cfg = Config(genome="mini", sex="XY")
    bins = mini_sim.bins.assign(gc=np.nan)      # no reference GC -> a recorded warning
    with pytest.warns(UserWarning, match="GC correction skipped"):
        out = pipeline.run_from_tables(bins, mini_sim.hap, cfg=cfg)
    assert out.sex == "XY" and out.info["sex_source"] == "config"
    assert out.info["overrides"]["sex"]["source"] == "config"
    assert any("GC correction skipped" in w for w in out.info["warnings"])
    with pytest.warns(UserWarning):
        out2 = pipeline.run_from_tables(bins, mini_sim.hap, cfg=cfg, sex="XX")
    assert out2.sex == "XX" and out2.info["sex_source"] == "argument"
    with pytest.raises(ValueError, match="sex"):
        pipeline.run_from_tables(mini_sim.bins, mini_sim.hap, cfg=cfg, sex="female")


def test_run_warnings_messages():
    cfg = Config()
    assert pipeline.run_warnings(["purity_restart", "fewer_subclonal"], {"kappa_raw": 1.1}, cfg) == []
    for flag in pipeline.WARN_FIT_FLAGS:
        msgs = pipeline.run_warnings(["purity_restart", flag], {"kappa_raw": 1.2}, cfg)
        assert len(msgs) == 1 and flag in msgs[0] and "solutions.tsv" in msgs[0]
    # several flags: still one line, naming each
    msgs = pipeline.run_warnings(["ambiguous", "mostly_subclonal"], {}, cfg)
    assert len(msgs) == 1 and "ambiguous" in msgs[0] and "mostly_subclonal" in msgs[0]
    # alt_lower_ploidy_subclonal must not also match inside alt_lower_ploidy_subclonal_x3
    msgs = pipeline.run_warnings(["alt_lower_ploidy_subclonal_x3"], {}, cfg)
    assert "alt_lower_ploidy_subclonal," not in msgs[0] and msgs[0].count("alt_lower") == 1
    msgs = pipeline.run_warnings([], {"kappa": 1.0, "kappa_raw": 0.83}, cfg)
    assert len(msgs) == 1 and "0.83" in msgs[0] and "share reads" in msgs[0]
    assert pipeline.run_warnings([], {"kappa_raw": float("nan")}, cfg) == []


def _flag_and_clip(monkeypatch):
    """The fit returns its solution flagged ambiguous; the raw kappa comes out at 0.8."""
    from wafel import fit, normalise
    real_fit, real_noise = fit.fit_and_call, normalise.estimate_noise

    def fake_fit(*a, **k):
        res = real_fit(*a, **k)
        res.flags = res.flags + ["ambiguous"]
        return res

    def fake_noise(*a, **k):
        n = real_noise(*a, **k)
        return dict(n, kappa=1.0, kappa_raw=0.8)

    monkeypatch.setattr(fit, "fit_and_call", fake_fit)
    monkeypatch.setattr(normalise, "estimate_noise", fake_noise)


def test_end_of_run_warnings_in_log_and_run_json(mini_sim, tmp_path, monkeypatch, caplog):
    _flag_and_clip(monkeypatch)
    with caplog.at_level("WARNING", logger="wafel"), pytest.warns(UserWarning, match="ambiguous"):
        out = pipeline.run_from_tables(mini_sim.bins, mini_sim.hap, normal_bins=mini_sim.normal_bins,
                                       cfg=Config(genome="mini"), sex="XX")
    pipeline.write_outputs(out, tmp_path, "w", plots=False)
    doc = json.loads((tmp_path / "w.run.json").read_text())
    fitw = [w for w in doc["warnings"] if "flagged ambiguous" in w]
    kapw = [w for w in doc["warnings"] if "kappa = 0.8" in w]
    assert len(fitw) == 1 and "solutions.tsv" in fitw[0] and len(kapw) == 1
    assert doc["noise"]["kappa_raw"] == 0.8 and doc["noise"]["kappa"] == 1.0
    logged = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert sum("flagged ambiguous" in m for m in logged) == 1
    # the two come last, after any warning of the earlier steps
    assert "flagged ambiguous" in logged[-2] and "kappa = 0.8" in logged[-1]


def test_bam_run_json_keeps_warnings_raised_before_writing(bam_data, tmp_path, monkeypatch):
    """wafel 0.2.0 wrote run.json inside the block that collects warnings, so a BAM run's
    run.json missed every warning raised before the plots."""
    _flag_and_clip(monkeypatch)
    with pytest.warns(UserWarning):
        pipeline.run(bam_data["tumour_bam"], reference=bam_data["ref"], vcf=bam_data["vcf"],
                     outdir=tmp_path, prefix="s", cfg=BAM_CFG, sex="XX", plots=False,
                     command_line=["test"])
    doc = json.loads((tmp_path / "s.run.json").read_text())
    assert any("flagged ambiguous" in w for w in doc["warnings"])
    assert any("kappa = 0.8" in w for w in doc["warnings"])
    assert doc["qc"]["tumour"]["tag_mode"] == "vcf"     # auto with a VCF: the read vote


def test_plots_written(mini_run, tmp_path):
    pytest.importorskip("wafel.plot")
    out, _, _ = mini_run
    written = pipeline.write_outputs(out, tmp_path, "p", plots=True)
    for key in ("profile_png", "sunrise_png", "lattice_png"):
        assert key in written, out.info["warnings"]
        with open(written[key], "rb") as fh:
            assert fh.read(8) == b"\x89PNG\r\n\x1a\n"


# --------------------------------------------------------------------------- #
# BAM level: count -> ... -> outputs through both haplotagging paths
# --------------------------------------------------------------------------- #
#: 5 kb bins: the GC curve needs >= 500 bins and the synthetic genome is 5 Mb
BAM_CFG = Config(bin_size=5_000)


@pytest.fixture(scope="module")
def bam_data(tmp_path_factory):
    d = tmp_path_factory.mktemp("bam")
    return simulate_bam(d, contigs={"chr1": 3_000_000, "chr2": 2_000_000}, depth=12.0,
                        read_len_mean=8_000, write_normal=True, normal_depth=10.0, seed=2,
                        purity=0.8)


@pytest.fixture(scope="module")
def bam_runs(bam_data, tmp_path_factory):
    out = {}
    for normal in (False, True):
        for tm in ("tags", "vcf"):
            d = tmp_path_factory.mktemp(f"run_{tm}_{normal}")
            r = pipeline.run(bam_data["tumour_bam"], reference=bam_data["ref"], vcf=bam_data["vcf"],
                             normal_bam=bam_data["normal_bam"] if normal else None, outdir=d,
                             prefix="s", cfg=BAM_CFG, sex="XX", plots=False, tag_mode=tm,
                             command_line=["test"])
            out[(tm, normal)] = (r, d)
    return out


@pytest.mark.parametrize("tm", ["tags", "vcf"])
@pytest.mark.parametrize("normal", [False, True])
def test_bam_run_outputs(bam_runs, bam_data, tm, normal):
    r, d = bam_runs[(tm, normal)]
    names = {p.name for p in d.iterdir()}
    expected = {"s.bins.tsv.gz", "s.hap.tsv.gz", "s.segments.tsv", "s.solutions.tsv",
                "s.alternatives.tsv", "s.phaselets.tsv.gz", "s.run.json"}
    if normal:
        expected.add("s.normal.bins.tsv.gz")
    assert expected <= names and not any(n.endswith(".png") for n in names)
    doc = json.loads((d / "s.run.json").read_text())
    assert doc["mode"] == ("tumour_normal" if normal else "tumour_only")
    assert doc["qc"]["tumour"]["tag_mode"] == tm
    assert doc["inputs"]["tumour_bam"]["size"] > 0 and "mtime" in doc["inputs"]["tumour_bam"]
    assert {"count_tumour", "normalise", "segment", "fit"} <= set(doc["timings"])
    if normal:
        assert "count_normal" in doc["timings"] and "normal" in doc["qc"]
    qc = r.qc["tumour"]
    assert 11.0 < qc["mean_depth"] < 15.0           # 12x neutral, 0.6-1.4x segments
    assert qc["tagged_fraction"] > 0.9


@pytest.mark.parametrize("normal", [False, True])
def test_bam_depth_and_haplotype_fractions(bam_runs, bam_data, normal):
    r, _ = bam_runs[("tags", normal)]
    truth = bam_data["truth_segments"]
    calls = r.calls
    neutral = []
    rows = []
    for t in truth.itertuples():
        mid = (t.start + t.end) // 2
        c = calls[(calls["chrom"] == t.chrom) & (calls["start"] <= mid) & (calls["end"] > mid)].iloc[0]
        rows.append((t.exp_ratio, max(t.exp_frac_a, 1 - t.exp_frac_a), c["r"], c["b"], c["flags"]))
        if t.exp_ratio == 1.0:
            neutral.append(c["r"])
    scale = np.mean(neutral)
    for exp_r, exp_b, r_obs, b_obs, flags in rows:
        assert abs(r_obs / scale - exp_r) / exp_r < 0.08, (exp_r, r_obs / scale)
        if exp_b > 0.55:
            assert abs(b_obs - exp_b) < 0.03, (exp_b, b_obs)
        else:
            assert "balanced" in flags


def test_bam_tag_paths_agree(bam_runs):
    for normal in (False, True):
        a, _ = bam_runs[("tags", normal)]
        b, _ = bam_runs[("vcf", normal)]
        pd.testing.assert_frame_equal(a.calls[["chrom", "start", "end", "n_maj1", "n_min1"]],
                                      b.calls[["chrom", "start", "end", "n_maj1", "n_min1"]])
        np.testing.assert_allclose(a.calls["b"], b.calls["b"], atol=0.01, equal_nan=True)


def test_run_checks_inputs_before_counting(bam_data, tmp_path):
    with pytest.raises(FileNotFoundError, match="index"):
        bam = tmp_path / "noidx.bam"
        bam.write_bytes(bam_data["tumour_bam"].read_bytes())
        pipeline.run(bam, outdir=tmp_path)
    with pytest.raises(FileNotFoundError, match="VCF"):
        pipeline.run(bam_data["tumour_bam"], vcf=tmp_path / "missing.vcf.gz", outdir=tmp_path)
    with pytest.raises(ValueError, match="tag_mode"):
        pipeline.run(bam_data["tumour_bam"], tag_mode="vcf", outdir=tmp_path)


def test_switch_rate_corrects_faint_loh_under_switch_errors():
    """Phase switches that are too faint to be cut pull the haplotype fraction of a
    subclonal LOH towards 0.5 (b = 0.57 here). Config.switch_rate removes at least half of
    that, adds no false call, and keeps pieces and segments consistent."""
    g = S.genome("hg38")
    prof = S.with_event(S.flat_profile(g), "chr3", 0, 87_000_000, cn_a1=1, cn_b1=0)
    chrom, start, end = "chr10", 60_000_000, 120_000_000
    prof = S.with_event(prof, chrom, start, end, cn_a1=1, cn_b1=1, frac1=0.8, cn_a2=2, cn_b2=0, frac2=0.2)
    res = S.simulate(prof, g, seed=6, purity=0.7, depth=30, normal_depth=30.0, switch_rate_per_mb=1.0)
    err, false_bins = {}, {}
    for rate in (0.0, 0.15):
        out = pipeline.run_from_tables(res.bins, res.hap, normal_bins=res.normal_bins,
                                       cfg=Config(switch_rate=rate), purity=0.7, ploidy=1.97)
        c = out.calls
        k = c[(c.chrom == chrom) & (c.start < end) & (c.end > start)]
        w = np.minimum(k.end, end) - np.maximum(k.start, start)
        err[rate] = np.average(k.b, weights=w) - 0.5 * (1 + 0.7 * 0.2)
        false_bins[rate] = c[(c.chrom != chrom) & (c.call == "subclonal")].n_bins.sum()
        n = (out.pieces.n_h1 + out.pieces.n_h2).groupby(out.pieces.segment_id).sum()
        seg = c.set_index("segment_id").loc[n.index]
        np.testing.assert_allclose(n.to_numpy(), seg.n_tagged, rtol=1e-9)
        assert (seg.n_pieces <= out.pieces.groupby("segment_id").size()).all()
    assert err[0.0] < -0.01
    assert abs(err[0.15]) < 0.5 * abs(err[0.0])
    assert false_bins[0.0] == false_bins[0.15] == 0


def test_negative_switch_rate_is_refused():
    g = S.genome("mini")
    res = S.simulate(S.flat_profile(g), g, seed=1, purity=0.7, depth=20)
    with pytest.raises(ValueError, match="switch_rate"):
        pipeline.run_from_tables(res.bins, res.hap, cfg=Config(switch_rate=-1.0))
