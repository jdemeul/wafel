"""Tests of the wafel command line."""
import json
import subprocess
import sys

import pytest

from wafel import __version__, cli, io
from wafel.simulate_bam import simulate_bam


def test_version_subprocess():
    out = subprocess.run([sys.executable, "-m", "wafel.cli", "--version"], capture_output=True,
                         text=True, check=True)
    assert out.stdout.strip() == "wafel 0.3.0rc1" == f"wafel {__version__}"


def test_version_main(capsys):
    with pytest.raises(SystemExit) as e:
        cli.main(["--version"])
    assert e.value.code == 0
    assert capsys.readouterr().out.strip() == "wafel 0.3.0rc1"


def test_help_texts(capsys):
    for cmd in ("run", "count", "fit", "plot", "simulate"):
        with pytest.raises(SystemExit) as e:
            cli.main([cmd, "--help"])
        assert e.value.code == 0
    text = capsys.readouterr().out
    assert "--tumour-bam" in text and "--tumor-bam" in text and "--margin-baf" in text


@pytest.fixture(scope="module")
def small_bam(tmp_path_factory):
    d = tmp_path_factory.mktemp("cli_bam")
    return simulate_bam(d, contigs={"chr1": 3_000_000, "chr2": 2_000_000}, depth=10.0,
                        read_len_mean=8_000, seed=7, purity=0.8)


def test_run_on_bam(small_bam, tmp_path):
    out = tmp_path / "o"
    rc = cli.main(["run", "--tumor-bam", str(small_bam["tumour_bam"]), "--vcf", str(small_bam["vcf"]),
                   "--reference", str(small_bam["ref"]), "--prefix", "T", "--outdir", str(out),
                   "--bin-size", "5000", "--sex", "XX", "--no-plots", "--fdr", "0.01",
                   "--vcf-all-filters", "-q"])
    assert rc == 0
    for suffix in (".bins.tsv.gz", ".hap.tsv.gz", ".segments.tsv", ".solutions.tsv",
                   ".alternatives.tsv", ".phaselets.tsv.gz", ".run.json"):
        assert (out / f"T{suffix}").exists(), suffix
    doc = json.loads((out / "T.run.json").read_text())
    assert doc["command_line"].startswith("wafel run --tumor-bam")
    assert doc["overrides"]["config"]["bin_size"] == {"value": 5000, "default": 10000}
    assert doc["overrides"]["config"]["fdr"]["value"] == 0.01
    assert doc["overrides"]["sex"]["source"] == "argument"
    assert doc["mode"] == "tumour_only"
    assert doc["vcf_pass_only"] is False
    assert doc["het_source"] == {"value": "tumour", "source": "mode"}


def test_run_manual_purity_ploidy_and_config_file(small_bam, tmp_path):
    cfgf = tmp_path / "c.json"
    cfgf.write_text(json.dumps({"bin_size": 5000, "margin_r": 0.05}))
    out = tmp_path / "o"
    rc = cli.main(["run", "--tumour-bam", str(small_bam["tumour_bam"]), "--reference", str(small_bam["ref"]),
                   "--vcf", str(small_bam["vcf"]), "--outdir", str(out), "--prefix", "M",
                   "--config", str(cfgf), "--margin-r", "0.04", "--purity", "0.8", "--ploidy", "2.3",
                   "--no-plots", "-q", "--sex", "XX"])
    assert rc == 0
    doc = json.loads((out / "M.run.json").read_text())
    assert doc["overrides"]["purity"] == 0.8 and doc["overrides"]["ploidy"] == 2.3
    assert doc["config"]["margin_r"] == 0.04       # flag beats file
    assert doc["config"]["bin_size"] == 5000
    assert "manual" in doc["fit_flags"]


def test_simulate_then_fit_then_plot(tmp_path):
    d = tmp_path / "sim"
    assert cli.main(["simulate", "--genome", "mini", "--outdir", str(d), "--prefix", "s",
                     "--seed", "5", "--normal-depth", "30", "--n-clonal", "8", "-q"]) == 0
    for f in ("s.bins.tsv.gz", "s.hap.tsv.gz", "s.normal.bins.tsv.gz", "s.truth_segments.tsv",
              "s.truth_phaselets.tsv.gz", "s.sim.json"):
        assert (d / f).exists(), f
    truth = json.loads((d / "s.sim.json").read_text())
    out = tmp_path / "fit"
    rc = cli.main(["fit", "--bins", str(d / "s.bins.tsv.gz"), "--hap", str(d / "s.hap.tsv.gz"),
                   "--normal-bins", str(d / "s.normal.bins.tsv.gz"), "--genome", "mini",
                   "--outdir", str(out), "--prefix", "f", "--no-plots", "-q", "--het-source", "tumour"])
    assert rc == 0
    doc = json.loads((out / "f.run.json").read_text())
    assert doc["mode"] == "tumour_normal"
    assert doc["het_source"] == {"value": "tumour", "source": "argument"}
    assert doc["overrides"]["het_source"] == "tumour"
    print(f"cli fit: purity {doc['purity']:.3f} vs truth {truth['purity']}")
    seg = io.read_table(out / "f.segments.tsv")
    assert len(seg) > 1
    pytest.importorskip("wafel.plot")
    assert cli.main(["plot", "--outdir", str(out), "--prefix", "f", "--plot-dir",
                     str(tmp_path / "re"), "-q"]) == 0
    for k in ("profile", "sunrise", "lattice"):
        assert (tmp_path / "re" / f"f.{k}.png").stat().st_size > 1000


def test_simulate_tumour_only(tmp_path):
    assert cli.main(["simulate", "--outdir", str(tmp_path), "--prefix", "t", "--tumour-only",
                     "--n-subclonal", "1", "--ccfs", "0.4", "-q"]) == 0
    assert (tmp_path / "t.bins.tsv.gz").exists() and not (tmp_path / "t.normal.bins.tsv.gz").exists()


@pytest.mark.parametrize("argv, message", [
    (["run", "--tumour-bam", "{bam}", "--purity", "0.5"], "must be given together"),
    (["run", "--tumour-bam", "{dir}/missing.bam"], "tumour BAM not found"),
    (["run", "--tumour-bam", "{noidx}"], "index"),
    (["run", "--tumour-bam", "{bam}", "--tag-mode", "vcf"], "needs --vcf"),
    (["run", "--tumour-bam", "{bam}", "--purity", "1.5", "--ploidy", "2"], "purity"),
    (["run", "--tumour-bam", "{bam}", "--config", "{badcfg}"], "unknown Config field"),
    (["run", "--tumour-bam", "{bam}", "--normal-mode", "subtract"], "normal-mode"),
    (["run", "--tumour-bam", "{bam}", "--config", "{badtie}"], "parsimony_tiebreak"),
    (["fit", "--bins", "{dir}/x.tsv.gz", "--hap", "{dir}/y.tsv.gz"], "bins table not found"),
    (["simulate", "--tumour-only", "--normal-depth", "30", "--outdir", "{dir}"], "mutually exclusive"),
    (["plot", "--outdir", "{dir}", "--prefix", "nothing"], "not found"),
])
def test_user_errors_exit_nonzero(argv, message, small_bam, tmp_path, capsys):
    noidx = tmp_path / "noidx.bam"
    noidx.write_bytes(small_bam["tumour_bam"].read_bytes())
    badcfg = tmp_path / "bad.json"
    badcfg.write_text(json.dumps({"no_such_threshold": 1}))
    badtie = tmp_path / "badtie.json"
    badtie.write_text(json.dumps({"parsimony_tiebreak": "up"}))
    subs = dict(bam=str(small_bam["tumour_bam"]), dir=str(tmp_path), noidx=str(noidx), badcfg=str(badcfg),
                badtie=str(badtie))
    rc = cli.main([a.format(**subs) for a in argv])
    err = capsys.readouterr().err
    assert rc == cli.EXIT_USER_ERROR
    lines = [ln for ln in err.strip().splitlines() if ln.startswith("wafel: error:")]
    assert len(lines) == 1 and message in lines[0], err


def test_usage_errors_exit_2(capsys):
    with pytest.raises(SystemExit) as e:
        cli.main(["run"])                       # --tumour-bam is required
    assert e.value.code == 2
    with pytest.raises(SystemExit) as e:
        cli.main(["run", "--tumour-bam", "x", "--sex", "female"])
    assert e.value.code == 2
    assert cli.main([]) == 2


def test_readme_thresholds_table_matches_config():
    from pathlib import Path
    readme = (Path(__file__).resolve().parents[1] / "README.md").read_text()
    assert cli.config_markdown() in readme, \
        "README thresholds table is stale: regenerate it with wafel.cli.config_markdown()"


def test_count_vcf_all_filters(small_bam, tmp_path):
    for extra, name in (([], "a"), (["--vcf-all-filters"], "b")):
        assert cli.main(["count", "--bam", str(small_bam["tumour_bam"]), "--vcf", str(small_bam["vcf"]),
                         "--outdir", str(tmp_path), "--prefix", name, "--bin-size", "5000", "-q"] + extra) == 0
    a = io.read_table(tmp_path / "a.bins.tsv.gz")
    b = io.read_table(tmp_path / "b.bins.tsv.gz")
    assert a["n_het"].sum() == b["n_het"].sum() > 0     # simulated VCF: every record PASS
    assert json.loads((tmp_path / "a.count_qc.json").read_text())["tag_mode"] in ("tags", "vcf")
