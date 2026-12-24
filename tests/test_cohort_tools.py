"""validation/cohort/cohort.py: run codes, profile comparison, reading wafel output, and that the
aggregate tables hold no small cell, no code, no id and no path."""
import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("cohort", ROOT / "validation" / "cohort" / "cohort.py")
cohort = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cohort)


def _samples(tmp_path, n=12):
    rows = [{"sample": f"PAT{i:02d}-T1", "patient": f"PAT{i:02d}", "group": "sarcoma" if i < n - 2 else "rare",
             "tumour_bam": f"/data/cohort/PAT{i:02d}/tumour.bam", "normal_bam": f"/data/cohort/PAT{i:02d}/normal.bam",
             "phased_vcf": f"/data/cohort/PAT{i:02d}/phased.vcf.gz"} for i in range(n)]
    rows.append({**rows[0], "sample": "PAT00-T2", "tumour_bam": "/data/cohort/PAT00/relapse.bam"})
    p = tmp_path / "samples.csv"
    pd.DataFrame(rows).to_csv(p, index=False)
    return p


def test_manifest_codes_key_and_holdback(tmp_path):
    src = _samples(tmp_path)
    out = []
    for k in (1, 2):
        cohort.main(["manifest", "--samples", str(src), "--out-manifest", str(tmp_path / f"m{k}.tsv"),
                     "--out-key", str(tmp_path / f"k{k}.tsv"), "--seed", "7"])
        out.append((pd.read_csv(tmp_path / f"m{k}.tsv", sep="\t"), pd.read_csv(tmp_path / f"k{k}.tsv", sep="\t")))
    (man, key), (man2, key2) = out
    assert man.equals(man2) and key.equals(key2)                      # the seed fixes the codes
    assert sorted(man.run) == [f"S{i:03d}" for i in range(1, 14)]
    assert "sample" not in man.columns and "patient" not in man.columns
    assert set(key.columns) == {"run", "sample", "patient", "patient_code"}
    assert list(key["sample"]) != sorted(key["sample"])              # codes do not follow the input order
    both = man.merge(key, on="run")
    assert both.groupby("patient")["set"].nunique().max() == 1       # one patient, one set
    assert both.groupby("patient").patient_code_x.nunique().max() == 1
    assert (man["set"] == "holdback").sum() >= 4                     # a third of 12 patients


def test_compare_profiles_by_length():
    a = pd.DataFrame({"chrom": "chr1", "start": [0, 100], "end": [100, 200], "tot": [2.0, 3.0], "maj": [1.0, 2.0],
                      "min": [1.0, 1.0], "sub": [False, True]})
    b = pd.DataFrame({"chrom": "chr1", "start": [0, 150], "end": [150, 200], "tot": [2.0, 3.0], "maj": [1.0, np.nan],
                      "min": [1.0, np.nan], "sub": [False, True]})
    m = cohort.compare_profiles(a, b)
    assert m["mb"] == pytest.approx(200e-6)
    assert m["same_total"] == pytest.approx(0.75)                    # 0-100 and 150-200 agree
    assert m["same_alleles"] == pytest.approx(100 / 150)             # alleles known in both on 0-150 only
    assert (m["sub_a_mb"], m["sub_b_mb"], m["sub_both_mb"]) == pytest.approx((100e-6, 50e-6, 50e-6))
    assert cohort.ploidy_class(4.1, 2.0) == "a_double" and cohort.ploidy_class(2.1, 2.0) == "same"
    assert cohort.ploidy_class(1.6, 3.1) == "a_half" and cohort.ploidy_class(3.0, 2.0) == "other"


def test_other_callers_formats(tmp_path):
    bb = tmp_path / "x_subclones.txt"
    bb.write_text("chr\tstartpos\tendpos\tnMaj1_A\tnMin1_A\tfrac1_A\tnMaj2_A\tnMin2_A\tfrac2_A\n"
                  "1\t1\t1000\t1\t1\t1\tNA\tNA\tNA\n1\t1001\t2000\t2\t1\t0.3\t1\t1\t0.7\n")
    p = cohort.ortho_profile(str(bb), "battenberg")
    assert list(p.chrom) == ["chr1", "chr1"] and list(p.tot) == [2.0, 2.0] and list(p["sub"]) == [False, True]
    asc = tmp_path / "x.segments.txt"
    asc.write_text("sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\nx\tchr2\t1\t500\t3\t0\n")
    p = cohort.ortho_profile(str(asc), "ascat")
    assert p.iloc[0].tot == 3.0 and p.iloc[0]["min"] == 0.0 and not p.iloc[0]["sub"]


def test_collect_reads_wafel_output(tmp_path):
    from wafel.cli import main as wafel
    fits = tmp_path / "fits"
    for run, seed in (("S001", 2), ("S002", 3)):
        sim = tmp_path / "sim" / run
        wafel(["simulate", "--genome", "mini", "--purity", "0.6", "--n-subclonal", "2", "--ccfs", "0.3",
               "--seed", str(seed), "--prefix", "x", "--outdir", str(sim)])
        for variant, cfg in (("default", None), ("v020", ROOT / "validation/real/config/0.3/v020.json")):
            wafel(["fit", "--bins", str(sim / "x.bins.tsv.gz"), "--hap", str(sim / "x.hap.tsv.gz"), "--genome", "mini",
                   "--no-plots", "--prefix", f"{run}_{variant}", "--outdir", str(fits / run / variant)]
                  + (["--config", str(cfg)] if cfg else []))
    man = pd.DataFrame({"run": ["S001", "S002", "S003"], "patient_code": ["P001", "P002", "P003"], "set": "main"})
    for c in cohort.SAMPLE_COLUMNS[2:]:
        man[c] = ""
    man.to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    pd.DataFrame({"run": ["S001", "S001", "S002"], "step": ["count", "fit", "count"], "wall_s": [170.0, 60.0, 180.0],
                  "peak_gb": [2.9, 1.0, 3.1]}).to_csv(tmp_path / "costs.tsv", sep="\t", index=False)
    cohort.main(["collect", "--manifest", str(tmp_path / "m.tsv"), "--fits", str(fits), "--costs", str(tmp_path / "costs.tsv"),
                 "--out-samples", str(tmp_path / "s.tsv"), "--out-pairs", str(tmp_path / "p.tsv")])
    s, p = pd.read_csv(tmp_path / "s.tsv", sep="\t"), pd.read_csv(tmp_path / "p.tsv", sep="\t")
    assert s[s.run == "S001"].count_wall_s.eq(170.0).all() and s[s.run == "S002"].count_peak_gb.eq(3.1).all()
    assert len(s) == 5 and s[s.run == "S003"].failed.all() and not s[s.run != "S003"].failed.any()
    done = s[~s.failed]
    assert (done.version == done.version.iloc[0]).all()
    assert done[done.variant == "default"].sigma_wave.notna().all()      # not recorded with the 0.2.0 settings
    assert done[done.variant == "default"].purity.between(0.5, 0.7).all()
    assert list(p.kind) == ["variant", "variant"] and (p.same_total > 0.8).all() and p.mb.gt(100).all()


def _synthetic(tmp_path, n=30):
    rng = np.random.default_rng(1)
    rows, pairs = [], []
    for i in range(n):
        run, matched = f"S{i + 1:03d}", i >= 3
        base = dict(run=run, set="main", patient_code=f"P{i + 1:03d}", group="sarcoma" if i < 26 else "rare",
                    has_normal=matched, version="0.3.0rc1", failed=False, mean_depth=rng.uniform(18, 40),
                    tagged_fraction=rng.uniform(0.75, 0.9), piece_n50=5e5, kappa=1.1, phi_b=1.0 if matched else 5.0,
                    sigma_wave=rng.uniform(0.01, 0.04), flip_frac_est=rng.uniform(0.02, 0.08), gc_slope=0.1,
                    gc_var=0.1, purity=rng.uniform(0.3, 0.9), ploidy=2.5, n_warnings=0, n_subclonal=3,
                    fit_s=60.0, seg_one_phase_set=0, seg_complex=1, seg_het_desert=0)
        for v in ("default", "v020"):
            rows.append({**base, "variant": v, "flags": "ambiguous" if i == 5 else "", "frac_subclonal": 0.05 if v == "default" else 0.25})
        pairs.append(dict(run=run, kind="variant", a="default", b="v020", set="main", d_purity=0.0, ploidy_class="same",
                          agree=i != 7, same_total=0.95, same_alleles=0.9, sub_a_mb=50.0, sub_b_mb=300.0, sub_both_mb=40.0))
        if i < 12:
            for v in ("default", "v020"):
                pairs.append(dict(run=run, kind="orthogonal", a=v, b="battenberg", set="main", d_purity=0.02,
                                  ploidy_class="same", agree=True, same_total=0.9, same_alleles=0.85, sub_a_mb=50.0,
                                  sub_b_mb=80.0, sub_both_mb=30.0))
        if 3 <= i < 11:
            pairs.append(dict(run=run, kind="tumour_only", a="tumour_only", b="default", set="main", d_purity=0.1,
                              ploidy_class="same", agree=False, same_total=0.8, purity_b=0.8, phi_b_a=5.0))
    pd.DataFrame(rows).to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    pd.DataFrame(pairs).to_csv(tmp_path / "p.tsv", sep="\t", index=False)


def test_aggregate_has_no_small_cell_and_check_catches_leaks(tmp_path, capsys):
    _synthetic(tmp_path)
    agg = tmp_path / "aggregate"
    cohort.main(["aggregate", "--samples", str(tmp_path / "s.tsv"), "--pairs", str(tmp_path / "p.tsv"), "--outdir", str(agg)])
    assert sorted(os.listdir(agg)) == sorted(cohort.EXPECTED_FILES)
    text = {f: (agg / f).read_text() for f in os.listdir(agg)}
    everything = "\n".join(text.values())
    assert "S0" not in everything and "P0" not in everything and "rare" not in everything
    t0 = pd.read_csv(agg / "T0_cohort.tsv", sep="\t", dtype=str).set_index("item").n
    assert t0["without a normal"] == "<5 of 30" and t0["with a normal"] == ">25 of 30" and t0["group sarcoma"] == "26"
    assert t0["group other (groups under 5 merged)"] == "<5"
    t1 = pd.read_csv(agg / "T1_noise.tsv", sep="\t", dtype=str, keep_default_na=False)
    assert set(t1.samples) == {"with a normal"} and (t1.q05 != "").all()        # 27 matched: tails shown; 3 unmatched: no row
    t3 = pd.read_csv(agg / "T3_flags.tsv", sep="\t", dtype=str)
    assert set(t3.ambiguous) == {"<5 of 30"}
    t4 = pd.read_csv(agg / "T4_variants.tsv", sep="\t", dtype=str)
    assert t4.agree.iloc[0] == ">25 of 30"                                      # 29 agree: the one that does not is not singled out
    t7 = pd.read_csv(agg / "T7_tumour_only.tsv", sep="\t", dtype=str)
    assert list(t7.samples) == ["all", "0.7 or more"] and t7.agree.iloc[0] == "0 of 8"
    sig = pd.read_csv(agg / "T10_signals.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("signal")
    assert sig.loc["S3", "raised"] == "no" and sig.loc["S4", "raised"] == "too few samples"
    assert sig.loc["S5", "raised"] == "no" and sig.loc["S5", "value"] == "+0 points"
    assert sig.loc["S3", "value"] == "<17%"                                     # one of 30, not shown as 3%
    assert "5e+05" not in everything and "500000" in text["T1_noise.tsv"]

    src = _samples(tmp_path)
    cohort.main(["manifest", "--samples", str(src), "--out-manifest", str(tmp_path / "m.tsv"),
                 "--out-key", str(tmp_path / "k.tsv"), "--seed", "7"])
    check = ["check", "--aggregate", str(agg), "--manifest", str(tmp_path / "m.tsv"), "--key", str(tmp_path / "k.tsv")]
    cohort.main(check)
    for leak, what in (("PAT03-T1", "sample id"), ("S017 looked odd", "code"), ("/data/cohort/x/y.bam", "path"),
                       ("gain on chr17", "position")):
        (agg / "REPORT.md").write_text(text["REPORT.md"] + "\n" + leak + "\n")
        capsys.readouterr()
        with pytest.raises(SystemExit):
            cohort.main(check)
        out = capsys.readouterr().out
        assert "FAIL REPORT.md" in out and leak not in out, what            # the leak itself is not printed
    (agg / "REPORT.md").write_text(text["REPORT.md"])
    (agg / "notes.txt").write_text("free text")
    with pytest.raises(SystemExit):
        cohort.main(check)
