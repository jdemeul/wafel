"""Smoke and edge-case tests for wafel.plot (mini genome, fast)."""
import numpy as np
import pytest
import matplotlib
from matplotlib.figure import Figure

from wafel import fit, normalise as nz, plot, segment as sg, simulate as sim
from wafel.schema import Config


def _run(seed=3, sex="XX", n_sub=6):
    cfg = Config()
    g = sim.genome("mini")
    prof = sim.random_profile(np.random.default_rng(seed), g, n_clonal=14, n_subclonal=n_sub, ccfs=(0.25, 0.4))
    res = sim.simulate(prof, g, purity=0.65, depth=30, tumour_only=True, seed=seed)
    bins = nz.normalise(res.bins, cfg=cfg)
    noise = nz.estimate_noise(bins, res.hap, cfg)
    segs, pieces = sg.segment(bins, res.hap, cfg, noise=noise, sex=sex)
    fr = fit.fit_and_call(segs, pieces, noise, cfg)
    return bins, res.hap, fr


@pytest.fixture(scope="module")
def data():
    return _run()


@pytest.fixture(scope="module")
def data_xy():
    return _run(seed=5, sex="XY")


def _phaselets(fr):
    p = fr.pieces.copy()
    p["post_h1_major"] = p["n_h1"] >= p["n_h2"]
    return p[["chrom", "start", "end", "ps", "segment_id", "post_h1_major"]]


def _png_ok(path, min_bytes=20_000):
    assert path.exists() and path.stat().st_size > min_bytes
    assert path.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_profile(data, tmp_path):
    bins, hap, fr = data
    out = tmp_path / "p.png"
    fig = plot.plot_profile(bins, hap, fr.calls, fr.pieces, purity=fr.rho, ploidy=fr.ploidy,
                            title="t", path=out)
    assert isinstance(fig, Figure)
    assert len(fig.axes) == 3
    _png_ok(out)


def test_profile_with_phaselets(data, tmp_path):
    bins, hap, fr = data
    out = tmp_path / "p.png"
    fig = plot.plot_profile(bins, hap, fr.calls, fr.pieces, _phaselets(fr), purity=fr.rho,
                            ploidy=fr.ploidy, path=out)
    assert isinstance(fig, Figure)
    _png_ok(out)


def test_profile_purity_nan_and_no_path(data):
    bins, hap, fr = data
    fig = plot.plot_profile(bins, hap, fr.calls, fr.pieces, purity=np.nan, ploidy=np.nan)
    assert isinstance(fig, Figure)


def test_profile_no_subclonal(data, tmp_path):
    bins, hap, fr = data
    calls = fr.calls.copy()
    calls["call"] = "clonal"
    calls[["n_maj2", "n_min2", "frac2"]] = np.nan
    calls["frac1"] = 1.0
    out = tmp_path / "p.png"
    fig = plot.plot_profile(bins, hap, calls, fr.pieces, purity=fr.rho, ploidy=fr.ploidy, path=out)
    assert isinstance(fig, Figure)
    _png_ok(out)


def test_profile_total_only_chromosome(data_xy, tmp_path):
    bins, hap, fr = data_xy
    out = tmp_path / "p.png"
    fig = plot.plot_profile(bins, hap, fr.calls, fr.pieces, purity=fr.rho, ploidy=fr.ploidy, path=out)
    assert isinstance(fig, Figure)
    _png_ok(out)
    out2 = tmp_path / "l.png"
    plot.plot_lattice(fr.calls, fr.rho, fr.psi, path=out2)
    _png_ok(out2, 10_000)


def test_profile_extreme_copy_number_clips(data, tmp_path):
    bins, hap, fr = data
    calls = fr.calls.copy()
    calls.loc[calls.index[0], ["n_maj1", "r"]] = [15.0, 6.0]
    out = tmp_path / "p.png"
    assert isinstance(plot.plot_profile(bins, hap, calls, fr.pieces, purity=fr.rho,
                                        ploidy=fr.ploidy, path=out), Figure)
    _png_ok(out)


def test_sunrise(data, tmp_path):
    _, _, fr = data
    out = tmp_path / "s.png"
    fig = plot.plot_sunrise(fr.distance, fr.rho_axis, fr.psi_axis, fr.solutions, path=out)
    assert isinstance(fig, Figure)
    _png_ok(out, 10_000)


def test_sunrise_no_solutions(data):
    _, _, fr = data
    fig = plot.plot_sunrise(fr.distance, fr.rho_axis, fr.psi_axis, fr.solutions.iloc[0:0])
    assert isinstance(fig, Figure)


def test_lattice(data, tmp_path):
    _, _, fr = data
    out = tmp_path / "l.png"
    fig = plot.plot_lattice(fr.calls, fr.rho, fr.psi, path=out)
    assert isinstance(fig, Figure)
    _png_ok(out, 10_000)


def test_lattice_purity_nan(data, tmp_path):
    _, _, fr = data
    out = tmp_path / "l.png"
    fig = plot.plot_lattice(fr.calls, np.nan, np.nan, path=out)
    assert isinstance(fig, Figure)
    _png_ok(out, 8_000)


def test_lattice_no_subclonal(data):
    _, _, fr = data
    calls = fr.calls[fr.calls["call"] != "subclonal"]
    assert isinstance(plot.plot_lattice(calls, fr.rho, fr.psi), Figure)


def test_does_not_change_backend_or_rcparams(data, tmp_path):
    bins, hap, fr = data
    backend = matplotlib.get_backend()
    fs = matplotlib.rcParams["font.size"]
    plot.plot_lattice(fr.calls, fr.rho, fr.psi, path=tmp_path / "l.png")
    plot.plot_sunrise(fr.distance, fr.rho_axis, fr.psi_axis, fr.solutions)
    assert matplotlib.get_backend() == backend
    assert matplotlib.rcParams["font.size"] == fs
    assert "pyplot" not in plot.__dict__


def test_profile_total_only_desert_segments_use_n_tot(data, tmp_path):
    """roh / het_desert segments without allele-specific states are drawn at n_tot1
    (grey), never at n_maj1."""
    bins, hap, fr = data
    calls = fr.calls.copy().reset_index(drop=True)
    i, j = 0, len(calls) // 2
    calls.loc[i, ["n_maj1", "n_min1", "n_tot1", "b"]] = [np.nan, np.nan, 5.0, np.nan]
    calls.loc[i, ["call", "flags"]] = ["clonal", "unphased;roh;total_only"]
    calls.loc[j, ["n_maj1", "n_min1", "n_tot1", "b"]] = [np.nan, np.nan, 3.0, np.nan]
    calls.loc[j, ["call", "flags"]] = ["clonal", "unphased;het_desert;total_only"]
    if "desert" in calls.columns:
        calls.loc[[i, j], "desert"] = True
    out = tmp_path / "p.png"
    fig = plot.plot_profile(bins, hap, calls, fr.pieces, purity=fr.rho, ploidy=fr.ploidy, path=out)
    _png_ok(out)
    ax3 = fig.axes[2]
    grey = matplotlib.colors.to_rgba(plot.COLOURS["total"])
    ys = {round(float(ln.get_ydata()[0]), 3) for ln in ax3.get_lines()
          if matplotlib.colors.to_rgba(ln.get_color(), 1)[:3] == grey[:3] and len(ln.get_ydata()) == 2}
    assert {5.0, 3.0} <= ys
    labels = [t.get_text() for t in fig.legends[0].get_texts()]
    assert "total copy number (alleles unknown)" in labels
    with pytest.raises(ValueError, match="n_tot1"):
        plot.plot_profile(bins, hap, calls.drop(columns=["n_tot1"]), fr.pieces, purity=fr.rho,
                          ploidy=fr.ploidy)


def _texts(fig):
    return [t.get_text() for ax in fig.axes for t in ax.texts]


def test_lattice_cut_at_extreme_depth_ratio(data, tmp_path):
    """One segment at a depth ratio of 164 (seen on real tumour-only data) must not
    stretch the depth axis; the plot says that it is not shown."""
    _, _, fr = data
    calls = fr.calls.copy()
    ok = calls["r"].notna() & calls["b"].notna()
    r_max = float(calls.loc[ok, "r"].max())
    plain = plot.plot_lattice(calls, fr.rho, fr.psi)
    hidden = [t for t in _texts(plain) if "beyond depth ratio" in t]
    assert (plain.axes[0].get_xlim()[1] >= r_max) == (not hidden)
    i = calls.index[ok][0]
    calls.loc[i, "r"] = 164.0
    out = tmp_path / "l.png"
    fig = plot.plot_lattice(calls, fr.rho, fr.psi, path=out)
    hi = fig.axes[0].get_xlim()[1]
    assert hi < 2 * r_max
    n_hidden = int((calls.loc[ok, "r"] > hi).sum())
    assert n_hidden >= 1 and any(t.startswith(f"{n_hidden} segment{'s' if n_hidden > 1 else ''} beyond depth "
                                              f"ratio") for t in _texts(fig)), _texts(fig)
    _png_ok(out, 10_000)
