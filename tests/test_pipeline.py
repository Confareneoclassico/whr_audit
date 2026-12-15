"""End-to-end check of the confirmatory pipeline on synthetic microdata at a
tiny sample size: every step runs and writes its outputs. No estimate from
real survey data is made, and the numbers are not looked at."""
import json

import numpy as np
import pandas as pd
import pytest

import synthetic
from whraudit import microdata, pipeline, whr


@pytest.mark.slow
def test_pipeline_end_to_end(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    synthetic.gfs_wide(raw / "gfs.csv")
    synthetic.ess_archives(raw)
    synthetic.evs_archive(raw)
    out = tmp_path / "out"
    gfs, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", w) for w in (1, 2, 3)])
    ess, _ = microdata.read_all(microdata.ess_sources(raw))
    evs, _ = microdata.read_all([microdata.evs_wvs_source(raw)])
    cy, panel = synthetic.mode_inputs(whr.current())
    C = pipeline.calibrate(out, gfs, ess, cy=cy, panel=panel, R=100)
    assert C.tau.shape == (3, 2) and np.all(C.tau[:, 0] <= C.tau[:, 1])
    assert np.isfinite(C.offsets).sum() == 23
    pipeline.experiment_run(out, m0=5, m_max=6, R=20)
    for name, frame in [("GFS", gfs), ("ESS", ess), ("EVS/WVS", evs)]:
        pipeline.companion_run(name, frame, out, m0=5, m_max=5, R=20)
    res = pipeline.hypotheses_run(out)
    assert set(res) == {"H1", "H2", "H3", "H4", "H5"}
    files = ["calibration/calibration.npz", "calibration/calibration.json", "calibration/mode_model.txt",
             "experiment/indices.csv", "experiment/uncertainty.csv", "experiment/ranks.csv",
             "experiment/convergence.csv", "experiment/agreement_by_output.csv", "experiment/shifts.csv",
             "experiment/indices_M_checks.csv", "companion/ESS/indices_M_checks.csv",
             "companion/ESS/indices.csv", "companion/EVS_WVS/ranks.csv", "companion/GFS/setup.json",
             "hypotheses.json", "hypotheses.tex"]
    for f in files:
        assert (out / f).exists(), f
    ua = pd.read_csv(out / "experiment" / "uncertainty.csv")
    assert ua.set_index("output").loc["Y1", "published"] == 1
    assert len(pd.read_csv(out / "experiment" / "ranks.csv")) == 147
    chk = pd.read_csv(out / "experiment" / "indices_M_checks.csv")
    assert set(chk.M) == {2, 5, 10} and set(chk.input) == {"X3 position of tau", "X14 dummy"}
    ess_setup = json.loads((out / "companion" / "ESS" / "setup.json").read_text())
    assert len(ess_setup["countries"]) == 12                  # the country set holds the three rounds


def test_anchors_on_a_synthetic_panel():
    from whraudit import anchors
    rows = []
    for y in (2019, 2020):
        for i, c in enumerate(["A", "B", "C"]):
            r = {"year": y, "rank": i + 1, "country": c, "ladder": 7 - i}
            for j, f in enumerate(whr.FACTORS):
                r["e_" + f] = [0.5, 0.0, 0.2][(i + j + y) % 3]
            rows.append(r)
    t = anchors.anchors_by_edition(pd.DataFrame(rows))
    assert len(t) == 12 and set(t.edition) == {2020, 2021}
    assert (t.anchor_bar == 0).all() and np.allclose(t.gap_ladder, 0.2)
    coef = pd.DataFrame({"edition": 2021, "factor": whr.FACTORS, "beta": 0.4})
    t2 = anchors.anchors_by_edition(pd.DataFrame(rows), coef)
    assert np.allclose(t2[t2.edition == 2021].gap_factor_units, 0.5)


def test_transcribed_coefficients_reproduce_the_published_bars():
    """The coefficients transcribed from each edition (data/external) equal,
    to the printed precision, those implied by the bars and factor values of
    the 2020 and 2021 Figure 2.1 files, and the 2026 ones are the published
    column of the WHR team's file."""
    coef = pd.read_csv(whr.EXTERNAL / "table21_editions.csv", comment="#").set_index(["edition", "factor"]).beta
    assert len(coef) == 42
    assert np.allclose(coef.loc[2026].reindex(whr.FACTORS), whr.coefficients()["published"].to_numpy())
    cols = {"gdp": "Logged GDP per capita", "ss": "Social support", "hle": "Healthy life expectancy",
            "free": "Freedom to make life choices", "gen": "Generosity", "corr": "Perceptions of corruption"}
    expl = {"gdp": "Log GDP per capita"}
    for edition, f in [(2020, "WHR20_Data_Figure_2.1.xls"), (2021, "WHR21_Data_Figure_2.1.xls")]:
        path = whr.RAW / "whr" / f
        if not path.exists():
            pytest.skip("the Figure 2.1 files of 2020-2021 are not in this copy of data/raw")
        d = pd.read_excel(path)
        for k, x in cols.items():
            e = d["Explained by: " + expl.get(k, x)]
            ref = d[x].max() if k == "corr" else d[x].min()
            ok = (d[x] - ref).abs() > 1e-6
            implied = np.median(e[ok] / (d[x] - ref)[ok])
            printed = coef.loc[(edition, k)]
            digits = len(str(abs(printed)).split(".")[1])
            assert abs(implied - printed) <= 0.5 * 10 ** -digits + 1e-9, (edition, k, implied, printed)


@pytest.mark.slow
def test_companion_convergence_table_reproduces_the_stopping_rule(tmp_path):
    """scripts/31_companion_convergence_table.py recomputes the indices at N/2;
    the worst value of each criterion over outputs and metrics must equal the
    one the run logged at its final N."""
    import subprocess
    import sys
    from pathlib import Path
    raw = tmp_path / "raw"
    raw.mkdir()
    synthetic.gfs_wide(raw / "gfs.csv")
    out = tmp_path / "out"
    gfs, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", 3)])
    pipeline.companion_run("GFS", gfs, out, m0=5, m_max=6, R=50)
    script = Path(__file__).resolve().parents[1] / "scripts" / "31_companion_convergence_table.py"
    r = subprocess.run([sys.executable, "-I", str(script), "--dataset", "GFS", "--gfs", str(raw / "gfs.csv"),
                        "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    d = out / "companion" / "GFS"
    t = pd.read_csv(d / "convergence_final.csv")
    last = pd.read_csv(d / "convergence.csv").iloc[-1]
    for c in ["widest", "screening", "ranking", "change"]:
        assert t[c].max() == pytest.approx(last[c], rel=1e-9, abs=1e-12), c
    assert set(json.loads((d / "run.json").read_text())["not converged"]) == \
        {f"{o} {m}" for o, m in t.loc[~t.converged, ["output", "metric"]].itertuples(index=False)}
