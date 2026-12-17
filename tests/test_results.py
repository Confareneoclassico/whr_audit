"""The results document (scripts/50_results.py) on the outputs of a synthetic
run at a tiny sample size: every table and figure is written, the numbers
quoted in the text are defined, and the document compiles. The convergence
scripts 21 and 31 run first, since the document reads the indices at N/2 that
they save; their saved indices must reproduce the change criterion. No
estimate from real survey data is made."""
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import synthetic
from whraudit import microdata, pipeline, results, whr

ROOT = Path(__file__).resolve().parents[1]


def run(script, *args):
    r = subprocess.run([sys.executable, "-I", str(ROOT / "scripts" / script), *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.mark.slow
def test_results_document(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    synthetic.gfs_wide(raw / "gfs.csv")
    synthetic.ess_archives(raw)
    synthetic.evs_archive(raw)
    out = tmp_path / "out"
    gfs3, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", 3)])
    gfs, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", w) for w in (1, 2, 3)])
    ess, _ = microdata.read_all(microdata.ess_sources(raw))
    evs, _ = microdata.read_all([microdata.evs_wvs_source(raw)])
    cy, panel = synthetic.mode_inputs(whr.current())
    pipeline.calibrate(out, gfs, ess, cy=cy, panel=panel, R=100)
    pipeline.experiment_run(out, m0=5, m_max=6, R=20)
    for name, frame in [("GFS", gfs3), ("EVS/WVS", evs), ("ESS", ess), ("GFS waves 1-3", gfs)]:
        pipeline.companion_run(name, frame, out, m0=5, m_max=6, R=20)
    pipeline.hypotheses_run(out)
    run("05_anchors.py", "--out", out)
    run("21_convergence_table.py", "--out", out)
    for name, arg in [("GFS", ["--gfs", raw / "gfs.csv"]), ("EVS/WVS", ["--evs-wvs", raw]), ("ESS", ["--ess", raw]),
                      ("GFS waves 1-3", ["--gfs", raw / "gfs.csv"])]:
        run("31_companion_convergence_table.py", "--dataset", name, *arg, "--out", out)
    # the saved indices at N/2 reproduce the change criterion of every pair
    for sub in ["experiment", "companion/GFS", "companion/EVS_WVS", "companion/ESS", "companion/GFS_waves_1-3"]:
        d = out / sub
        full, half = pd.read_csv(d / "indices.csv"), pd.read_csv(d / "indices_half.csv")
        for r in pd.read_csv(d / "convergence_final.csv").itertuples():
            a = full[(full.output == r.output) & (full.metric == r.metric)].set_index("input")["index"]
            b = half[(half.output == r.output) & (half.metric == r.metric)].set_index("input")["index"]
            assert np.nanmax(np.abs(a - b.reindex(a.index))) == pytest.approx(r.change, abs=1e-12), (sub, r.output, r.metric)
    # the replays with a record of every sample size, which the figures of convergence of the indices read
    run("22_convergence_history.py", "--out", out, "--m0", 5, "--R", 20)
    for name, arg in [("GFS", ["--gfs", raw / "gfs.csv"]), ("EVS/WVS", ["--evs-wvs", raw]), ("ESS", ["--ess", raw]),
                      ("GFS waves 1-3", ["--gfs", raw / "gfs.csv"])]:
        run("32_companion_convergence_history.py", "--dataset", name, *arg, "--out", out, "--m0", 5, "--R", 20)
    # the exploratory continuation beyond the cap, which a section of its own reports
    beyond = tmp_path / "beyond"
    run("60_beyond_the_cap.py", "--dataset", "main", "--out", out, "--dest", beyond, "--m0", 5, "--m-max", 7, "--R", 20)
    for name, arg in [("GFS", ["--gfs", raw / "gfs.csv"]), ("EVS/WVS", ["--evs-wvs", raw]), ("ESS", ["--ess", raw]),
                      ("GFS waves 1-3", ["--gfs", raw / "gfs.csv"])]:
        run("60_beyond_the_cap.py", "--dataset", name, *arg, "--out", out, "--dest", beyond, "--m0", 5, "--m-max", 7, "--R", 20)
    paper = tmp_path / "paper"
    run("50_results.py", "--out", out, "--paper", paper, "--beyond", beyond, *(["--compile"] if shutil.which("latexmk") else []))
    assert "\\beyondtrue" in (paper / "facts.tex").read_text()
    tables = {p.stem for p in (paper / "tables").glob("*.tex")}
    assert tables >= {"tab_tau", "tab_mode", "tab_offsets", "tab_ua", "tab_ranks_top", "tab_ranks_all", "tab_anchors",
                      "tab_hypotheses", "tab_convergence", "tab_dummy", "tab_agreement", "tab_agreement_outputs",
                      "tab_companion_ua", "tab_companion_sa", "tab_indices_main", "tab_indices_companion", "tab_ot_parts",
                      "tab_shifts_main", "tab_shifts_companion"}
    assert {p.stem for p in (paper / "figures").glob("*.pdf")} == {"fig_distributions", "fig_ranks", "fig_indices",
                                                                   "fig_shifts_main", "fig_shifts_companion",
                                                                   "fig_convergence", "fig_conv_S1", "fig_conv_ST",
                                                                   "fig_conv_delta", "fig_conv_ot", "fig_conv_YC1",
                                                                   "fig_conv_YC4", "fig_beyond"}
    facts = (paper / "facts.tex").read_text()
    template = (paper / "results.tex").read_text()
    used = set(__import__("re").findall(r"\\(fact[A-Za-z]+)", template))
    assert used and all(rf"\newcommand{{\{u}}}" in facts for u in used)
    if shutil.which("latexmk"):
        assert (paper / "results.pdf").stat().st_size > 0
        log = (paper / "results.log").read_text(errors="ignore")
        assert "Undefined control sequence" not in log and "There were undefined references" not in log


def test_rank_roles_break_ties_and_list_them():
    rk = pd.DataFrame({"country": list("ABCDE"), "published": [1, 2, 3, 4, 5],
                       "rank_median": [2, 1, 5, 6, 4], "rank_lo": [1, 1, 1, 2, 1], "rank_hi": [5, 3, 9, 9, 6]})
    roles = results.rank_roles(rk)
    assert roles["first"] == ("A", [])
    assert roles["rise"] == ("E", ["B"])              # both rise by one place: the larger published rank is named
    assert roles["fall"] == ("D", ["C"])
    assert roles["widest"] == ("C", [])


def test_phrases():
    assert results.span(2, 3) == "two or three" and results.span(2, 7) == "two to seven" and results.span(4, 4) == "four"
    assert results.and_list(["a", "b", "c"]) == "a, b and c"
    assert results.join_groups(["x of a and b", "y of c"]) == "x of a and b, and y of c"
    assert results.f(-0.1234, 3) == "$-$0.123" and results.f(np.nan) == "--"
