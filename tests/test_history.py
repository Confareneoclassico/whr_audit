"""The convergence history (whraudit/history.py, scripts 22, 32 and 60) on
synthetic runs at tiny sample sizes: the replay reproduces each run's logged
statistics and saved indices, and the continuation beyond the cap gives what
sensitivity.sequential gives when run to the larger cap from the start. No
estimate from real survey data is made."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import synthetic
from whraudit import experiment as ex, history, microdata, pipeline, sensitivity as sa, whr

ROOT = Path(__file__).resolve().parents[1]


def run(script, *args):
    r = subprocess.run([sys.executable, "-I", str(ROOT / "scripts" / script), *map(str, args)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.mark.slow
def test_replay_and_continuation(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    synthetic.gfs_wide(raw / "gfs.csv")
    synthetic.ess_archives(raw)
    out = tmp_path / "out"
    gfs3, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", 3)])
    gfs, _ = microdata.read_all([microdata.gfs_source(raw / "gfs.csv", w) for w in (1, 2, 3)])
    ess, _ = microdata.read_all(microdata.ess_sources(raw))
    cy, panel = synthetic.mode_inputs(whr.current())
    pipeline.calibrate(out, gfs, ess, cy=cy, panel=panel, R=100)
    pipeline.experiment_run(out, m0=5, m_max=6, R=20)
    pipeline.companion_run("GFS", gfs3, out, m0=5, m_max=6, R=20)
    # the replays reproduce the runs (the scripts write nothing otherwise)
    run("22_convergence_history.py", "--out", out, "--m0", 5, "--R", 20)
    run("32_companion_convergence_history.py", "--dataset", "GFS", "--gfs", raw / "gfs.csv", "--out", out, "--m0", 5, "--R", 20)
    for sub in ["experiment", "companion/GFS"]:
        d = out / sub
        assert json.loads((d / "replay_check.json").read_text())["largest difference of the indices at the last N"] == 0
        steps, logged = pd.read_csv(d / "convergence_steps.csv"), pd.read_csv(d / "convergence.csv")
        for c in sa.CRITERIA:
            worst = steps.groupby("N")[c].max().to_numpy()
            assert np.allclose(worst, logged[c].to_numpy(), atol=0, rtol=0, equal_nan=True), (sub, c)
        hist = pd.read_csv(d / "convergence_history.csv")
        last = hist[hist.N == hist.N.max()].drop(columns="N").reset_index(drop=True)
        saved = pd.read_csv(d / "indices.csv")
        assert np.array_equal(last[["index", "lo", "hi"]].to_numpy(), saved[["index", "lo", "hi"]].to_numpy(), equal_nan=True)
    # beyond the cap: the same as sequential() run to the larger cap from the start
    dest = tmp_path / "beyond"
    run("60_beyond_the_cap.py", "--dataset", "main", "--out", out, "--dest", dest, "--m0", 5, "--m-max", 7, "--R", 20)
    run("60_beyond_the_cap.py", "--dataset", "GFS", "--gfs", raw / "gfs.csv", "--out", out, "--dest", dest,
        "--m0", 5, "--m-max", 7, "--R", 20)
    S = ex.build(pipeline.load_calibration(out / "calibration" / "calibration.npz"))
    ref = sa.sequential(lambda X: ex.run(S, X), ex.INPUTS, ex.INTEGER, pipeline.SEED_MAIN, 5, 7, 20, log=lambda m: None)
    e = dest / "experiment"
    got = pd.read_csv(e / "convergence.csv")
    want = pd.DataFrame(ref["history"]).set_index("N").loc[got.N]
    for c in sa.CRITERIA:
        assert np.array_equal(got[c].to_numpy(), want[c].to_numpy(), equal_nan=True), c
    assert json.loads((e / "continuation_check.json").read_text())["largest difference of its point estimates from the saved ones"] == 0
    hist = pd.read_csv(e / "convergence_history.csv")
    last = hist[hist.N == ref["N"]]
    for r in last.itertuples():
        point = ref["indices"][r.output][r.metric][0][[n for n, _, _ in ex.INPUTS].index(r.input)]
        assert r.index == pytest.approx(point, rel=1e-12, abs=1e-15)      # as written to the CSV
    assert json.loads((dest / "companion" / "GFS" / "run.json").read_text())["N"] == 128
    # the output folder of the confirmatory runs is left as it was, apart from the replay files
    assert not (out / "experiment" / "continuation_check.json").exists()


def test_compare_history_needs_the_same_sizes():
    a = pd.DataFrame({"N": [32, 64], **{c: [1.0, 0.5] for c in sa.CRITERIA}})
    b = a.copy()
    assert history.compare_history(a, b) == 0
    b.loc[1, "widest"] = 0.4
    assert history.compare_history(a, b) == pytest.approx(0.1)
    with pytest.raises(ValueError):
        history.compare_history(a, b.iloc[:1])


def test_sizes_that_the_exact_class_count_changes():
    from whraudit import history
    assert history.class_count_changed([2 ** m for m in range(10, 17)]) == [2048, 4096, 16384, 32768]
