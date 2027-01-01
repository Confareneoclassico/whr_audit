"""The checks of the debugging pass of 19 December 2026 (debug/), on public
data and a synthetic calibration: the second implementation of the model
agrees with whraudit.experiment run by run."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from whraudit import pipeline, whr

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module", autouse=True)
def parsed_gallup_table():
    """The checks read the parsed table of the interview modes, which the
    pipeline writes to data/derived/ when it first needs it."""
    pipeline.gallup_country_years()


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "debug" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def synthetic_calibration(path, seed=7):
    d = whr.current()
    rng = np.random.default_rng(seed)
    n = len(d)
    offsets = np.where(rng.random(n) < 0.16, rng.normal(0.4, 0.5, n), np.nan)
    np.savez(path, iso3=d.iso3.to_numpy().astype(str), tau=np.array([[0.37, 0.69], [0.18, 0.48], [0.17, 0.30]]),
             mode_beta=np.array([-0.04, 0.54]), mode_cov=np.array([[0.0088, 0.002], [0.002, 0.087]]),
             offsets=offsets, offset_mean=rng.normal(0.4, 0.2, n), offset_sd=np.abs(rng.normal(0.5, 0.2, n)))
    return path


def test_second_model_agrees_with_the_pipeline(tmp_path):
    sm = _load("second_model")
    report, bad = sm.compare(synthetic_calibration(tmp_path / "calibration.npz"), points=400, seed_=3)
    assert bad == [], report
    assert report["scores"] < 1e-7
    for k in ["Y1", "Y2", "Y4", "Y5", "Y7", "Y8", "Y9"]:
        assert report[k]["max"] == 0, (k, report[k])


def test_given_data_matches_the_estimator():
    from whraudit import sensitivity
    ic = _load("indices_check")
    rng = np.random.default_rng(11)
    n = 3000
    cls = rng.integers(0, 7, n)
    for integer, y in [(False, rng.normal(size=n) + 0.3 * cls), (True, rng.poisson(2 + cls))]:
        mine, shifts = ic.given_data(y, cls, integer)
        ref, ref_shifts = sensitivity.GivenData(y, [cls], integer).indices(np.ones(n))
        for f in ic.FAMILIES_GD:
            assert abs(mine[f] - ref[f][0]) < 1e-12, (integer, f, mine[f], ref[f][0])
        assert np.allclose(shifts, ref_shifts[0], atol=1e-12)


def test_w2_matches_the_estimator():
    from whraudit import sensitivity
    ic = _load("indices_check")
    rng = np.random.default_rng(12)
    for na, nb in [(10, 10), (7, 31), (500, 1300)]:
        a, b = rng.gamma(2, size=na), rng.normal(size=nb)
        assert abs(ic.w2_squared(a, b) - sensitivity.w2sq(a, b)) < 1e-12


def test_cube_root_floor():
    ic = _load("indices_check")
    for n in list(range(1, 2000)) + [2 ** m for m in range(10, 22)]:
        m = ic.cube_root_floor(n)
        assert m ** 3 <= n < (m + 1) ** 3


def test_indices_recomputed_from_a_small_run(tmp_path):
    """End to end on a synthetic calibration: the pipeline runs the main
    experiment at N = 2^7 and the given-data indices and shifts it saves are
    recomputed exactly; the variance-based check runs."""
    from whraudit import pipeline
    ic = _load("indices_check")
    cal = synthetic_calibration(tmp_path / "calibration.npz")
    pipeline.experiment_run(tmp_path, m0=7, m_max=7, R=20, cal=pipeline.load_calibration(cal))
    g, s, M = ic.given_data_check(tmp_path)
    assert M == 6 and len(g) == 10 * 12 * 5
    assert g["diff"].max() < 1e-9, g.sort_values("diff").tail()
    assert s["diff"].max() < 1e-9
    c = ic.class_count_effect(tmp_path, ms=(5,))          # 2N = 64: the code takes 3 classes, the protocol 4
    assert set(c["M code"]) == {3} and set(c["M protocol"]) == {4}
    v = ic.variance_check(tmp_path, cal, m=5, R=20)
    assert len(v) == 10 * 14 * 2
    h = pipeline.huber_check(tmp_path, cal=pipeline.load_calibration(cal))
    assert h["runs"] == 16 * 128 and 0 < h["huber fits"] < h["runs"]
    assert h["stopped at the limit"] <= h["huber fits"] and set(h["outputs"]) == {f"Y{i}" for i in range(1, 11)}
    ua = _load("ua_check")
    r = ua.rank_check(tmp_path, cal)
    assert max(r.values()) == 0, r
    t = ua.output_check(tmp_path, R=200)
    exact = t[~t.quantity.isin(["p_lo", "p_hi"])]
    assert exact["diff"].max() < 1e-12, exact.sort_values("diff").tail()
    assert t[t.quantity.isin(["p_lo", "p_hi"])]["diff"].max() < 0.1


def test_second_companion_agrees_with_the_pipeline():
    """The second implementation of the companion experiment on a synthetic
    ESS-like frame with two modes and three rounds."""
    import synthetic

    from whraudit import whr
    cc = _load("companion_check")
    current = whr.current()
    countries = list(current.iso3[:12])
    f = synthetic.frame(countries, rounds=(9, 10, 11), n=800, seed=4, mu={c: 8 - 0.35 * i for i, c in enumerate(countries)},
                        dataset="ESS", modes=("f2f", "sc"), mode_p={c: (0.6, 0.4) for c in countries})
    t, n = cc.compare(f, "ESS", runs=24, seed=2)
    assert n == 12
    assert t["scores"].max() < 1e-12 and t["YC1"].max() < 1e-12
    assert t[["YC2", "YC3", "YC4"]].to_numpy().max() == 0


def test_hypotheses_recomputed_on_synthetic_data():
    """H1 and H2 on a synthetic GFS-like frame: the separate code gives the
    same point estimates and, with its own bootstrap, bounds within Monte
    Carlo error."""
    import synthetic

    from whraudit import calibration, hypotheses, pipeline, whr
    hc = _load("hypotheses_check")
    countries = list(whr.current().iso3[:15])
    f = synthetic.frame(countries, rounds=(3,), n=700, seed=9)
    q = pipeline.QUESTIONS
    reps = calibration.country_replicates(f[f["round"] == 3], q, list(range(11)), R=400, label="test")
    a = hypotheses.h1(reps, q.index("ladder"), q.index("lifesat"), np.arange(11.0))
    b = hypotheses.h2(reps, q.index("ladder"), np.arange(11.0))
    mine1, mine2 = hc.h1_h2(f, R=400, seed=5)
    assert mine1["countries"] == a["countries"]
    assert np.allclose(mine1["point"], a["point"], atol=1e-12)
    assert np.all(np.abs(mine1["hi"] - a["hi"]) < 0.1)
    assert mine2["order"] == b["order"]
    for p, r in zip(mine2["pairs"], b["pairs"], strict=True):
        assert abs(p["max_ab"] - r["max_ab"]) < 1e-12 and abs(p["max_ba"] - r["max_ba"]) < 1e-12
        assert abs(p["lo_ab"] - r["lo_ab"]) < 0.05 and abs(p["lo_ba"] - r["lo_ba"]) < 0.05


def test_screening_against_the_dummy():
    """An input is influential when the lower bound of its interval exceeds
    the upper bound of the dummy's (protocol, Section 6)."""
    import pandas as pd
    from whraudit import report
    inputs = [("A", "continuous", None), ("B", "continuous", None), ("D dummy", "continuous", None)]
    rng = np.random.default_rng(0)
    reps = np.column_stack([rng.normal(0.30, 0.01, 1000), rng.normal(0.02, 0.01, 1000), rng.normal(0.01, 0.01, 1000)])
    t = report.index_table({"Y": {"delta": (reps.mean(axis=0), reps)}}, inputs, "D dummy").set_index("input")
    assert t.loc["A", "influential"] and not t.loc["B", "influential"]
    assert pd.isna(t.loc["D dummy", "influential"])
