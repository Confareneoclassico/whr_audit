"""The checks of the debugging pass of 19 December 2026 (debug/), on public
data and a synthetic calibration: the second implementation of the model
agrees with whraudit.experiment run by run."""
import importlib.util
from pathlib import Path

import numpy as np

from whraudit import whr

ROOT = Path(__file__).resolve().parents[1]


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
