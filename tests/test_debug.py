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
