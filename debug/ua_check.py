"""Debugging pass of 19 December 2026: the uncertainty analysis of the main
experiment rechecked from outside the pipeline.

The rank intervals of every country (ranks.csv) are recomputed from the
scores of the second implementation of the model (debug/second_model.py) on
the 2N points of A and B of the confirmatory design, and the summaries of the
outputs (uncertainty.csv) from the stored outputs on A and B, both with code
written apart from whraudit.report: quantiles 2.5, 50 and 97.5 of the 2N runs,
the share of runs in which a country is first and in the top ten, and for the
indicators Y2 and Y9 the probability with a bootstrap interval over the base
rows (a fresh bootstrap, so its bounds agree within Monte Carlo error).

    python3 -I debug/ua_check.py --out <output folder> --calibration <calibration.npz>
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
import pandas as pd


def _second_model():
    spec = importlib.util.spec_from_file_location("second_model", ROOT / "debug" / "second_model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def points(out, k=14):
    from scipy.stats import qmc

    from whraudit import pipeline
    N = int(json.loads((Path(out) / "experiment" / "run.json").read_text())["N"])
    base = qmc.Sobol(d=2 * k, scramble=True, seed=pipeline.SEED_MAIN).random_base2(int(np.log2(N)))
    return np.vstack([base[:, :k], base[:, k:]]), N


def rank_check(out, calibration, z=1.959964, batch=8192):
    """z: the normal quantile of the WHR intervals; the code's constant by
    default, so that scores agree to machine precision."""
    sm = _second_model()
    sm.Z = z
    D = sm.Data(calibration)
    U, _ = points(out)
    ranks = np.empty((len(U), len(D.iso3)), dtype=np.int64)
    for s in range(0, len(U), batch):
        sc = sm.scores(D, U[s:s + batch])
        order = np.argsort(-sc, axis=1, kind="stable")
        r = np.empty_like(order)
        np.put_along_axis(r, order, np.arange(1, sc.shape[1] + 1)[None, :], axis=1)
        ranks[s:s + batch] = r
    q = np.percentile(ranks, [2.5, 50, 97.5], axis=0)
    mine = pd.DataFrame({"iso3": D.iso3, "rank_lo": q[0], "rank_median": q[1], "rank_hi": q[2],
                         "p_first": (ranks == 1).mean(axis=0), "p_top10": (ranks <= 10).mean(axis=0)})
    saved = pd.read_csv(Path(out) / "experiment" / "ranks.csv")
    assert list(saved.iso3) == list(mine.iso3)
    cols = ["rank_lo", "rank_median", "rank_hi", "p_first", "p_top10"]
    return {c: float(np.max(np.abs(mine[c].to_numpy() - saved[c].to_numpy()))) for c in cols}


def output_check(out, R=1000, seed=7):
    Z = np.load(Path(out) / "experiment" / "outputs_AB.npz")
    saved = pd.read_csv(Path(out) / "experiment" / "uncertainty.csv").set_index("output")
    rows = []
    rng = np.random.default_rng(seed)
    for o in Z.files:
        y = np.asarray(Z[o], float)
        comps = [(o, y[0], y[1])] if y.ndim == 2 else [(f"{o}[{j + 1}]", y[0][:, j], y[1][:, j]) for j in range(y.shape[2])]
        for name, a, b in comps:
            v = np.concatenate([a, b])
            r = {"mean": v.mean(), "sd": v.std(), "q2.5": np.percentile(v, 2.5), "q50": np.median(v),
                 "q97.5": np.percentile(v, 97.5)}
            if o in ("Y2", "Y9"):
                N = len(a)
                reps = np.array([(a[i] + b[i]).sum() / (2 * N) for i in rng.integers(0, N, (R, N))])
                r.update({"probability": v.mean(), "p_lo": np.percentile(reps, 2.5), "p_hi": np.percentile(reps, 97.5)})
            for k, val in r.items():
                rows.append({"output": name, "quantity": k, "recomputed": val, "saved": saved.loc[name, k]})
    t = pd.DataFrame(rows)
    t["diff"] = (t.recomputed - t.saved).abs()
    return t


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--calibration", required=True, type=Path)
    a = p.parse_args()
    print("rank intervals of every country, largest differences:", rank_check(a.out, a.calibration))
    t = output_check(a.out)
    print("output summaries, largest differences:")
    print(t.groupby("quantity")["diff"].max().to_string())
