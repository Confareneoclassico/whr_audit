"""Convergence history of the main experiment: the sequential design replayed
step for step (whraudit/history.py), with the indices and their 95% intervals
and the four statistics of Sarrazin et al. (2016) for every output and metric
at every N, which the run logged only as their largest values. The replay
must reproduce the run: its largest statistics at every N must equal those of
experiment/convergence.csv and its indices at the last N those of
experiment/indices.npz, or nothing is written. Reporting only. Writes
experiment/convergence_steps.csv, experiment/convergence_history.csv and
experiment/replay_check.json.
  python3 -I scripts/22_convergence_history.py --out <output folder> --workers 3
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import json  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from whraudit import experiment as ex, history, pipeline  # noqa: E402
from whraudit.cli import parser  # noqa: E402

TOL = 1e-12

if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--m0", type=int, default=10)
    p.add_argument("--R", type=int, default=1000)
    a = p.parse_args()
    e = a.out / "experiment"
    N = int(json.loads((e / "run.json").read_text())["N"])
    S = ex.build(pipeline.load_calibration(a.out / "calibration" / "calibration.npz"))
    h = history.history(lambda X: ex.run(S, X), ex.INPUTS, ex.INTEGER, pipeline.SEED_MAIN, "X14 dummy",
                        m0=a.m0, m_max=int(np.log2(N)), R=a.R, workers=a.workers)
    d_hist = history.compare_history(pd.read_csv(e / "convergence.csv"), h["history"])
    d_ind = history.compare_indices(pipeline.load_indices(e / "indices.npz"), h["res"])
    check = {"N": h["N"], "largest difference of the statistics at every N": d_hist,
             "largest difference of the indices at the last N": d_ind}
    print(json.dumps(check, indent=1))
    if h["N"] != N or d_hist > TOL or d_ind > TOL:
        raise SystemExit("the replay does not reproduce the run; nothing written")
    h["steps"].to_csv(e / "convergence_steps.csv", index=False)
    h["indices"].to_csv(e / "convergence_history.csv", index=False)
    pipeline.write_json(check, e / "replay_check.json")
