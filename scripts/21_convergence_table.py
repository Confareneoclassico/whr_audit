"""Convergence statistics of every output and metric of the main experiment
at its final N (Sarrazin et al. 2016: widest interval, screening, ranking,
change since N/2), for the report of what has not converged (protocol,
Section 6). The run keeps the indices at N but not those at N/2, so the
point estimates at N/2 are recomputed on the same Sobol' points, which gives
the same values, written to experiment/indices_half.csv for the report of the
inputs behind the change criterion. Reporting only: no index or decision
changes.
  python3 -I scripts/21_convergence_table.py --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import json  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from whraudit import experiment as ex, pipeline, sensitivity as sa  # noqa: E402
from whraudit.cli import parser  # noqa: E402

if __name__ == "__main__":
    a = parser(__doc__).parse_args()
    e = a.out / "experiment"
    ind = pipeline.load_indices(e / "indices.npz")
    N = int(json.loads((e / "run.json").read_text())["N"])
    S = ex.build(pipeline.load_calibration(a.out / "calibration" / "calibration.npz"))
    d = sa.Design(ex.K, pipeline.SEED_MAIN)
    blocks = d.blocks(d.base(int(np.log2(N)) - 1))
    Y = ex.run(S, np.vstack(blocks))
    n = N // 2
    Yb = {o: np.asarray(v).reshape((ex.K + 2, n) + np.shape(v)[1:]) for o, v in Y.items()}
    half, _ = sa.analyse(blocks, Yb, ex.INPUTS, ex.INTEGER, R=0, workers=a.workers)
    pd.DataFrame([{"output": o, "metric": f, "input": name, "index": v} for o in ex.OUTPUTS for f in sa.FAMILIES
                  for (name, _, _), v in zip(ex.INPUTS, half[o][f][0])]).to_csv(e / "indices_half.csv", index=False)
    rows = []
    for o in ex.OUTPUTS:
        for f in sa.FAMILIES:
            point, reps = ind[o][f]
            if np.isnan(point).all():
                continue
            st = sa.convergence(point, reps, half[o][f][0])
            rows.append({"output": o, "metric": f, **st, "converged": sa.converged(st)})
    t = pd.DataFrame(rows)
    t.to_csv(e / "convergence_final.csv", index=False)
    print(t[~t.converged].round(3).to_string(index=False))
