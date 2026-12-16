"""Convergence statistics of every output and metric of one companion run at
its final N (Sarrazin et al. 2016: widest interval, screening, ranking,
change since N/2), for the report of what has not converged (protocol,
Section 6), as scripts/21_convergence_table.py does for the main experiment.
The run keeps the indices at N but not those at N/2, so the point estimates
at N/2 are recomputed on the same Sobol' points from the same microdata,
which gives the same values. Reporting only: no index or decision changes,
and nothing is written but companion/<dataset>/convergence_final.csv and the
point estimates at N/2, companion/<dataset>/indices_half.csv.
  python3 -I scripts/31_companion_convergence_table.py --dataset GFS --gfs <file> --out <output folder>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import json  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from whraudit import companion, microdata, pipeline, sensitivity as sa, whr  # noqa: E402
from whraudit.cli import names, parser  # noqa: E402


def frame_of(a):
    """The run's microdata, read as scripts/30_companion.py reads them, without
    rewriting the readers' reports of the output folder."""
    if a.dataset.startswith("GFS"):
        srcs = [microdata.gfs_source(a.gfs, w, names(a).get("GFS")) for w in pipeline.COMPANION[a.dataset]["rounds"]]
    elif a.dataset == "ESS":
        srcs = microdata.ess_sources(a.ess, names(a).get("ESS"))
    else:
        srcs = [microdata.evs_wvs_source(a.evs_wvs, names(a).get("EVS/WVS"))]
    return microdata.read_all(srcs)[0]


if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--dataset", required=True, choices=list(pipeline.COMPANION))
    p.add_argument("--gfs", type=Path)
    p.add_argument("--ess", type=Path)
    p.add_argument("--evs-wvs", type=Path)
    a = p.parse_args()
    d = a.out / "companion" / a.dataset.replace("/", "_").replace(" ", "_")
    ind = pipeline.load_indices(d / "indices.npz")
    N = int(json.loads((d / "run.json").read_text())["N"])
    C = companion.build(frame_of(a), whr.current(), dataset=a.dataset, **pipeline.COMPANION[a.dataset])
    kept = json.loads((d / "setup.json").read_text())["countries"]
    if list(C.iso3) != kept:
        raise SystemExit("the countries differ from those of the run")
    k = len(C.inputs)
    design = sa.Design(k, pipeline.SEED_COMPANION[a.dataset])
    blocks = design.blocks(design.base(int(np.log2(N)) - 1))
    Y = companion.run(C, np.vstack(blocks))
    n = N // 2
    Yb = {o: np.asarray(v, float).reshape((k + 2, n) + np.shape(v)[1:]) for o, v in Y.items()}
    half, _ = sa.analyse(blocks, Yb, C.inputs, companion.INTEGER, R=0, workers=a.workers)
    pd.DataFrame([{"output": o, "metric": f, "input": name, "index": v} for o in companion.OUTPUTS
                  for f in sa.FAMILIES for (name, _, _), v in zip(C.inputs, half[o][f][0])]
                 ).to_csv(d / "indices_half.csv", index=False)
    rows = []
    for o in companion.OUTPUTS:
        for f in sa.FAMILIES:
            point, reps = ind[o][f]
            if np.isnan(point).all():         # a degenerate output, or no index of this family
                continue
            st = sa.convergence(point, reps, half[o][f][0])
            rows.append({"output": o, "metric": f, **st, "converged": sa.converged(st)})
    t = pd.DataFrame(rows)
    t.to_csv(d / "convergence_final.csv", index=False)
    print(t[~t.converged].round(3).to_string(index=False))
