"""Convergence history of one companion run: the sequential design replayed
step for step (whraudit/history.py) from the same microdata, with the indices
and their 95% intervals and the four statistics of Sarrazin et al. (2016) for
every output and metric at every N, as scripts/22_convergence_history.py does
for the main experiment. The replay must reproduce the run (its largest
statistics at every N and its indices at the last N), or nothing is written.
Reporting only. Writes companion/<dataset>/convergence_steps.csv,
convergence_history.csv and replay_check.json.
  python3 -I scripts/32_companion_convergence_history.py --dataset GFS --gfs <file> --out <output folder> --workers 3
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import json  # noqa: E402

import numpy as np  # noqa: E402

from whraudit import companion, history, microdata, pipeline, whr  # noqa: E402
from whraudit.cli import names, parser  # noqa: E402

TOL = 1e-12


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


def build(a, d):
    """The companion model of the run, checked against the countries it kept."""
    C = companion.build(frame_of(a), whr.current(), dataset=a.dataset, **pipeline.COMPANION[a.dataset])
    if list(C.iso3) != json.loads((d / "setup.json").read_text())["countries"]:
        raise SystemExit("the countries differ from those of the run")
    return C


if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--dataset", required=True, choices=list(pipeline.COMPANION))
    p.add_argument("--gfs", type=Path)
    p.add_argument("--ess", type=Path)
    p.add_argument("--evs-wvs", type=Path)
    p.add_argument("--m0", type=int, default=10)
    p.add_argument("--R", type=int, default=1000)
    a = p.parse_args()
    d = a.out / "companion" / a.dataset.replace("/", "_").replace(" ", "_")
    N = int(json.loads((d / "run.json").read_text())["N"])
    C = build(a, d)
    h = history.history(lambda X: companion.run(C, X), C.inputs, companion.INTEGER, pipeline.SEED_COMPANION[a.dataset],
                        "C7 dummy", m0=a.m0, m_max=int(np.log2(N)), R=a.R, workers=a.workers)
    check = history.check_and_write(d, h, N, pipeline.load_indices(d / "indices.npz"), pipeline.write_json, TOL)
    print(json.dumps(check, indent=1))
