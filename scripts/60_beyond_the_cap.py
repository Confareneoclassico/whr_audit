"""Exploratory, beyond the protocol: one run of the sequential design carried
past the cap of N = 2^16 that the protocol fixed (Section 6), to see at which
N, if any, every output and metric meets the criteria of Sarrazin et al.
(2016). The run is rebuilt as the confirmatory one (same calibration or
microdata, Sobol' points, seeds and bootstrap counts); its point estimates at
2^16 must equal the saved ones, so that the continuation starts from the
confirmatory run. N then doubles, with the same stopping rule, up to
2^m_max. Nothing in the output folder changes: the results go to --dest,
with the indices and their intervals and the four statistics at every new N,
and they are reported apart from the confirmatory results (DEVIATIONS.md).
  python3 -I scripts/60_beyond_the_cap.py --dataset main --out <output folder> --dest <folder> --m-max 19 --workers 3
  python3 -I scripts/60_beyond_the_cap.py --dataset ESS --ess <folder> --out <output folder> --dest <folder> --m-max 19
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))     # python3 -I leaves the repository out

import importlib.util  # noqa: E402
import json  # noqa: E402

import numpy as np  # noqa: E402

from whraudit import companion, experiment as ex, history, pipeline, sensitivity as sa  # noqa: E402
from whraudit.cli import parser  # noqa: E402

TOL = 1e-12


def companion_builder():
    """build() of scripts/32_companion_convergence_history.py: the companion
    model of a run from its microdata."""
    spec = importlib.util.spec_from_file_location("s32", Path(__file__).with_name("32_companion_convergence_history.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.build


if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--dataset", required=True, choices=["main", *pipeline.COMPANION])
    p.add_argument("--dest", required=True, type=Path, help="folder for the results beyond the cap")
    p.add_argument("--m-max", type=int, default=19)
    p.add_argument("--gfs", type=Path)
    p.add_argument("--ess", type=Path)
    p.add_argument("--evs-wvs", type=Path)
    p.add_argument("--m0", type=int, default=10)
    p.add_argument("--R", type=int, default=1000)
    a = p.parse_args()
    if a.dataset == "main":
        d = a.out / "experiment"
        S = ex.build(pipeline.load_calibration(a.out / "calibration" / "calibration.npz"))
        model, inputs, integer, seed, dummy = (lambda X: ex.run(S, X)), ex.INPUTS, ex.INTEGER, pipeline.SEED_MAIN, "X14 dummy"
        dest = a.dest / "experiment"
    else:
        sub = a.dataset.replace("/", "_").replace(" ", "_")
        d = a.out / "companion" / sub
        C = companion_builder()(a, d)
        model, inputs, integer, seed, dummy = ((lambda X: companion.run(C, X)), C.inputs, companion.INTEGER,
                                               pipeline.SEED_COMPANION[a.dataset], "C7 dummy")
        dest = a.dest / "companion" / sub
    run = json.loads((d / "run.json").read_text())
    if run["converged"]:
        raise SystemExit("this run converged within the protocol; there is nothing to continue")
    m_cap = int(np.log2(run["N"]))
    if a.m_max <= m_cap:
        raise SystemExit(f"--m-max must exceed {m_cap}, the last N of the run")
    dest.mkdir(parents=True, exist_ok=True)
    log = pipeline.logger(dest / "log.txt")
    log(f"{a.dataset}: from the confirmatory run at N = 2^{m_cap} to at most 2^{a.m_max} (exploratory, beyond the protocol)")
    saved = pipeline.load_indices(d / "indices.npz")

    def check(prev):
        d_prev = history.compare_points(saved, prev)
        pipeline.write_json({"last N of the confirmatory run": run["N"],
                             "largest difference of its point estimates from the saved ones": d_prev},
                            dest / "continuation_check.json")
        if d_prev > TOL:
            raise SystemExit("the continuation does not start from the confirmatory run")
        log(f"the point estimates at N = 2^{m_cap} equal the saved ones (largest difference {d_prev:.1e})")
    h = history.history(model, inputs, integer, seed, dummy, m0=a.m0, m_max=a.m_max, m_record=m_cap + 1, R=a.R,
                        workers=a.workers, log=log, on_prev=check)
    h["steps"].to_csv(dest / "convergence_steps.csv", index=False)
    h["indices"].to_csv(dest / "convergence_history.csv", index=False)
    h["history"].to_csv(dest / "convergence.csv", index=False)
    pipeline.write_json({"N": h["N"], "converged": h["converged"],
                         "not converged": [f"{o} {f}" for (o, f), v in h["stats"].items() if not sa.converged(v)]},
                        dest / "run.json")
    log(f"{a.dataset} written (N = {h['N']}, converged: {h['converged']})")
