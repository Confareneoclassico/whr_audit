"""The confirmatory analysis, step by step (protocol, Sections 5-7).

Each step reads the outputs of the previous ones from the output folder and
writes its own there:

  calibration/   X2-X3 (tau), X6 (mode effects), X7 (offsets); RQ4
  experiment/    main experiment: indices, uncertainty tables, H4 and H5 inputs
  companion/     companion experiment, one folder per dataset
  hypotheses.*   decisions of H1-H5 as threshold curves

GFS wave 3 is read on the author's computer only, and the output folder of
any step that reads it stays there.
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import (calibration, companion, experiment, gallup, hypotheses, microdata, report,
               sensitivity, whr)

QUESTIONS = microdata.QUESTIONS
SEED_MAIN = 20261209
SEED_COMPANION = {"GFS": 20261210, "ESS": 20261211, "EVS/WVS": 20261212, "GFS waves 1-3": 20261213}
COMPANION = {
    "GFS": dict(questions=["ladder", "lifesat", "happy"], rounds=[3], ref_question="ladder", ref_round=3,
                n_modes=2, values=list(range(0, 11))),
    "ESS": dict(questions=["lifesat", "happy"], rounds=[9, 10, 11], ref_question="lifesat", ref_round=11,
                n_modes=2, values=list(range(0, 11))),
    "EVS/WVS": dict(questions=["lifesat"], rounds=[1], ref_question="lifesat", ref_round=1, n_modes=1,
                    values=list(range(1, 11))),
    # exploratory: waves 1 and 2 were seen before registration
    "GFS waves 1-3": dict(questions=["ladder", "lifesat", "happy"], rounds=[1, 2, 3], ref_question="ladder",
                          ref_round=3, n_modes=2, values=list(range(0, 11))),
}
ESS_CALIBRATION_SAMPLE = "ESS11e04_2"


# ------------------------------------------------------------------- helpers
def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return None if np.isnan(x) else float(x)
    if isinstance(x, float) and np.isnan(x):
        return None
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def write_json(obj, path):
    Path(path).write_text(json.dumps(_jsonable(obj), indent=1, ensure_ascii=False))


def logger(path):
    path = Path(path)

    def log(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(path, "a") as f:
            f.write(line + "\n")
    return log


def gallup_country_years():
    cw = whr.countries()
    t = gallup.mode_table(whr.RAW / "gallup" / "World_Poll_Dataset_Details_022026.pdf",
                          cache=whr.ROOT / "data" / "derived" / "gallup_modes_raw.csv")
    return gallup.country_years(t, cw)


def save_calibration(C, iso3, path):
    np.savez(path, iso3=np.asarray(iso3, dtype=str), tau=C.tau, mode_beta=C.mode_beta, mode_cov=C.mode_cov,
             offsets=C.offsets, offset_mean=C.offset_mean, offset_sd=C.offset_sd)


def load_calibration(path):
    z = np.load(path)
    if list(z["iso3"]) != list(whr.current().iso3):
        raise ValueError("the calibration's countries are not those of WHR 2026 in published order")
    return experiment.Calibration(tau=z["tau"], mode_beta=z["mode_beta"], mode_cov=z["mode_cov"],
                                  offsets=z["offsets"], offset_mean=z["offset_mean"], offset_sd=z["offset_sd"])


def save_indices(res, shifts, path):
    arrays = {}
    for o, fams in res.items():
        for f, (point, reps) in fams.items():
            arrays[f"{o}|{f}|point"], arrays[f"{o}|{f}|reps"] = point, reps
    np.savez_compressed(path, **arrays)


def load_indices(path):
    z = np.load(path)
    res = {}
    for key in z.files:
        o, f, part = key.split("|")
        res.setdefault(o, {}).setdefault(f, [None, None])[0 if part == "point" else 1] = z[key]
    return {o: {f: tuple(v) for f, v in fams.items()} for o, fams in res.items()}


def save_counts(reps, path):
    np.savez_compressed(path, **{f"{c}|counts": cnt for c, (cnt, n) in reps.items()},
                        **{f"{c}|n": n for c, (cnt, n) in reps.items()})


def load_counts(path):
    z = np.load(path)
    iso3 = sorted({k.split("|")[0] for k in z.files})
    return {c: (z[f"{c}|counts"], z[f"{c}|n"]) for c in iso3}


# --------------------------------------------------------------- calibration
def calibrate(out, gfs, ess, cy=None, panel=None, R=calibration.R_DESIGN):
    """Calibration of X2-X3, X6 and X7. gfs: standard frame of GFS waves 1-3;
    ess: standard frame of the ESS files (round 11 integrated file used)."""
    out = Path(out) / "calibration"
    out.mkdir(parents=True, exist_ok=True)
    log = logger(out / "log.txt")
    current = whr.current()
    values = np.arange(11)
    w3 = gfs[gfs["round"] == 3]
    log(f"GFS wave 3: {len(w3)} respondents, {w3.iso3.nunique()} countries; bootstrap of PSUs, {R} replicates")
    reps3 = calibration.country_replicates(w3, QUESTIONS, values, R, label="GFS wave 3")
    save_counts(reps3, out / "gfs_wave3_counts.npz")
    m3 = calibration.country_means(reps3, QUESTIONS, values)
    m3.to_csv(out / "gfs_wave3_means.csv", index=False)
    e11 = ess[ess["sample"] == ESS_CALIBRATION_SAMPLE]
    log(f"ESS round 11: {len(e11)} respondents, {e11.iso3.nunique()} countries")
    reps_e = calibration.country_replicates(e11, ["lifesat"], values, R, label="ESS round 11")
    me = calibration.country_means(reps_e, ["lifesat"], values)
    me.to_csv(out / "ess11_means.csv", index=False)
    high = current.iso3[current.income == "H"]
    gaps = {"GFS wave 3, all": calibration.gaps(m3, current, "ladder"),
            "GFS wave 3, high income": calibration.gaps(m3, current, "ladder", iso3=high),
            "ESS round 11": calibration.gaps(me, current, "lifesat")}
    tau_rows = []
    for name, g in gaps.items():
        g.to_csv(out / f"gaps_{name.replace(', ', '_').replace(' ', '_')}.csv", index=False)
        tau_rows.append(dict(calibration.design_error(g.d.to_numpy(), g.v.to_numpy(), 0.95), level_of_x2=name))
    cy = gallup_country_years() if cy is None else cy
    P, prep = calibration.mode_panel(cy, panel)
    beta, cov, fit = calibration.mode_effects(P)
    (out / "mode_model.txt").write_text(str(fit.summary(xname=["p_tel", "p_web"] + [
        f"d{i}" for i in range(len(fit.params) - 2)])))
    wm = calibration.gfs_wave_means(gfs, [1, 2, 3])
    wm.to_csv(out / "gfs_wave_means.csv", index=False)
    off, om, osd = calibration.question_offsets(wm, current)
    C = calibration.assemble(tau_rows, beta, cov, off, om, osd)
    save_calibration(C, current.iso3, out / "calibration.npz")
    pd.DataFrame({"iso3": current.iso3, "region": current.region, "offset": off, "draw_mean": om,
                  "draw_sd": osd}).to_csv(out / "offsets.csv", index=False)
    write_json({"tau": tau_rows, "mode": {"beta_tel": beta[0], "beta_web": beta[1], "cov": cov,
                                          "se": np.sqrt(np.diag(cov)), "panel": prep, "countries": P.iso3.nunique()},
                "offsets": {c: v for c, v in zip(current.iso3, off) if np.isfinite(v)}},
               out / "calibration.json")
    log("calibration written")
    return C


# ------------------------------------------------------------ main experiment
def partition_checks(res, inputs, integer, seed):
    """Given-data indices (point estimates) with M/2, M and 2M classes for the
    continuous inputs, M = floor((2N)^(1/3)) at the final N (protocol,
    Section 6: M/2 and 2M as checks)."""
    blocks = sensitivity.Design(len(inputs), seed).blocks(res["base"])
    M = sensitivity.class_count(2 * res["N"])
    rows = []
    for m in (max(M // 2, 1), M, 2 * M):
        r, _ = sensitivity.analyse(blocks, res["Y"], inputs, integer, R=0, M=m)
        for o, fams in r.items():
            for f in ("delta", "ot"):
                for (name, kind, _), v in zip(inputs, fams[f][0]):
                    if kind == "continuous":
                        rows.append({"output": o, "metric": f, "input": name, "M": m, "index": v})
    return pd.DataFrame(rows)


def _sa_outputs(out, res, inputs, dummy, level_labels=None, published=None, indicators=(), integer=None,
                seed=None):
    save_indices(res["indices"], res["shifts"], out / "indices.npz")
    if integer is not None:
        partition_checks(res, inputs, integer, seed).to_csv(out / "indices_M_checks.csv", index=False)
    report.index_table(res["indices"], inputs, dummy).to_csv(out / "indices.csv", index=False)
    by_output, by_metric = report.agreement(res["indices"], inputs)
    pd.concat(by_output, names=["output", "metric"]).to_csv(out / "agreement_by_output.csv")
    pd.concat(by_metric, names=["metric", "output"]).to_csv(out / "agreement_by_metric.csv")
    report.shifts_table(res["shifts"], inputs, level_labels).to_csv(out / "shifts.csv", index=False)
    report.history_table(res["history"]).to_csv(out / "convergence.csv", index=False)
    ua = report.ua_table(res["Y"], published, indicators)
    ua.to_csv(out / "uncertainty.csv", index=False)
    np.savez_compressed(out / "outputs_AB.npz", **{o: np.asarray(y)[:2] for o, y in res["Y"].items()})
    write_json({"N": res["N"], "converged": res["converged"],
                "not converged": [f"{o} {f}" for (o, f), v in res["stats"].items()
                                  if not sensitivity.converged(v)]}, out / "run.json")
    return ua


def experiment_run(out, workers=None, m0=10, m_max=16, R=1000, cal=None, cy=None):
    out = Path(out)
    C = load_calibration(out / "calibration" / "calibration.npz") if cal is None else cal
    d = out / "experiment"
    d.mkdir(parents=True, exist_ok=True)
    log = logger(d / "log.txt")
    S = experiment.build(C, cy)
    log(f"main experiment: k = {experiment.K}, N from 2^{m0} to 2^{m_max}, {R} bootstrap replicates")
    res = sensitivity.sequential(lambda X: experiment.run(S, X), experiment.INPUTS, experiment.INTEGER,
                                 SEED_MAIN, m0, m_max, R, workers=workers, log=log)
    pub = experiment.published_outputs(S)
    _sa_outputs(d, res, experiment.INPUTS, "X14 dummy", experiment.LEVEL_LABELS, pub, indicators=("Y2", "Y9"),
                integer=experiment.INTEGER, seed=SEED_MAIN)
    design = sensitivity.Design(experiment.K, SEED_MAIN)
    blocks = design.blocks(res["base"])
    ranks = experiment.all_ranks(S, np.vstack(blocks[:2]))
    report.rank_table(ranks, S.iso3, S.names).to_csv(d / "ranks.csv", index=False)
    log(f"main experiment written (N = {res['N']}, converged: {res['converged']})")
    return res



def huber_check(out, cal=None, cy=None, maxiter_complete=5000):
    """Huber fits of X11 that reach the iteration limit of experiment.huber
    (50 iterations) before meeting its tolerance, over every run of the
    design at the run's N (all k + 2 blocks), and what completing them (up to
    maxiter_complete iterations) would change in the outputs. The protocol
    (Section 8) asks for non-convergence to be reported; nothing in the run
    changes. Writes experiment/huber_check.json."""
    out = Path(out)
    d = out / "experiment"
    C = load_calibration(out / "calibration" / "calibration.npz") if cal is None else cal
    S = experiment.build(C, cy)
    N = int(json.loads((d / "run.json").read_text())["N"])
    design = sensitivity.Design(experiment.K, SEED_MAIN)
    blocks = design.blocks(design.base(int(np.log2(N))))
    original = experiment.huber
    st = {"fits": 0, "stopped": 0}

    def counting(A, Y, c=1.345, maxiter=50, tol=1e-8):
        b, b1 = original(A, Y, c, maxiter, tol), original(A, Y, c, maxiter + 1, tol)
        st["fits"] += len(Y)
        st["stopped"] += int((np.abs(b1 - b).max(axis=1) >= tol).sum())
        return b

    def complete(A, Y, c=1.345, maxiter=50, tol=1e-8):
        return original(A, Y, c, maxiter_complete, tol)
    change = {o: {"largest change": 0.0, "runs changed": 0} for o in experiment.OUTPUTS}
    try:
        for X in blocks:
            experiment.huber = counting
            a = experiment.run(S, X)
            experiment.huber = complete
            b = experiment.run(S, X)
            for o in experiment.OUTPUTS:
                dd = np.abs(np.asarray(a[o], float) - np.asarray(b[o], float))
                dd = dd.max(axis=1) if dd.ndim == 2 else dd
                change[o]["largest change"] = max(change[o]["largest change"], float(dd.max()))
                change[o]["runs changed"] += int((dd > 1e-9).sum())
    finally:
        experiment.huber = original
    res = {"N": N, "runs": len(blocks) * N, "huber fits": st["fits"], "stopped at the limit": st["stopped"],
           "iterations to complete": maxiter_complete, "outputs": change}
    write_json(res, d / "huber_check.json")
    return res


# -------------------------------------------------------------- companion
def companion_run(name, frame, out, workers=None, m0=10, m_max=16, R=1000):
    spec = COMPANION[name]
    d = Path(out) / "companion" / name.replace("/", "_").replace(" ", "_")
    d.mkdir(parents=True, exist_ok=True)
    log = logger(d / "log.txt")
    C = companion.build(frame, whr.current(), dataset=name, **spec)
    write_json({"countries": C.iso3, "report": C.report, "inputs": C.inputs}, d / "setup.json")
    log(f"companion {name}: {len(C.iso3)} countries, rounds {C.rounds}, questions {C.questions}")
    res = sensitivity.sequential(lambda X: companion.run(C, X), C.inputs, companion.INTEGER,
                                 SEED_COMPANION[name], m0, m_max, R, workers=workers, log=log)
    _sa_outputs(d, res, C.inputs, "C7 dummy", indicators=("YC3",), integer=companion.INTEGER,
                seed=SEED_COMPANION[name])
    yc2 = np.asarray(res["Y"]["YC2"])[:2].reshape(-1, len(C.iso3))
    report.rank_table(yc2, C.iso3).assign(whr_rank=C.whr_rank).to_csv(d / "ranks.csv", index=False)
    log(f"companion {name} written (N = {res['N']}, converged: {res['converged']})")
    return res


# ------------------------------------------------------------ hypotheses
def hypotheses_run(out):
    out = Path(out)
    values = np.arange(11.0)
    reps = load_counts(out / "calibration" / "gfs_wave3_counts.npz")
    g = pd.read_csv(out / "calibration" / "gaps_GFS_wave_3_all.csv")
    res = {"H1": hypotheses.h1(reps, QUESTIONS.index("ladder"), QUESTIONS.index("lifesat"), values),
           "H2": hypotheses.h2(reps, QUESTIONS.index("ladder"), values),
           "H3": hypotheses.h3(g.d.to_numpy(), g.v.to_numpy())}
    Y = np.load(out / "experiment" / "outputs_AB.npz")
    res["H4"] = hypotheses.h4(Y["Y2"][0], Y["Y2"][1])
    ind = load_indices(out / "experiment" / "indices.npz")
    res["H5"] = hypotheses.h5(*ind["Y1"]["ST"])
    write_json(res, out / "hypotheses.json")
    rows = []
    for h, r in res.items():
        for t, holds in r["holds"].items():
            rows.append({"hypothesis": h, "threshold": "" if t is None else t, "holds": holds})
    curves = pd.DataFrame(rows)
    curves.to_csv(out / "hypotheses.csv", index=False)
    (out / "hypotheses.tex").write_text(report.latex(
        curves, "Decisions of the five hypotheses at every threshold of their grids "
                "(family-wise level 5\\%, intervals at 99\\%).", "tab:hypotheses"))
    return res
