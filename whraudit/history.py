"""Convergence history of a run of the sequential design (protocol, Section 6).

Replay. The loop of sensitivity.sequential, step for step: the same Sobol'
points, model outputs, bootstrap counts, estimators and statistics, so that it
reproduces the run. It keeps what the run did not: at every N, each index
with its 95% percentile interval (report.index_table) and the four statistics
of Sarrazin et al. (2016) for every output and metric. Reporting only.

Beyond the cap (exploratory, not in the protocol). The same loop carried past
the cap of the protocol: the model is run on the points of the run first,
with only the point estimates at its last N (for the change criterion of the
next N), then N keeps doubling until every output and metric meets the
criteria or the new cap is reached.

Two changes of form, not of values, keep the memory within bounds at large
N: the outputs are kept in arrays allocated once for the largest N and
filled as N doubles, instead of being concatenated, and only the blocks A
and B of the design, the only ones that the given-data indices use, are
passed to the analysis. The model is called once per N on all the new runs,
as in sequential(): its decomposition outputs change in the last bits (about
1e-9) when the same runs are passed in other batches. The replay of a
confirmatory run checks that it reproduces the run (scripts 22 and 32).
"""
import time

import numpy as np
import pandas as pd

from . import report, sensitivity as sa


def history(model, inputs, integer, seed, dummy, m0=10, m_max=16, m_record=None, R=1000,
            boot_seed=20261215, workers=None, log=print, on_prev=None):
    """Run the sequential design from N = 2^m0, analysing every N from
    2^m_record on (default: from the start), until the criteria hold for every
    output and metric or N = 2^m_max.

    Returns a dict: steps (one row per N, output and metric: the four
    statistics and whether they are met), indices (one row per N, output,
    metric and input: index, 95% interval, influential), history (the largest
    statistics at each N, as sensitivity.sequential logs them), prev (the
    point estimates at N = 2^(m_record - 1) when m_record > m0), N, converged
    and the result at the last N (res, stats). on_prev, if given, is called
    with those point estimates as soon as they are known, so that a
    continuation can be checked before the long part of the run."""
    m_record = m0 if m_record is None else m_record
    k = len(inputs)
    design = sa.Design(k, seed)
    n_max = 2 ** m_max
    Y, done, prev, first_prev = None, 0, None, None
    steps, tables, hist = [], [], []
    res, stats, ok, N = None, {}, False, 0
    for m in range(m0, m_max + 1):
        t0 = time.time()
        N = 2 ** m
        base = design.base(m)
        new = design.blocks(base[done:])
        n_new = new[0].shape[0]
        raw = model(np.vstack(new))         # one call on all the new runs, as in sequential(): the model's
        del new                             # batches, and so its last bits, depend on how it is called
        if Y is None:
            Y = {o: np.empty((k + 2, n_max) + np.shape(v)[1:]) for o, v in raw.items()}
        for o, v in raw.items():
            Y[o][:, done:N] = np.asarray(v, float).reshape((k + 2, n_new) + np.shape(v)[1:])
        del raw
        done = N
        AB = [base[:, :k], base[:, k:]]
        Yn = {o: v[:, :N] for o, v in Y.items()}
        if m < m_record - 1:
            continue
        if m < m_record:                    # point estimates only, for the change criterion of the next N
            pt, _ = sa.analyse(AB, Yn, inputs, integer, R=0, boot_seed=boot_seed, workers=workers)
            prev = first_prev = {o: {f: pt[o][f][0] for f in sa.FAMILIES} for o in pt}
            log(f"N = {N:>6}: point estimates for the change criterion ({time.time() - t0:.0f} s)")
            if on_prev is not None:
                on_prev(prev)
            continue
        res, _ = sa.analyse(AB, Yn, inputs, integer, R, boot_seed, workers=workers)
        stats, degenerate = {}, []
        for o in Yn:
            if np.var(np.concatenate([Yn[o][0], Yn[o][1]])) == 0:
                degenerate.append(o)
                continue
            for f in sa.FAMILIES:
                point, reps = res[o][f]
                if np.isnan(point).all():
                    continue
                stats[(o, f)] = sa.convergence(point, reps, None if prev is None else prev[o][f])
        ok = bool(stats) and all(sa.converged(v) for v in stats.values())
        worst = {c: max(v[c] for v in stats.values()) for c in sa.CRITERIA} if stats else {}
        hist.append({"N": N, "runs": (k + 2) * N, "converged": ok, "degenerate": degenerate, **worst})
        steps += [{"N": N, "output": o, "metric": f, **v, "converged": sa.converged(v)} for (o, f), v in stats.items()]
        tables.append(report.index_table(res, inputs, dummy).assign(N=N))
        log(f"N = {N:>6}: {'converged' if ok else 'not converged'}; worst "
            + ", ".join(f"{c} {v:.3f}" for c, v in worst.items()) + f" ({time.time() - t0:.0f} s)")
        if ok:
            break
        prev = {o: {f: res[o][f][0] for f in sa.FAMILIES} for o in res}
    idx = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()
    if len(idx):
        idx = idx[["N"] + [c for c in idx.columns if c != "N"]]
    return {"steps": pd.DataFrame(steps), "indices": idx, "history": report.history_table(hist),
            "prev": first_prev, "N": N, "converged": ok, "res": res, "stats": stats}


def class_count_changed(sizes):
    """The sample sizes N whose statistics the exact class count can change:
    those at which the deposited code's floor of the floating-point cube root
    of 2N differs from the exact one (2N a perfect cube), and the next ones,
    whose change criterion compares with them."""
    out = set()
    for N in sizes:
        if int(np.floor((2 * N) ** (1 / 3))) != sa.class_count(2 * N):
            out |= {int(N), 2 * int(N)}
    return sorted(out)


def compare_history(logged, replayed, skip=()):
    """Largest absolute difference between the statistics a run logged
    (convergence.csv) and those of its replay, over every N and criterion,
    leaving out the sample sizes in skip; raises if the sample sizes differ."""
    if list(logged.N) != list(replayed.N):
        raise ValueError(f"sample sizes differ: {list(logged.N)} against {list(replayed.N)}")
    keep = ~logged.N.isin(list(skip)).to_numpy()
    logged, replayed = logged[keep].reset_index(drop=True), replayed[keep].reset_index(drop=True)
    d = 0.0
    for c in sa.CRITERIA:
        a, b = logged[c].to_numpy(float), replayed[c].to_numpy(float)
        both = ~(np.isnan(a) & np.isnan(b))
        if (np.isnan(a) != np.isnan(b)).any():
            raise ValueError(f"missing values differ for {c}")
        d = max(d, float(np.nanmax(np.abs(a[both] - b[both]))) if both.any() else 0.0)
    return d


def compare_indices(saved, res):
    """Largest absolute difference between saved indices (point estimates and
    bootstrap replicates, pipeline.load_indices) and a result of
    sensitivity.analyse."""
    d = 0.0
    for o, fams in saved.items():
        for f, (point, reps) in fams.items():
            p2, r2 = res[o][f]
            for a, b in ((point, p2), (reps, r2)):
                if (np.isnan(a) != np.isnan(b)).any():
                    raise ValueError(f"missing indices differ for {o} {f}")
                if a.size and (~np.isnan(a)).any():
                    d = max(d, float(np.nanmax(np.abs(a - b))))
    return d


def compare_points(saved, prev):
    """Largest absolute difference between saved point estimates and the
    point estimates a continuation starts from."""
    d = 0.0
    for o, fams in saved.items():
        for f, (point, _) in fams.items():
            if f not in sa.FAMILIES:
                continue
            a, b = point, prev[o][f]
            if (np.isnan(a) != np.isnan(b)).any():
                raise ValueError(f"missing indices differ for {o} {f}")
            if (~np.isnan(a)).any():
                d = max(d, float(np.nanmax(np.abs(a - b))))
    return d


def check_and_write(d, h, N, saved_indices, write_json, tol=1e-12):
    """Write the replay of a confirmatory run in its folder d, if it
    reproduces the run: the same last N, the same indices at the last N, and
    the same statistics at every N that the exact class count leaves alone
    (class_count_changed). Writes the steps and the indices at every N, the
    statistics at every N as the corrected code logs them (convergence.csv;
    the deposited code's log is kept as convergence_v1.0.csv) and
    replay_check.json, with the largest differences at the other N."""
    from pathlib import Path
    d = Path(d)
    kept = d / "convergence_v1.0.csv"
    logged = pd.read_csv(kept if kept.exists() else d / "convergence.csv")
    skip = class_count_changed(logged.N)
    d_hist = compare_history(logged, h["history"], skip)
    d_changed = compare_history(logged, h["history"], [n for n in logged.N if n not in skip])
    d_ind = compare_indices(saved_indices, h["res"])
    check = {"N": h["N"], "largest difference of the statistics at every N but those of the class count": d_hist,
             "sample sizes whose statistics the exact class count can change": skip,
             "largest difference of the statistics at those sample sizes": d_changed,
             "largest difference of the indices at the last N": d_ind}
    if h["N"] != N or d_hist > tol or d_ind > tol:
        raise SystemExit("the replay does not reproduce the run; nothing written")
    if not kept.exists():
        logged.to_csv(kept, index=False)
    h["steps"].to_csv(d / "convergence_steps.csv", index=False)
    h["indices"].to_csv(d / "convergence_history.csv", index=False)
    h["history"].to_csv(d / "convergence.csv", index=False)
    write_json(check, d / "replay_check.json")
    return check
