"""Debugging pass of 19 December 2026: the sensitivity indices of the main
experiment rechecked with code written apart from whraudit.sensitivity.

Given-data indices. delta and the optimal-transport index, with its location,
scale and shape parts, and the class-mean shifts, recomputed from the saved
outputs of matrices A and B (outputs_AB.npz) and the Sobol' points rebuilt
with scipy and the run's seed, from the definitions of the protocol
(Section 6) and of the module docstring of whraudit.sensitivity: one class per
level of a categorical input and M = floor((2N)^(1/3)) classes of equal
probability for a continuous one; probability mass functions for integer
outputs and, for the others, Gaussian kernel densities of the binned sample on
a 256-bin grid with Scott's rule, max(sd, range/100) n^(-1/5), for the whole
sample and for each class; the exact Wasserstein-2 distance between empirical
distributions; for a vector output, the components weighted by their
variances (the shifts: averaged over the components). The point estimates
must agree with indices.csv and shifts.csv to rounding error. The same code
also measures what the class count does at the sample sizes where 2N is a
perfect cube (N = 2^11, 2^14, 2^17).

Variance-based indices. First-order and total-order indices from SALib's own
sampler (SALib.sample.sobol) and estimators (SALib.analyze.sobol.first_order
and total_order) on a new design of 2^m base points with another seed,
evaluated with whraudit.experiment.run, aggregated over the components of a
vector output as in Gamboa et al. (2014), with bootstrap standard errors. Each
is compared with the confirmatory estimate at 2^16 by z = difference /
sqrt(se_new^2 + se_confirmatory^2).

    python3 -I debug/indices_check.py --out <output folder> [--calibration <calibration.npz> --m 12] [--save <folder>]
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
import pandas as pd

FAMILIES_GD = ["delta", "ot", "loc", "scale", "shape"]


def cube_root_floor(n):
    """The largest integer m with m^3 <= n, without floating-point error."""
    m = round(n ** (1 / 3))
    while m ** 3 > n:
        m -= 1
    while (m + 1) ** 3 <= n:
        m += 1
    return m


# ------------------------------------------------------------- given data
def w2_squared(a, b):
    """Exact squared Wasserstein-2 distance between the empirical distributions
    of the samples a and b: the integral over (0, 1) of the squared difference
    of their quantile functions, which are constant between the points k/n."""
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    t = np.union1d(np.arange(1, len(a) + 1) / len(a), np.arange(1, len(b) + 1) / len(b))
    t0 = np.concatenate([[0.0], t[:-1]])
    mid = (t0 + t) / 2
    qa = a[np.minimum((mid * len(a)).astype(np.int64), len(a) - 1)]
    qb = b[np.minimum((mid * len(b)).astype(np.int64), len(b) - 1)]
    return float(np.sum((t - t0) * (qa - qb) ** 2))


def _kde_on_grid(y, edges, h):
    """Density on the bins of edges of the sample y: its mass in each bin
    spread over the bins by a Gaussian of bandwidth h, mass kept."""
    centres = (edges[:-1] + edges[1:]) / 2
    mass = np.histogram(y, bins=edges)[0] / len(y)
    k = np.exp(-0.5 * ((centres[:, None] - centres[None, :]) / h) ** 2)
    k /= k.sum(axis=1, keepdims=True)
    return (mass @ k) / (edges[1] - edges[0])


def given_data(y, cls, integer, grid=256):
    """delta, OT and its parts of one scalar output for one partition, and the
    class means minus the overall mean (by class label 0, 1, ...)."""
    y = np.asarray(y, float)
    n, var, mu, sd = len(y), y.var(), y.mean(), y.std()
    classes = np.arange(int(cls.max()) + 1)
    out = {f: 0.0 for f in FAMILIES_GD}
    shifts = np.full(len(classes), np.nan)
    span = (y.max() - y.min()) or 1.0
    if integer:
        vals, code = np.unique(y, return_inverse=True)
        p_all = np.bincount(code, minlength=len(vals)) / n
    else:
        h0 = max(sd, span / 100) * n ** -0.2
        edges = np.linspace(y.min() - 4 * h0, y.max() + 4 * h0, grid + 1)
        f_all = _kde_on_grid(y, edges, h0)
    for c in classes:
        sel = cls == c
        if not sel.any():
            continue
        yc = y[sel]
        pc = len(yc) / n
        shifts[c] = yc.mean() - mu
        if integer:
            l1 = np.abs(np.bincount(code[sel], minlength=len(vals)) / len(yc) - p_all).sum()
        else:
            hc = max(yc.std() if len(yc) > 1 else 0.0, span / 100) * max(len(yc), 2) ** -0.2
            l1 = np.abs(_kde_on_grid(yc, edges, hc) - f_all).sum() * (edges[1] - edges[0])
        out["delta"] += 0.5 * pc * l1
        if var > 0:
            out["ot"] += pc * w2_squared(yc, y) / (2 * var)
            out["loc"] += pc * (yc.mean() - mu) ** 2 / (2 * var)
            out["scale"] += pc * (yc.std() - sd) ** 2 / (2 * var)
    out["shape"] = out["ot"] - out["loc"] - out["scale"]
    return out, shifts


def recompute(U, Y, inputs, integer, M):
    """Given-data indices and shifts of every output for every input other than
    the seeds. U: (2N, k) points of A then B; Y: dict output -> (2N,) or (2N, d)."""
    ind, sh = {}, {}
    for i, (name, kind, levels) in enumerate(inputs):
        if kind == "seed":
            continue
        n_cls = levels if kind == "categorical" else M
        cls = np.minimum((U[:, i] * n_cls).astype(np.int64), n_cls - 1)
        for o, y in Y.items():
            y = np.asarray(y, float)
            comps = [y[:, j] for j in range(y.shape[1])] if y.ndim == 2 else [y]
            acc = {f: 0.0 for f in FAMILIES_GD}
            vs, shs = 0.0, []
            for yj in comps:
                r, s = given_data(yj, cls, integer[o])
                for f in FAMILIES_GD:
                    acc[f] += yj.var() * r[f]
                vs += yj.var()
                shs.append(s)
            for f in FAMILIES_GD:
                ind[(o, name, f)] = acc[f] / vs if vs > 0 else np.nan
            sh[(o, name)] = np.mean(shs, axis=0)
    return ind, sh


def _confirmatory_points(out, n=None):
    """The points of A then B of the confirmatory design (the first n base
    points, all if None) and the outputs on them."""
    from scipy.stats import qmc

    from whraudit import experiment as ex
    from whraudit import pipeline
    E = Path(out) / "experiment"
    N = int(json.loads((E / "run.json").read_text())["N"])
    k = len(ex.INPUTS)
    base = qmc.Sobol(d=2 * k, scramble=True, seed=pipeline.SEED_MAIN).random_base2(int(np.log2(N)))
    n = N if n is None else n
    Z = np.load(E / "outputs_AB.npz")
    U = np.vstack([base[:n, :k], base[:n, k:]])
    Y = {o: np.concatenate([np.asarray(Z[o][0][:n], float), np.asarray(Z[o][1][:n], float)]) for o in ex.OUTPUTS}
    return U, Y, N


def given_data_check(out):
    """Recomputed point estimates against indices.csv and shifts.csv."""
    from whraudit import experiment as ex
    E = Path(out) / "experiment"
    U, Y, N = _confirmatory_points(out)
    M = cube_root_floor(2 * N)
    ind, sh = recompute(U, Y, ex.INPUTS, ex.INTEGER, M)
    saved = pd.read_csv(E / "indices.csv").set_index(["output", "input", "metric"])["index"]
    rows = [{"output": o, "input": n, "metric": f, "recomputed": v, "saved": saved.get((o, n, f), np.nan)}
            for (o, n, f), v in ind.items()]
    t = pd.DataFrame(rows)
    t["diff"] = (t.recomputed - t.saved).abs()
    shifts = pd.read_csv(E / "shifts.csv")
    srows = []
    for (o, n), v in sh.items():
        s = shifts[(shifts.output == o) & (shifts.input == n)]["shift"].to_numpy()
        srows.append({"output": o, "input": n, "classes": len(v), "saved classes": len(s),
                      "diff": float(np.nanmax(np.abs(v - s))) if len(s) == len(v) else np.inf})
    return t, pd.DataFrame(srows), M


def class_count_effect(out, ms=(11, 14)):
    """The given-data indices at N = 2^m computed with the class count of the
    code, floor of the floating-point cube root, and of the protocol, the exact
    floor((2N)^(1/3)), from the first 2^m base points of the confirmatory run."""
    from whraudit import experiment as ex
    rows = []
    for m in ms:
        U, Y, _ = _confirmatory_points(out, 2 ** m)
        M_code = int(np.floor((2 * 2 ** m) ** (1 / 3)))
        M_exact = cube_root_floor(2 * 2 ** m)
        if M_code == M_exact:
            continue
        a, _ = recompute(U, Y, ex.INPUTS, ex.INTEGER, M_code)
        b, _ = recompute(U, Y, ex.INPUTS, ex.INTEGER, M_exact)
        for key in a:
            o, n, f = key
            if ex.INPUTS[[x[0] for x in ex.INPUTS].index(n)][1] != "continuous":
                continue               # categorical inputs do not depend on M
            rows.append({"N": 2 ** m, "M code": M_code, "M protocol": M_exact, "output": o, "input": n,
                         "metric": f, "code": a[key], "protocol": b[key], "diff": b[key] - a[key]})
    return pd.DataFrame(rows)


# --------------------------------------------------------- variance-based
def variance_check(out, calibration, m=12, seed=20261219, R=500):
    from SALib.analyze.sobol import first_order, total_order
    from SALib.sample import sobol as salib_sobol

    from whraudit import experiment as ex
    from whraudit import pipeline
    names = [n for n, _, _ in ex.INPUTS]
    k, N = len(names), 2 ** m
    problem = {"num_vars": k, "names": names, "bounds": [[0.0, 1.0]] * k}
    X = salib_sobol.sample(problem, N, calc_second_order=False, scramble=True, seed=seed)
    S = ex.build(pipeline.load_calibration(calibration))
    Y = ex.run(S, X)
    conf = pipeline.load_indices(Path(out) / "experiment" / "indices.npz")
    rng = np.random.default_rng(seed)
    boot = [rng.integers(0, N, N) for _ in range(R)]
    rows = []
    for o in ex.OUTPUTS:
        y = np.asarray(Y[o], float).reshape(N, k + 2, -1)
        A, AB, B = y[:, 0], y[:, 1:k + 1], y[:, k + 1]

        def agg(idx, A=A, AB=AB, B=B):
            var = np.var(np.r_[A[idx], B[idx]], axis=0)
            if var.sum() <= 0:
                return np.full(k, np.nan), np.full(k, np.nan)
            s1 = np.array([first_order(A[idx], AB[idx, i], B[idx]) @ var for i in range(k)]) / var.sum()
            st = np.array([total_order(A[idx], AB[idx, i], B[idx]) @ var for i in range(k)]) / var.sum()
            return s1, st
        point = agg(np.arange(N))
        reps = [agg(b) for b in boot]
        for f, j in [("S1", 0), ("ST", 1)]:
            se_new = np.std([r[j] for r in reps], axis=0, ddof=1)
            c_point, c_reps = conf[o][f]
            se_conf = np.std(c_reps, axis=0, ddof=1)
            for i, n in enumerate(names):
                rows.append({"output": o, "input": n.split()[0], "metric": f, "new design": point[j][i],
                             "se new": se_new[i], "confirmatory": c_point[i], "se confirmatory": se_conf[i]})
    t = pd.DataFrame(rows)
    t["z"] = (t["new design"] - t.confirmatory) / np.sqrt(t["se new"] ** 2 + t["se confirmatory"] ** 2)
    return t


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--calibration", type=Path)
    p.add_argument("--m", type=int, default=12)
    p.add_argument("--save", type=Path, help="folder for the tables of the comparison")
    a = p.parse_args()
    if a.save:
        a.save.mkdir(parents=True, exist_ok=True)
    g, s, M = given_data_check(a.out)
    print(f"given data, M = {M}: largest difference {g['diff'].max():.2e} over {len(g)} indices; "
          f"shifts: largest difference {s['diff'].max():.2e} over {len(s)} output-input pairs")
    c = class_count_effect(a.out)
    if len(c):
        print("class count at N = 2^11 and 2^14 (code against protocol), largest |difference| by metric:")
        print(c.groupby(["N", "M code", "M protocol", "metric"])["diff"].apply(lambda d: d.abs().max()).to_string())
    if a.save:
        g.to_csv(a.save / "given_data_check.csv", index=False)
        s.to_csv(a.save / "shifts_check.csv", index=False)
        c.to_csv(a.save / "class_count_effect.csv", index=False)
    if a.calibration:
        v = variance_check(a.out, a.calibration, a.m)
        print(f"variance-based at N = 2^{a.m}: largest |z| {v.z.abs().max():.2f} over {len(v)} indices; "
              f"|z| > 3 for {int((v.z.abs() > 3).sum())}")
        print(v.reindex(v.z.abs().sort_values(ascending=False).index).head(8).to_string(index=False))
        if a.save:
            v.to_csv(a.save / "variance_check.csv", index=False)
