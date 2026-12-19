"""A second implementation of the main experiment, written for the debugging
pass of 19 December 2026 from the protocol (Section 5.1 and Table 2) and the
clarifications of DEVIATIONS.md, to check whraudit.experiment run by run.

It reads the raw files itself (data/raw, data/derived, data/external) and the
calibration of the inputs (the calibration.npz that scripts/10_calibration.py
writes), and it does not use whraudit except for the encoding of the inputs
and the counter-based normal draws (experiment.level, seed, normals and the
stream numbers), which the two implementations must share to be compared run
by run. Everything else is written anew: the windows of X8 and their mode
shares, the scores of Eq. (1), the ranking, the anchors, the coefficients
(OLS with numpy, Huber with statsmodels), the three notions of importance and
the outputs Y1-Y10.

    python3 -I debug/second_model.py --calibration <calibration.npz> [--points 2000] [--seed 1]

prints the largest absolute difference of every output between the two
implementations, overall and by level of X11 and X12, and exits with status 1
if any difference exceeds the tolerance (1e-9; 1e-6 for the runs with the
Huber estimator, whose iterations stop at a tolerance).
"""
import argparse
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))                    # python3 -I leaves the repository out

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from whraudit.experiment import (S_GMODE, S_GREGION, S_MODEBETA, S_OFFSET, S_SAMPLING,  # noqa: E402
                                 S_Z, level, normals, seed)

FACTORS = ["gdp", "ss", "hle", "free", "gen", "corr"]
# WHR 2026 Statistical Appendix, Table 20 (shares of the average country's explained excess over Dystopia)
TABLE20 = np.array([0.34, 0.27, 0.14, 0.20, 0.02, 0.03])
Z = stats.norm.ppf(0.975)        # the whiskers are 95% intervals (the protocol rounds the quantile to 1.96)


# ------------------------------------------------------------------- the data
def crosswalk():
    cw = pd.read_csv(ROOT / "data" / "external" / "countries.csv", keep_default_na=False)
    whr_names, gallup_names = {}, {}
    for r in cw.itertuples():
        for n in r.whr_names.split(";"):
            if n:
                whr_names[n] = r.iso3
        for n in str(r.gallup_names).split(";"):
            if n:
                gallup_names[n] = r.iso3
    return cw.set_index("iso3"), whr_names, gallup_names


def whr_data():
    """The 2023-2025 window of the 147 countries in published order, the
    2020-2022 window of the WHR 2023 edition, and the factors recovered from
    the published contributions."""
    cw, whr_names, _ = crosswalk()
    raw = pd.read_excel(ROOT / "data" / "raw" / "whr" / "WHR26_Data_Figure_2.1.xlsx")
    col = {"Year": "year", "Rank": "rank", "Country name": "country", "Life evaluation (3-year average)": "ladder",
           "Lower whisker": "lo", "Upper whisker": "hi", "Dystopia + residual": "dyst_res",
           "Explained by: Log GDP per capita": "e_gdp", "Explained by: Social support": "e_ss",
           "Explained by: Healthy life expectancy": "e_hle", "Explained by: Freedom to make life choices": "e_free",
           "Explained by: Generosity": "e_gen", "Explained by: Perceptions of corruption": "e_corr"}
    raw = raw.rename(columns=col)
    raw["iso3"] = raw.country.map(whr_names)
    assert raw.iso3.notna().all()
    raw["se"] = (raw.hi - raw.lo) / (2 * Z)
    now = raw[raw.year == 2025].sort_values("rank").reset_index(drop=True)
    prev = raw[raw.year == 2022].set_index("iso3")
    coef = pd.read_csv(ROOT / "data" / "external" / "whr_team_table21_col1.csv", comment="#").set_index("variable")
    rows = ["log_gdp_per_head", "social_support", "healthy_life_expectancy", "freedom", "generosity", "corruption"]
    betas = coef.loc[rows, ["published", "drop_ven_2015_2025", "drop_ven", "ven_gdp_replaced"]].astype(float).to_numpy().T
    E = now[["e_" + f for f in FACTORS]].to_numpy(dtype=float)
    imputed = pd.read_csv(ROOT / "data" / "external" / "whr_team_imputed_2026.csv", comment="#")
    imp = set(imputed.isocode.replace({"KSV": "XKX"}))
    return {"iso3": now.iso3.to_numpy(), "m3": now.ladder.to_numpy(float), "s3": now.se.to_numpy(float),
            "mp": now.iso3.map(prev.ladder).to_numpy(float), "sp": now.iso3.map(prev.se).to_numpy(float),
            "region": now.iso3.map(cw.region).to_numpy(), "x": E / betas[0],          # factors up to a constant
            "decomposed": ~np.isnan(E).any(axis=1), "imputed": now.iso3.isin(imp).to_numpy(), "betas": betas}


def gallup_windows(iso3):
    """Interviews and the interview-weighted shares of each mode over the years
    of a window, from the parsed Country Data Set Details; the dominant mode is
    the known mode with the most interviews (first of f2f, tel, web on ties)."""
    _, _, names = crosswalk()
    g = pd.read_csv(ROOT / "data" / "derived" / "gallup_modes_raw.csv")
    g["iso3"] = g.gallup_country.str.replace(r"\s*\((Qtr \d|\d+(\.\d+)?)\)\s*$", "", regex=True).str.strip().map(names)
    assert g.iso3.notna().all()

    def window(years):
        w = g[g.year.isin(years)].groupby("iso3")[["total", "f2f", "tel", "web"]].sum().reindex(iso3)
        known = w[["f2f", "tel", "web"]].sum(axis=1)
        dom = np.argmax(w[["f2f", "tel", "web"]].to_numpy(), axis=1)
        return {"n": w.total.to_numpy(float), "tel": (w.tel / known).to_numpy(float),
                "web": (w.web / known).to_numpy(float), "dom": dom}
    return window(range(2023, 2026)), window(range(2020, 2023)), window(range(2020, 2026))


class Data:
    def __init__(self, calibration):
        d = whr_data()
        self.__dict__.update(d)
        now, prev, six = gallup_windows(d["iso3"])
        has = ~np.isnan(d["mp"])
        # the four windows of X8: weight on the 2020-2022 mean; a country without it keeps 2023-2025
        wprev = [0.0, 0.5, 1 / 3, prev["n"] / (now["n"] + prev["n"])]
        self.m, self.s, self.tel, self.web, self.group = [], [], [], [], []
        for k, w in enumerate(wprev):
            w = np.where(has, w, 0.0)
            self.m.append((1 - w) * d["m3"] + w * np.where(has, d["mp"], 0.0))
            self.s.append(np.sqrt(((1 - w) * d["s3"]) ** 2 + (w * np.where(has, d["sp"], 0.0)) ** 2))
            for key, out in [("tel", self.tel), ("web", self.web), ("dom", self.group)]:
                out.append(now[key] if k == 0 else np.where(has, six[key], now[key]))
        self.m, self.s, self.tel, self.web, self.group = map(np.array, (self.m, self.s, self.tel, self.web, self.group))
        regions = sorted(set(d["region"]))
        self.reg = np.array([regions.index(r) for r in d["region"]])
        self.nreg = len(regions)
        z = np.load(calibration)
        assert list(z["iso3"]) == list(d["iso3"]), "the calibration's countries are not those of WHR 2026"
        self.cal = {k: z[k] for k in z.files}
        self.fin = int(np.flatnonzero(d["iso3"] == "FIN")[0])
        self.ven = int(np.flatnonzero(d["iso3"] == "VEN")[0])
        # Venezuela's log GDP per head under X10: IMF (PPP 2021 carried forward with growth and population,
        # mean of the logs over 2023-2025) and the WHR team's $4,100; published 4.49 (Statistical Appendix)
        ser = {}
        for code in ["PPPPC", "NGDP_RPCH", "LP"]:
            j = json.load(open(ROOT / "data" / "raw" / "imf" / f"{code}_VEN.json"))
            ser[code] = {int(y): float(v) for y, v in j["values"][code]["VEN"].items()}
        gdp = ser["PPPPC"][2021] * ser["LP"][2021]
        logs = []
        for y in range(2022, 2026):
            gdp *= 1 + ser["NGDP_RPCH"][y] / 100
            if y >= 2023:
                logs.append(math.log(gdp / ser["LP"][y]))
        self.ven_log = {"imf": float(np.mean(logs)), "team": math.log(4100.0), "published": 4.49}


# ------------------------------------------------------------------ the model
def scores(D, X):
    """Eq. (1) for the runs X (n, 14): m + eps + u - delta + q."""
    n = D.m.shape[1]
    x8 = level(X[:, 7], 4)
    m, s = D.m[x8], D.s[x8]
    s1, s5 = seed(X[:, 0]), seed(X[:, 4])
    eps = s * normals(s1, S_SAMPLING, n)
    tau_iv = D.cal["tau"][level(X[:, 1], 3)]
    tau = tau_iv[:, 0] + X[:, 2] * (tau_iv[:, 1] - tau_iv[:, 0])
    x4 = level(X[:, 3], 3)
    z = normals(s5, S_Z, n)
    gm = normals(s5, S_GMODE, 3)
    gr = normals(s5, S_GREGION, D.nreg)
    out = np.empty((len(X), n))
    for r in range(len(X)):
        if x4[r] == 0:
            u = tau[r] * z[r]
        else:
            g = gm[r][D.group[x8[r]]] if x4[r] == 1 else gr[r][D.reg]
            u = tau[r] * (math.sqrt(0.5) * g + math.sqrt(0.5) * z[r])
        out[r] = m[r] + eps[r] + u
    # mode adjustment (X6): the effects drawn from their sampling distribution, subtracted when adjusting
    L = np.linalg.cholesky(D.cal["mode_cov"])
    b = D.cal["mode_beta"][None, :] + normals(s5, S_MODEBETA, 2) @ L.T
    adj = level(X[:, 5], 2) == 1
    out -= np.where(adj[:, None], b[:, :1] * D.tel[x8] + b[:, 1:] * D.web[x8], 0.0)
    # question offset (X7): GFS countries their own, the others a draw from their region's distribution
    q = np.where(np.isnan(D.cal["offsets"]), D.cal["offset_mean"] + D.cal["offset_sd"] * normals(s5, S_OFFSET, n),
                 D.cal["offsets"])
    out += np.where((level(X[:, 6], 2) == 1)[:, None], q, 0.0)
    return out


def ranking(D, sc):
    n = sc.shape[1]
    Y = {k: np.empty(len(sc)) for k in ["Y1", "Y2", "Y3", "Y4"]}
    Y["Y5"] = np.empty((len(sc), 10))
    published_rank = np.arange(1, n + 1)
    for r in range(len(sc)):
        rank = stats.rankdata(-sc[r], method="ordinal")
        Y["Y1"][r] = rank[D.fin]
        Y["Y2"][r] = float(rank[D.fin] == 1)
        Y["Y3"][r] = stats.kendalltau(sc[r], -published_rank).statistic
        Y["Y5"][r] = rank[:10]
        Y["Y4"][r] = float(np.sum(rank[:10] > 10))
    return Y


def _ols(y, X):
    A = np.column_stack([np.ones(len(y)), X])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef


def _r2(y, X):
    if X.shape[1] == 0:
        return 0.0
    res = y - np.column_stack([np.ones(len(y)), X]) @ _ols(y, X)
    return 1.0 - res @ res / np.sum((y - y.mean()) ** 2)


def _shapley(v, d=6):
    phi = np.zeros(d)
    for k in range(d):
        others = [j for j in range(d) if j != k]
        for size in range(d):
            w = math.factorial(size) * math.factorial(d - size - 1) / math.factorial(d)
            for S in itertools.combinations(others, size):
                phi[k] += w * (v(tuple(sorted(S + (k,)))) - v(S))
    return phi


def decomposition(D, sc, X):
    import statsmodels.api as sm
    Y = {k: np.empty(len(sc)) for k in ["Y6", "Y7", "Y8", "Y9", "Y10"]}
    worse_high = np.array([f == "corr" for f in FACTORS])
    for r in range(len(sc)):
        x9, x10, x11, x12, x13 = (level(X[r, 8], 4), level(X[r, 9], 4), level(X[r, 10], 6), level(X[r, 11], 3),
                                  level(X[r, 12], 2))
        x = D.x.copy()
        if x10 in (1, 2):
            x[D.ven, 0] += D.ven_log["imf" if x10 == 1 else "team"] - D.ven_log["published"]
        dec = D.decomposed.copy()
        if x13 == 1:
            dec &= ~D.imputed
        if x10 == 3:
            dec[D.ven] = False
        xd, yd = x[dec], sc[r][dec]
        if x11 == 0:
            beta = D.betas[0]
        elif x11 == 1:
            beta = _ols(yd, xd)[1:]
        elif x11 == 2:
            fit = sm.RLM(yd, sm.add_constant(xd), M=sm.robust.norms.HuberT(t=1.345)).fit(maxiter=50, tol=1e-8)
            beta = fit.params[1:]
        else:
            beta = D.betas[x11 - 2]
        # anchors from the worse end of each factor over the decomposed countries
        a = np.empty(6)
        for k in range(6):
            col = xd[:, k]
            if x9 == 0:
                a[k] = col.max() if worse_high[k] else col.min()
            elif x9 == 1:
                a[k] = np.percentile(col, 95 if worse_high[k] else 5)
            elif x9 == 2:
                a[k] = np.median(col)
            else:
                a[k] = col.mean()
        C = beta * (x - a)
        Y["Y10"][r] = np.mean(sc[r][dec] - C[dec].sum(axis=1))
        if x12 == 0:
            imp = np.abs(C[dec]).mean(axis=0)
        elif x12 == 1:
            Sig = np.cov(xd, rowvar=False)

            def v(S, Sig=Sig, beta=beta):
                if not S:
                    return 0.0
                S = list(S)
                c = Sig[:, S] @ np.linalg.solve(Sig[np.ix_(S, S)], Sig[S, :])
                return float(beta @ c @ beta)
            imp = _shapley(v)
        else:
            cache = {}

            def v(S, xd=xd, yd=yd, cache=cache):
                if S not in cache:
                    cache[S] = _r2(yd, xd[:, list(S)])
                return cache[S]
            imp = _shapley(v)
        share = imp / imp.sum()
        Y["Y6"][r] = share[0]
        Y["Y9"][r] = float(np.argmax(share) == 0)
        Y["Y8"][r] = sum(1 for i, j in itertools.combinations(range(6), 2)
                         if np.sign(share[i] - share[j]) != np.sign(TABLE20[i] - TABLE20[j]))
        top = [c for c in range(20) if dec[c]]
        Y["Y7"][r] = float(sum(int(np.argmax(C[c]) == 0) for c in top))
    return Y


def run(D, X):
    sc = scores(D, X)
    Y = ranking(D, sc)
    Y.update(decomposition(D, sc, X))
    return Y, sc


# ------------------------------------------------------------- the comparison
def compare(calibration, points=2000, seed_=1, matrix=None):
    from whraudit import experiment as ex, pipeline
    D = Data(calibration)
    if matrix is not None:
        X = np.load(matrix)[:points]
    else:
        X = np.random.default_rng(seed_).random((points, 14))
    S = ex.build(pipeline.load_calibration(calibration))
    ref = ex.run(S, X)
    mine, sc = run(D, X)
    ref_sc = ex.scores(S, X)
    x11, x12 = level(X[:, 10], 6), level(X[:, 11], 3)
    report = {"scores": float(np.max(np.abs(sc - ref_sc)))}
    bad = []
    for k in ["Y1", "Y2", "Y3", "Y4", "Y5", "Y6", "Y7", "Y8", "Y9", "Y10"]:
        diff = np.abs(np.asarray(mine[k], float) - np.asarray(ref[k], float))
        diff = diff.max(axis=1) if diff.ndim == 2 else diff
        tol = np.where(x11 == 2, 1e-6, 1e-9)
        report[k] = {"max": float(diff.max()),
                     "by X11": [float(diff[x11 == j].max()) if (x11 == j).any() else None for j in range(6)],
                     "by X12": [float(diff[x12 == j].max()) if (x12 == j).any() else None for j in range(3)],
                     "runs over tolerance": int((diff > tol).sum())}
        if (diff > tol).any():
            bad.append(k)
    return report, bad


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--calibration", required=True, type=Path)
    p.add_argument("--points", type=int, default=2000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--matrix", type=Path, help="a .npy file of points in [0, 1)^14 (default: uniform draws)")
    a = p.parse_args()
    report, bad = compare(a.calibration, a.points, a.seed, a.matrix)
    print(json.dumps(report, indent=1))
    print("outputs over tolerance:", bad or "none")
    sys.exit(1 if bad else 0)
