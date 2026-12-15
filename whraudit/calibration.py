"""Calibration of the inputs X2-X3, X6 and X7 (protocol, Section 5.2), which
also answers RQ4, and the country estimates that H1-H3 use.

Design error (X2, X3). For each country of a survey, d_c is the survey's
national mean minus the WHR 2026 mean, with variance v_c the sum of the
survey's design-based variance (Rao-Wu bootstrap of PSUs within strata,
survey.py) and the square of the WHR's standard error s_c. The
between-country variance sigma^2 of d_c is estimated with the
DerSimonian-Laird estimator and its interval with the Q-profile method of
Viechtbauer (2007): the values of sigma^2 at which the generalised Q
statistic, sum_c (d_c - mu(sigma^2))^2 / (v_c + sigma^2), lies between the
quantiles of a chi-square with k - 1 degrees of freedom. tau = sigma / sqrt 2.

Mode effects (X6). The panel of three-year means of the WHR 2026 file
(country c, edition e) is regressed on country effects, region-by-edition
effects and the window shares of telephone and web interviews, by OLS with
standard errors clustered by country (statsmodels, small-sample correction
G/(G-1) (N-1)/(N-K)). Region-by-edition effects take one column per region
and edition other than the region's first edition, so that the country
effects carry the regions' levels.

Question offsets (X7). For each GFS country, the mean over the waves of the
difference between the weighted life-satisfaction and ladder means; for any
other country, the mean and standard deviation (ddof 1) of the offsets of
the GFS countries of its WHR region, or of all GFS countries for a region
with fewer than three.
"""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import chi2

from . import experiment, gallup, survey, whr

MIN_ANSWERS = 300          # a country and question enter with at least 300 valid answers
R_DESIGN = 2000            # bootstrap replicates of the design-based variances
SEED_DESIGN = 20261216


# ------------------------------------------------------------ country estimates
def country_replicates(frame, questions, values, R=R_DESIGN, seed=SEED_DESIGN, label=""):
    """Weighted answer counts of each country of a standard frame, the full
    sample and R bootstrap replicates: dict iso3 -> (counts (R + 1, J, K),
    valid answers (J,))."""
    out = {}
    for iso3, s in frame.groupby("iso3", sort=True):
        c = survey.counts(s[questions].to_numpy(float), s.weight.to_numpy(float),
                          s.stratum.to_numpy(object), s.psu.to_numpy(object), values)
        out[iso3] = (survey.replicates(c, R, survey.seed_for(seed, label, iso3)), c.n_valid)
    return out


def country_means(reps, questions, values, min_answers=MIN_ANSWERS):
    """Means, design-based variances and valid answers of each country and
    question; NaN where a question has fewer than min_answers answers."""
    rows = []
    for iso3, (cnt, n_valid) in reps.items():
        m = survey.mean_of(cnt, np.asarray(values, float))          # (R + 1, J)
        for j, q in enumerate(questions):
            ok = n_valid[j] >= min_answers
            rows.append({"iso3": iso3, "question": q, "n": int(n_valid[j]),
                         "mean": m[0, j] if ok else np.nan,
                         "var": np.var(m[1:, j], ddof=1) if ok else np.nan})
    return pd.DataFrame(rows)


def gaps(means, current, question, iso3=None):
    """d_c (survey mean of `question` minus the WHR 2026 mean) and v_c for the
    countries in both, optionally restricted to iso3. Returns a frame."""
    m = means[(means.question == question)].dropna(subset=["mean"]).set_index("iso3")
    w = current.set_index("iso3")
    common = [c for c in m.index if c in w.index and (iso3 is None or c in set(iso3))]
    return pd.DataFrame({"iso3": common,
                         "d": m.loc[common, "mean"].to_numpy() - w.loc[common, "ladder"].to_numpy(),
                         "v": m.loc[common, "var"].to_numpy() + w.loc[common, "se"].to_numpy() ** 2})


# ------------------------------------------------------------------ meta-analysis
def generalised_q(s2, d, v):
    w = 1.0 / (v + s2)
    mu = np.sum(w * d) / np.sum(w)
    return float(np.sum(w * (d - mu) ** 2))


def dersimonian_laird(d, v):
    d, v = np.asarray(d, float), np.asarray(v, float)
    w = 1.0 / v
    k = len(d)
    q = generalised_q(0.0, d, v)
    c = w.sum() - (w ** 2).sum() / w.sum()
    s2 = max(0.0, (q - (k - 1)) / c)
    wr = 1.0 / (v + s2)
    return {"k": k, "Q": q, "sigma2": s2, "mu": float(np.sum(wr * d) / wr.sum()),
            "mu_se": float(1 / np.sqrt(wr.sum()))}


def q_profile(d, v, level=0.95):
    """Q-profile interval of the between-country variance (Viechtbauer 2007).
    A bound is zero when Q(0) is already below its chi-square quantile."""
    d, v = np.asarray(d, float), np.asarray(v, float)
    k = len(d)
    a = 1 - level
    q0 = generalised_q(0.0, d, v)

    def solve(target):
        if q0 <= target:
            return 0.0
        hi = max(np.var(d), v.max(), 1e-12)
        while generalised_q(hi, d, v) > target:
            hi *= 2
        return brentq(lambda s2: generalised_q(s2, d, v) - target, 0.0, hi, xtol=1e-14, rtol=1e-12)

    return solve(chi2.ppf(1 - a / 2, k - 1)), solve(chi2.ppf(a / 2, k - 1))


def design_error(d, v, level=0.95):
    """sigma^2 by DerSimonian-Laird with its Q-profile interval, and tau."""
    out = dersimonian_laird(d, v)
    lo, hi = q_profile(d, v, level)
    out.update(level=level, sigma2_lo=lo, sigma2_hi=hi, tau=np.sqrt(out["sigma2"] / 2),
               tau_lo=np.sqrt(lo / 2), tau_hi=np.sqrt(hi / 2))
    return out


# ------------------------------------------------------------------ mode effects
def mode_panel(cy, panel=None, countries=None):
    """Three-year means of the WHR 2026 file with the window's shares of
    telephone and web interviews (Gallup, interview-weighted) and the WHR
    region. Rows without a region or without known modes are left out and
    counted in the report."""
    p = whr.panel() if panel is None else panel
    cw = whr.countries() if countries is None else countries
    region = {k: v for k, v in zip(cw.iso3, cw.region) if v}
    parts = []
    for y in sorted(p.year.unique()):
        w = gallup.window(cy, range(y - 2, y + 1))
        sub = p.loc[p.year == y, ["iso3", "year", "ladder"]].copy()
        sub["p_tel"] = sub.iso3.map(w.p_tel)
        sub["p_web"] = sub.iso3.map(w.p_web)
        parts.append(sub)
    P = pd.concat(parts, ignore_index=True)
    P["region"] = P.iso3.map(region)
    keep = P[["ladder", "p_tel", "p_web", "region"]].notna().all(axis=1)
    report = {"rows": len(P), "no region": int(P.region.isna().sum()),
              "no mode shares": int(P[["p_tel", "p_web"]].isna().any(axis=1).sum()), "used": int(keep.sum())}
    return P[keep].reset_index(drop=True), report


def mode_design(P):
    """Design matrix of the mode model: p_tel, p_web, country effects and
    region-by-edition effects without each region's first edition."""
    country, _ = pd.factorize(P.iso3, sort=True)
    first = P.groupby("region").year.transform("min")
    cell = (P.region + "|" + P.year.astype(str)).where(P.year != first)
    cell_id, _ = pd.factorize(cell, sort=True)                   # -1 for first editions
    n = len(P)
    Dc = np.zeros((n, country.max() + 1))
    Dc[np.arange(n), country] = 1
    Dr = np.zeros((n, cell_id.max() + 1))
    has = cell_id >= 0
    Dr[np.flatnonzero(has), cell_id[has]] = 1
    X = np.column_stack([P.p_tel.to_numpy(float), P.p_web.to_numpy(float), Dc, Dr])
    return X, country


def mode_effects(P):
    """(beta (2,), covariance (2, 2), fit) of the shares of telephone and web
    interviews."""
    import statsmodels.api as sm
    X, groups = mode_design(P)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError("the mode model's design is rank deficient")
    fit = sm.OLS(P.ladder.to_numpy(float), X).fit(cov_type="cluster", cov_kwds={"groups": groups})
    return np.asarray(fit.params[:2]), np.asarray(fit.cov_params())[:2, :2], fit


# --------------------------------------------------------------- question offsets
def question_offsets(means, current, min_region=3):
    """Offsets of the countries of `current` (in its order): the GFS
    countries' own offsets (NaN for the others), and the mean and standard
    deviation of the offsets from which the other countries draw theirs.
    means: frame with iso3, wave, ladder, lifesat (NaN where a question has
    fewer than 300 answers in the wave)."""
    d = means.assign(diff=means.lifesat - means.ladder).dropna(subset=["diff"])
    q = d.groupby("iso3")["diff"].mean()
    region = current.set_index("iso3").region
    q_region = q.index.map(region)
    offsets = current.iso3.map(q).to_numpy(float)
    mean, sd = np.empty(len(current)), np.empty(len(current))
    for i, r in enumerate(current.region):
        members = q[q_region == r]
        use = members if len(members) >= min_region else q
        mean[i], sd[i] = use.mean(), use.std(ddof=1)
    return offsets, mean, sd


def gfs_wave_means(frame, waves, min_answers=MIN_ANSWERS):
    """Weighted ladder and life-satisfaction means of each country and wave
    (item by item, with the wave's cross-sectional weights), for the offsets."""
    rows = []
    for (w, iso3), s in frame[frame["round"].isin(list(waves))].groupby(["round", "iso3"]):
        r = {"iso3": iso3, "wave": w}
        for q in ["ladder", "lifesat"]:
            ok = s[q].notna()
            r[q] = np.average(s.loc[ok, q], weights=s.loc[ok, "weight"]) if ok.sum() >= min_answers else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------ assembly
def assemble(tau_rows, mode_beta, mode_cov, offsets, offset_mean, offset_sd):
    """The Calibration of the experiment. tau_rows: the three design_error
    results in the order of the levels of X2."""
    tau = np.array([[t["tau_lo"], t["tau_hi"]] for t in tau_rows])
    return experiment.Calibration(tau=tau, mode_beta=np.asarray(mode_beta, float),
                                  mode_cov=np.asarray(mode_cov, float), offsets=np.asarray(offsets, float),
                                  offset_mean=np.asarray(offset_mean, float),
                                  offset_sd=np.asarray(offset_sd, float))
