"""The main experiment of the protocol (Section 5.1): one model of the
modelling process that produces, in each run, the ranking and the six-factor
decomposition of the WHR 2026.

A run is a point of the unit hypercube [0, 1)^14, one coordinate per input
X1-X14 (Table 2 of the protocol). Categorical inputs take equiprobable levels
(level = floor(u * L)); the seeds X1 and X5 are mapped from the unit interval
to 32-bit integers that drive a counter-based normal generator, so that a run
is a deterministic function of its point and runs that share a coordinate
share its draws.

The score of country c is m_c + eps_c + u_c - delta_c + q_c (window mean,
sampling draw, country-level design error, mode adjustment, question offset).
Countries are ranked by it, and the decomposition is computed on the same
scores: contribution of factor k to country c is beta_k (x_ck - a_k), and the
anchor's predicted score (Y10) is the mean over the decomposed countries of
the score minus the six contributions, so that residuals average zero.
"""
import itertools
import math
from dataclasses import dataclass

import numpy as np

from . import gallup, whr

# ----------------------------------------------------------------- the inputs
INPUTS = [
    # name, kind, number of levels (None for continuous inputs and seeds)
    ("X1 sampling realisation", "seed", None),
    ("X2 calibration of tau", "categorical", 3),
    ("X3 position of tau", "continuous", None),
    ("X4 error structure", "categorical", 3),
    ("X5 realisation of errors", "seed", None),
    ("X6 interview mode", "categorical", 2),
    ("X7 question", "categorical", 2),
    ("X8 pooling window", "categorical", 4),
    ("X9 anchor statistic", "categorical", 4),
    ("X10 GDP data", "categorical", 4),
    ("X11 coefficients", "categorical", 6),
    ("X12 importance notion", "categorical", 3),
    ("X13 imputed factor values", "categorical", 2),
    ("X14 dummy", "continuous", None),
]
K = len(INPUTS)
LEVEL_LABELS = {
    "X2 calibration of tau": ["GFS wave 3, all", "GFS wave 3, high income", "ESS round 11"],
    "X4 error structure": ["independent", "rho 0.5 within mode groups", "rho 0.5 within regions"],
    "X6 interview mode": ["as fielded", "face-to-face equivalent"],
    "X7 question": ["ladder", "life-satisfaction equivalent"],
    "X8 pooling window": ["3 years", "6 years, equal", "6 years, 2/3-1/3", "6 years, Gallup samples"],
    "X9 anchor statistic": ["minimum", "5th percentile", "median", "mean"],
    "X10 GDP data": ["as published", "IMF", "WHR team", "Venezuela excluded"],
    "X11 coefficients": ["published", "OLS", "Huber", "team: no VEN 2015-25", "team: no VEN",
                         "team: VEN GDP replaced"],
    "X12 importance notion": ["mean contribution", "Shapley", "LMG"],
    "X13 imputed factor values": ["kept", "excluded"],
}
OUTPUTS = ["Y1", "Y2", "Y3", "Y4", "Y5", "Y6", "Y7", "Y8", "Y9", "Y10"]
OUTPUT_LABELS = {
    "Y1": "Finland's rank", "Y2": "Finland first", "Y3": "Kendall tau-b with the published ranking",
    "Y4": "countries entering the top ten", "Y5": "ranks of the published top ten",
    "Y6": "GDP share of importance", "Y7": "top-20 countries whose largest contribution is GDP",
    "Y8": "Kendall distance to the Table 20 order", "Y9": "GDP most important",
    "Y10": "anchor's predicted score"}
# outputs taking integer values get probability mass functions in delta
INTEGER = {"Y1": True, "Y2": True, "Y3": False, "Y4": True, "Y5": True, "Y6": False, "Y7": True,
           "Y8": True, "Y9": True, "Y10": False}
N_MODES = 3                      # face-to-face, telephone, web


def level(u, n):
    """Equiprobable level of a categorical input from its coordinate."""
    return np.minimum((np.asarray(u) * n).astype(np.int64), n - 1)


def seed(u):
    return (np.asarray(u) * 2.0 ** 32).astype(np.uint64)


# ------------------------------------------------ counter-based normal draws
_GOLD = np.uint64(0x9E3779B97F4A7C15)
_M1 = np.uint64(0xBF58476D1CE4E5B9)
_M2 = np.uint64(0x94D049BB133111EB)


def _splitmix(x):
    z = x + _GOLD
    z = (z ^ (z >> np.uint64(30))) * _M1
    z = (z ^ (z >> np.uint64(27))) * _M2
    return z ^ (z >> np.uint64(31))


def normals(seeds, stream, n):
    """Standard normal draws of shape (len(seeds), n): a deterministic function
    of the run's seed, of the stream (an integer naming what is drawn) and of
    the position, through SplitMix64 and the Box-Muller transform."""
    with np.errstate(over="ignore"):
        s = np.asarray(seeds, dtype=np.uint64)[:, None]
        key = _splitmix(s ^ (np.uint64(stream) << np.uint64(40)))
        j = np.arange(2 * n, dtype=np.uint64)[None, :]
        bits = _splitmix(key + j * _GOLD)
    u = ((bits >> np.uint64(11)).astype(np.float64) + 0.5) * 2.0 ** -53
    u1, u2 = u[:, :n], u[:, n:]
    return np.sqrt(-2.0 * np.log(u1)) * np.cos(2.0 * np.pi * u2)


# streams of the draws
S_SAMPLING, S_Z, S_GMODE, S_GREGION, S_MODEBETA, S_OFFSET = 1, 2, 3, 4, 5, 6


# ---------------------------------------------------------------- calibration
@dataclass
class Calibration:
    """The calibrated inputs (protocol, Section 5.2), estimated from survey
    data before the experiment is run.

    tau: (3, 2) array, the 95% interval (lo, hi) of tau for each level of X2.
    mode_beta, mode_cov: effects of the shares of telephone and web
        interviews on the three-year mean and their covariance (X6).
    offsets: life satisfaction minus ladder mean for the GFS countries, NaN
        elsewhere, in the order of the 147 countries (X7).
    offset_mean, offset_sd: mean and between-country standard deviation of the
        offsets in each country's WHR region (or of all GFS countries for a
        region with fewer than three), from which countries outside the GFS
        draw their offset.
    """
    tau: np.ndarray
    mode_beta: np.ndarray
    mode_cov: np.ndarray
    offsets: np.ndarray
    offset_mean: np.ndarray
    offset_sd: np.ndarray


# ---------------------------------------------------------------------- setup
@dataclass
class Setup:
    iso3: np.ndarray
    names: np.ndarray
    m: np.ndarray            # (4, 147) window means, levels of X8
    s: np.ndarray            # (4, 147) their sampling standard errors
    p_tel: np.ndarray        # (4, 147) window shares of telephone interviews
    p_web: np.ndarray        # (4, 147) window shares of web interviews
    mode_group: np.ndarray   # (4, 147) dominant mode of the window (0 f2f, 1 tel, 2 web)
    region: np.ndarray       # (147,) region index
    n_regions: int
    published: np.ndarray    # (147,) published three-year means (the reference ranking)
    fin: int
    top10: np.ndarray
    top20: np.ndarray
    x: np.ndarray            # (147, 6) factors as distances from the published Dystopia
    decomposed: np.ndarray
    imputed: np.ndarray
    ven: int
    ven_x_gdp: np.ndarray    # x_gdp of Venezuela at the levels 0-2 of X10
    betas: np.ndarray        # (6 levels of X11, 6); OLS and Huber rows are NaN
    table20: np.ndarray      # published Table 20 shares, in FACTORS order
    calibration: Calibration
    pairs: tuple             # pairs (i, j), i above j in the published ranking


def windows(d, cy):
    """Means, standard errors and mode shares of the four levels of X8 for the
    countries of d (published order). Six-year windows combine the 2023 and
    2026 editions' three-year means; a country without a 2020-2022 mean keeps
    its 2023-2025 mean and mode shares."""
    prev = whr.previous_window()
    m3, s3 = d.ladder.to_numpy(), d.se.to_numpy()
    mp = d.iso3.map(prev.ladder).to_numpy(dtype=float)
    sp = d.iso3.map(prev.se).to_numpy(dtype=float)
    has = ~np.isnan(mp)
    w_now = gallup.window(cy, range(2023, 2026))
    w_prev = gallup.window(cy, range(2020, 2023))
    w_six = gallup.window(cy, range(2020, 2026))
    n3 = d.iso3.map(w_now.n).to_numpy(dtype=float)
    npv = d.iso3.map(w_prev.n).to_numpy(dtype=float)
    weights = [np.zeros_like(m3), np.full_like(m3, 0.5), np.full_like(m3, 1 / 3), npv / (n3 + npv)]
    m, s = [], []
    for wp in weights:
        wp = np.where(has, wp, 0.0)
        m.append((1 - wp) * m3 + wp * np.nan_to_num(mp))
        s.append(np.sqrt((1 - wp) ** 2 * s3 ** 2 + wp ** 2 * np.nan_to_num(sp) ** 2))
    shares = {}
    for key in ["p_tel", "p_web", "dominant"]:
        now = d.iso3.map(w_now[key]).to_numpy()
        six = np.where(has, d.iso3.map(w_six[key]).to_numpy(), now)
        shares[key] = [now, six, six, six]
    code = {"f2f": 0, "tel": 1, "web": 2}
    groups = np.array([[code[v] for v in row] for row in shares["dominant"]])
    if np.isnan(np.array(m)).any() or np.isnan(np.array(shares["p_tel"], dtype=float)).any():
        raise ValueError("a window or a mode share is missing for some country")
    return (np.array(m), np.array(s), np.array(shares["p_tel"], dtype=float),
            np.array(shares["p_web"], dtype=float), groups)


def build(calibration, cy=None):
    """Fixed data of the experiment. cy is the Gallup country-year table
    (gallup.country_years); it is read from the pinned PDF if not given."""
    d = whr.current()
    if cy is None:
        cw = whr.countries()
        t = gallup.mode_table(whr.RAW / "gallup" / "World_Poll_Dataset_Details_022026.pdf",
                              cache=whr.ROOT / "data" / "derived" / "gallup_modes_raw.csv")
        cy = gallup.country_years(t, cw)
    m, s, p_tel, p_web, groups = windows(d, cy)
    regions = sorted(d.region.unique())
    b = whr.coefficients().to_numpy().T          # (4, 6): published and the team's three
    betas = np.full((6, 6), np.nan)
    betas[0] = b[0]
    betas[3:] = b[1:]
    vg = whr.venezuela_log_gdp()
    ven_x = np.array([0.0, vg["imf"] - vg["published"], vg["whr_team"] - vg["published"]])
    n = len(d)
    iu, ju = np.triu_indices(n, k=1)
    return Setup(
        iso3=d.iso3.to_numpy(), names=d.country.to_numpy(), m=m, s=s, p_tel=p_tel, p_web=p_web,
        mode_group=groups, region=np.array([regions.index(r) for r in d.region]),
        n_regions=len(regions), published=d.ladder.to_numpy(),
        fin=int(np.flatnonzero(d.iso3.to_numpy() == "FIN")[0]),
        top10=np.arange(10), top20=np.arange(20),
        x=d[["x_" + f for f in whr.FACTORS]].to_numpy(), decomposed=d.decomposed.to_numpy(),
        imputed=d.imputed.to_numpy(), ven=int(np.flatnonzero(d.iso3.to_numpy() == "VEN")[0]),
        ven_x_gdp=ven_x, betas=betas, table20=np.array([whr.TABLE20[f] for f in whr.FACTORS]),
        calibration=calibration, pairs=(iu, ju))


# --------------------------------------------------------------------- scores
def scores(S, X):
    """Country scores of the runs X (shape (B, 14)), in published order."""
    B = len(X)
    cal = S.calibration
    x8 = level(X[:, 7], 4)
    m, s = S.m[x8], S.s[x8]
    seed1, seed5 = seed(X[:, 0]), seed(X[:, 4])
    n = S.m.shape[1]
    eps = s * normals(seed1, S_SAMPLING, n)
    # country-level design error
    x2 = level(X[:, 1], 3)
    lo, hi = cal.tau[x2, 0], cal.tau[x2, 1]
    tau = lo + X[:, 2] * (hi - lo)
    x4 = level(X[:, 3], 3)
    z = normals(seed5, S_Z, n)
    g_mode = normals(seed5, S_GMODE, N_MODES)
    g_region = normals(seed5, S_GREGION, S.n_regions)
    g = np.zeros((B, n))
    g = np.where((x4 == 1)[:, None], np.take_along_axis(g_mode, S.mode_group[x8], axis=1), g)
    g = np.where((x4 == 2)[:, None], g_region[:, S.region], g)
    rho = np.where(x4 == 0, 0.0, 0.5)[:, None]
    u = tau[:, None] * (np.sqrt(rho) * g + np.sqrt(1 - rho) * z)
    # mode adjustment to a face-to-face equivalent
    x6 = level(X[:, 5], 2)
    L = np.linalg.cholesky(cal.mode_cov)
    b = cal.mode_beta[None, :] + normals(seed5, S_MODEBETA, 2) @ L.T
    delta = b[:, :1] * S.p_tel[x8] + b[:, 1:] * S.p_web[x8]
    delta = np.where((x6 == 1)[:, None], delta, 0.0)
    # question offset
    x7 = level(X[:, 6], 2)
    q_draw = cal.offset_mean + cal.offset_sd * normals(seed5, S_OFFSET, n)
    q = np.where(np.isnan(cal.offsets), q_draw, cal.offsets)
    q = np.where((x7 == 1)[:, None], q, 0.0)
    return m + eps + u - delta + q


# ------------------------------------------------------------ ranking outputs
def ranks_of(score):
    """Ranks (1 = highest score) of every country in every run."""
    B, n = score.shape
    order = np.argsort(-score, axis=1, kind="stable")
    r = np.empty_like(order)
    np.put_along_axis(r, order, np.broadcast_to(np.arange(1, n + 1), (B, n)), axis=1)
    return r


def ranking_outputs(S, score):
    r = ranks_of(score)
    y1 = r[:, S.fin].astype(float)
    y2 = (y1 == 1).astype(float)
    iu, ju = S.pairs
    concordant = (score[:, iu] > score[:, ju]).sum(axis=1)   # the published order has i above j
    n_pairs = len(iu)
    y3 = (2.0 * concordant - n_pairs) / n_pairs              # tau-b; no ties in either ranking
    y5 = r[:, S.top10].astype(float)
    y4 = (y5 > 10).sum(axis=1).astype(float)                 # entering = leaving
    return {"Y1": y1, "Y2": y2, "Y3": y3, "Y4": y4, "Y5": y5}


# ------------------------------------------------------- decomposition outputs
SUBSETS = list(itertools.chain.from_iterable(itertools.combinations(range(6), r) for r in range(7)))
SUBSET_INDEX = {s: i for i, s in enumerate(SUBSETS)}


def _shapley_weights(d=6):
    """W such that phi = v @ W for a value v given on SUBSETS."""
    W = np.zeros((len(SUBSETS), d))
    for S_ in SUBSETS:
        for k in range(d):
            if k in S_:
                continue
            w = math.factorial(len(S_)) * math.factorial(d - len(S_) - 1) / math.factorial(d)
            W[SUBSET_INDEX[tuple(sorted(S_ + (k,)))], k] += w
            W[SUBSET_INDEX[S_], k] -= w
    return W


SHAPLEY_W = _shapley_weights()


@dataclass
class DecompConfig:
    rows: np.ndarray        # indices (in published order) of the decomposed countries
    x: np.ndarray           # (n_D, 6) factors
    anchors: np.ndarray     # (4, 6) levels of X9
    A: np.ndarray           # (n_D, 7) design with intercept
    ols: np.ndarray         # (7, n_D) OLS projector
    M: np.ndarray           # (64, 6, 6) for Var(E[f | x_S]) = b' M_S b
    Q: np.ndarray           # (64, 6, 6) for R2(S) = r' Q_S r
    xs: np.ndarray          # (n_D, 6) standardised factors
    top20: np.ndarray       # positions within rows of the published top 20


def decomp_config(S, x10, x13):
    keep = S.decomposed.copy()
    if x13 == 1:
        keep &= ~S.imputed
    x = S.x.copy()
    if x10 in (1, 2):
        x[S.ven, 0] = S.ven_x_gdp[x10]
    if x10 == 3:
        keep[S.ven] = False
    rows = np.flatnonzero(keep)
    xd = x[rows]
    worse = np.where(whr.HIGH_IS_WORSE, -1.0, 1.0)   # orient so that low is worse
    o = xd * worse
    anchors = np.array([o.min(axis=0), np.percentile(o, 5, axis=0),
                        np.median(o, axis=0), o.mean(axis=0)]) * worse
    A = np.column_stack([np.ones(len(rows)), xd])
    ols = np.linalg.pinv(A)
    cov = np.cov(xd, rowvar=False, bias=True)
    sd = np.sqrt(np.diag(cov))
    xs = (xd - xd.mean(axis=0)) / sd
    R = cov / np.outer(sd, sd)
    M = np.zeros((len(SUBSETS), 6, 6))
    Q = np.zeros((len(SUBSETS), 6, 6))
    for i, sub in enumerate(SUBSETS):
        if not sub:
            continue
        sub = list(sub)
        M[i] = cov[:, sub] @ np.linalg.solve(cov[np.ix_(sub, sub)], cov[sub, :])
        Q[i][np.ix_(sub, sub)] = np.linalg.inv(R[np.ix_(sub, sub)])
    top20 = np.flatnonzero(np.isin(rows, S.top20))
    return DecompConfig(rows=rows, x=xd, anchors=anchors, A=A, ols=ols, M=M, Q=Q, xs=xs, top20=top20)


def huber(A, Y, c=1.345, maxiter=50, tol=1e-8):
    """Huber M-estimates of the regressions of each row of Y on A, by
    iteratively reweighted least squares with the scale re-estimated at each
    step as the normalised median absolute residual (as statsmodels' RLM with
    HuberT and scale_est='mad')."""
    beta = Y @ np.linalg.pinv(A).T
    for _ in range(maxiter):
        R = Y - beta @ A.T
        scale = np.median(np.abs(R), axis=1) / 0.6744897501960817
        scale = np.maximum(scale, 1e-12)
        a = np.abs(R) / scale[:, None]
        w = np.where(a <= c, 1.0, c / a)
        AtWA = np.einsum("ni,bn,nj->bij", A, w, A)
        AtWy = np.einsum("ni,bn,bn->bi", A, w, Y)
        new = np.linalg.solve(AtWA, AtWy[..., None])[..., 0]
        done = np.max(np.abs(new - beta)) < tol
        beta = new
        if done:
            break
    return beta


def decomposition_outputs(S, score, X, cache):
    """Y6-Y10 for the runs X with scores score. cache holds the DecompConfig
    of each combination of X10 and X13."""
    B = len(X)
    x9, x10, x11 = level(X[:, 8], 4), level(X[:, 9], 4), level(X[:, 10], 6)
    x12, x13 = level(X[:, 11], 3), level(X[:, 12], 2)
    out = {k: np.full(B, np.nan) for k in ["Y6", "Y7", "Y8", "Y9", "Y10"]}
    for c10 in range(4):
        for c13 in range(2):
            idx = np.flatnonzero((x10 == c10) & (x13 == c13))
            if len(idx) == 0:
                continue
            key = (c10, c13)
            if key not in cache:
                cache[key] = decomp_config(S, c10, c13)
            C = cache[key]
            y = score[idx][:, C.rows]
            beta = np.tile(S.betas[0], (len(idx), 1))
            for lev in (3, 4, 5):
                beta[x11[idx] == lev] = S.betas[lev]
            sel = x11[idx] == 1
            if sel.any():
                beta[sel] = (y[sel] @ C.ols.T)[:, 1:]
            sel = x11[idx] == 2
            if sel.any():
                beta[sel] = huber(C.A, y[sel])[:, 1:]
            a = C.anchors[x9[idx]]
            E = beta[:, None, :] * (C.x[None, :, :] - a[:, None, :])
            out["Y10"][idx] = (y - E.sum(axis=2)).mean(axis=1)
            largest = E[:, C.top20, :].argmax(axis=2)
            out["Y7"][idx] = (largest == 0).sum(axis=1)
            # importance of the six factors under the three notions
            imp = np.abs(E).mean(axis=1)
            imp = imp / imp.sum(axis=1, keepdims=True)
            v = np.einsum("bi,sij,bj->bs", beta, C.M, beta)
            sh = v @ SHAPLEY_W
            sh = sh / sh.sum(axis=1, keepdims=True)
            yc = (y - y.mean(axis=1, keepdims=True)) / y.std(axis=1, keepdims=True)
            r = yc @ C.xs / len(C.rows)
            r2 = np.einsum("bi,sij,bj->bs", r, C.Q, r)
            lmg = r2 @ SHAPLEY_W
            lmg = lmg / lmg.sum(axis=1, keepdims=True)
            chosen = np.where((x12[idx] == 0)[:, None], imp, np.where((x12[idx] == 1)[:, None], sh, lmg))
            out["Y6"][idx] = chosen[:, 0]
            out["Y9"][idx] = (chosen.argmax(axis=1) == 0).astype(float)
            t = S.table20
            iu, ju = np.triu_indices(6, k=1)
            disc = np.sign(chosen[:, iu] - chosen[:, ju]) != np.sign(t[iu] - t[ju])
            out["Y8"][idx] = disc.sum(axis=1)
    return out


# ------------------------------------------------------------------------ run
def published_outputs(S):
    """Outputs of the published configuration: the published means with no
    added error (ties of the three-decimal means broken by the published
    ranks) and every categorical input at its published level."""
    score = (S.published - 1e-9 * np.arange(len(S.published)))[None, :]
    o = ranking_outputs(S, score)
    o.update(decomposition_outputs(S, S.published[None, :], np.full((1, K), 0.01), {}))
    return {k: v[0] for k, v in o.items()}


def all_ranks(S, X, batch=4096):
    """Ranks of all 147 countries in the runs X (for the uncertainty analysis)."""
    return np.vstack([ranks_of(scores(S, X[i:i + batch])) for i in range(0, len(X), batch)])


def run(S, X, batch=4096, cache=None):
    """Outputs Y1-Y10 of the runs X (shape (n, 14)). Y5 has shape (n, 10)."""
    cache = {} if cache is None else cache
    parts = []
    for i in range(0, len(X), batch):
        Xb = X[i:i + batch]
        sc = scores(S, Xb)
        o = ranking_outputs(S, sc)
        o.update(decomposition_outputs(S, sc, Xb, cache))
        parts.append(o)
    return {k: np.concatenate([p[k] for p in parts]) for k in OUTPUTS}
