"""Decision rules of the five confirmatory hypotheses (protocol, Section 7).

Each hypothesis is decided at the Bonferroni-adjusted level, with intervals
at 1 - 0.05/5 = 99%, for every value of its threshold grid, and reported as
a threshold curve: the grid values at which it holds and the share of the
grid that they make up. Percentile intervals at 99% have the bounds at the
0.5% and 99.5% quantiles of the bootstrap replicates; the one-sided bounds
of H2, at 0.5% each (0.05/10), are the same quantile.

H1: Spearman's rho, Kendall's tau-b and the top-down correlation of Iman and
    Conover (1987) between the wave 3 country means of the ladder and of life
    satisfaction; H1 holds at r* if the three upper bounds (PSUs resampled
    within strata, 2,000 replicates) are below r*.
H2: share of pairs adjacent in the wave 3 ladder ranking whose weighted
    distribution functions F over the answers 0 to 9 cross: the lower bounds
    of max_k [F_i(k) - F_j(k)] and of max_k [F_j(k) - F_i(k)] are both
    positive. H2 holds at q* if the share exceeds q*.
H3: H3 holds at tau* if the lower bound of the 99% Q-profile interval of
    sigma^2 exceeds 2 tau*^2.
H4: H4 holds at p* if the upper bound of the bootstrap interval (base rows,
    2,000 replicates) of P(Finland first) is below p*. The probability is
    estimated on the 2N points of A and B.
H5: H5 holds if the lower bound of the bootstrap interval of the largest
    total-order index among X2-X8, minus that of X1, for Finland's rank, is
    above zero (the 1,000 replicates of the indices).
"""
import numpy as np
from scipy.stats import kendalltau, spearmanr

from . import calibration, sensitivity, survey

LEVEL = 1 - 0.05 / 5
Q_LO, Q_HI = 100 * (1 - LEVEL) / 2, 100 * (1 + LEVEL) / 2
GRIDS = {"H1": [0.80, 0.90, 0.95, 0.99], "H2": [0.50, 0.75, 0.90], "H3": [0.05, 0.10, 0.15, 0.20],
         "H4": [0.80, 0.90, 0.95, 0.99], "H5": [None]}
R_H12, R_H4 = 2000, 2000
SEED_H4 = 20261217


def curve(holds):
    """Threshold curve: grid values at which a hypothesis holds and their share."""
    at = [t for t, h in holds.items() if h]
    return {"holds_at": at, "share": len(at) / len(holds)}


# ------------------------------------------------------------ correlations
def savage(x):
    """Savage scores of x ranked from the top (largest value first); tied
    values get the average score of their positions."""
    x = np.asarray(x, float)
    n = len(x)
    S = np.cumsum(1.0 / np.arange(n, 0, -1))[::-1]       # S[i - 1] = sum_{j=i}^{n} 1/j
    order = np.argsort(-x, kind="stable")
    out = np.empty(n)
    xs = x[order]
    start = 0
    while start < n:
        end = start
        while end + 1 < n and xs[end + 1] == xs[start]:
            end += 1
        out[order[start:end + 1]] = S[start:end + 1].mean()
        start = end + 1
    return out


def top_down(x, y):
    """Top-down correlation of Iman and Conover (1987)."""
    n = len(x)
    s1 = np.sum(1.0 / np.arange(1, n + 1))
    return float((np.sum(savage(x) * savage(y)) - n) / (n - s1))


def correlations(x, y):
    return np.array([spearmanr(x, y).statistic, kendalltau(x, y).statistic, top_down(x, y)])


# ----------------------------------------------------------------- hypotheses
def h1(reps, j_ladder, j_lifesat, values, grid=GRIDS["H1"], min_answers=calibration.MIN_ANSWERS):
    """reps: calibration.country_replicates of GFS wave 3."""
    iso3 = sorted(c for c, (_, n) in reps.items() if n[j_ladder] >= min_answers and n[j_lifesat] >= min_answers)
    m = np.stack([survey.mean_of(reps[c][0][:, [j_ladder, j_lifesat]], values) for c in iso3], axis=-1)
    stats = np.array([correlations(m[r, 0], m[r, 1]) for r in range(len(m))])
    lo, hi = np.percentile(stats[1:], Q_LO, axis=0), np.percentile(stats[1:], Q_HI, axis=0)
    holds = {r: bool(np.all(hi < r)) for r in grid}
    return {"countries": iso3, "statistics": ["Spearman", "Kendall tau-b", "top-down"],
            "point": stats[0], "lo": lo, "hi": hi, "holds": holds, **curve(holds)}


def h2(reps, j_ladder, values, grid=GRIDS["H2"], min_answers=calibration.MIN_ANSWERS):
    iso3 = [c for c, (_, n) in reps.items() if n[j_ladder] >= min_answers]
    cnt = {c: reps[c][0][:, j_ladder] for c in iso3}                       # (R + 1, K)
    mean = {c: survey.mean_of(cnt[c][0], values) for c in iso3}
    order = sorted(iso3, key=lambda c: -mean[c])
    F = {c: np.cumsum(survey.pmf_of(cnt[c]), axis=-1)[:, :-1] for c in iso3}   # F(0..9)
    pairs = []
    for a, b in zip(order[:-1], order[1:]):
        dab = (F[a] - F[b]).max(axis=1)
        dba = (F[b] - F[a]).max(axis=1)
        lab, lba = np.percentile(dab[1:], Q_LO), np.percentile(dba[1:], Q_LO)
        pairs.append({"pair": (a, b), "max_ab": dab[0], "max_ba": dba[0], "lo_ab": lab, "lo_ba": lba,
                      "crossing": bool(lab > 0 and lba > 0)})
    crossing = float(np.mean([p["crossing"] for p in pairs]))
    holds = {q: crossing > q for q in grid}
    return {"order": order, "pairs": pairs, "crossing_share": crossing,
            "crossing": sum(p["crossing"] for p in pairs), "holds": holds, **curve(holds)}


def h3(d, v, grid=GRIDS["H3"]):
    lo, hi = calibration.q_profile(d, v, LEVEL)
    dl = calibration.dersimonian_laird(d, v)
    holds = {t: bool(lo > 2 * t ** 2) for t in grid}
    return {"k": len(d), "sigma2": dl["sigma2"], "sigma2_lo": lo, "sigma2_hi": hi,
            "tau": np.sqrt(dl["sigma2"] / 2), "tau_lo": np.sqrt(lo / 2), "tau_hi": np.sqrt(hi / 2),
            "holds": holds, **curve(holds)}


def h4(y2_A, y2_B, grid=GRIDS["H4"], R=R_H4, seed=SEED_H4):
    """y2_A, y2_B: Y2 (Finland first) on the rows of A and B."""
    yA, yB = np.asarray(y2_A, float), np.asarray(y2_B, float)
    N = len(yA)
    point = float((yA.sum() + yB.sum()) / (2 * N))
    reps = np.concatenate([blk @ (yA + yB) / (2 * N) for blk in sensitivity.bootstrap_rows(N, R, seed)])
    lo, hi = np.percentile(reps, Q_LO), np.percentile(reps, Q_HI)
    holds = {p: bool(hi < p) for p in grid}
    return {"point": point, "lo": lo, "hi": hi, "holds": holds, **curve(holds)}


def h5(st_point, st_reps):
    """st_point (k,), st_reps (R, k): total-order indices of Y1 (inputs in
    the order X1-X14)."""
    diff = lambda s: np.max(s[..., 1:8], axis=-1) - s[..., 0]
    reps = diff(np.asarray(st_reps))
    lo, hi = np.percentile(reps, Q_LO), np.percentile(reps, Q_HI)
    largest = 1 + int(np.argmax(st_point[1:8]))
    holds = {None: bool(lo > 0)}
    return {"point": float(diff(np.asarray(st_point))), "lo": lo, "hi": hi, "largest_input": largest,
            "holds": holds, **curve(holds)}
