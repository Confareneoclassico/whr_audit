"""Companion experiment on microdata (protocol, Section 5.3 and Table 3).

In each run the score of a country is a statistic (C2) of its answers to a
question (C1), transformed (C3) and weighted (C4), over the interviews of a
mode (C5) in a round (C6), and the countries are ranked by their scores. C7
is a dummy. Every statistic is a function of the weighted distribution of a
country's answers, so these distributions are computed once for every
question, weighting, mode and round, and a run combines them.

Rules fixed while writing the code (DEVIATIONS.md, clarifications):
- The countries of a dataset are those among the 147 of WHR 2026 with at
  least 300 valid answers to every question of the dataset in every round
  used, all modes counted. The set is the same in every run.
- Weights are normalised to mean 1 within each sample (file or study) and
  country, so that samples of one country (Czechia's two samples in ESS
  round 11, EVS and WVS samples of a country) are pooled in proportion to
  their sizes. Trimming caps the supplied weights at their 1st and 99th
  percentiles within each sample and country, before that normalisation.
- A country's dominant mode in a round is the known mode with the most
  interviews (ties in the order f2f, tel, web, video, sc); a country without
  any known mode keeps all its interviews.
- The median is interpolated within the median category, each answer value
  v standing for the interval [v - 1/2, v + 1/2]. The shares count the
  answers 7 to 10 and 0 to 4 (1 to 4 on the 1-10 scale of EVS/WVS), and
  the transformation f_c(x) = (exp(c x / 10) - 1) / (exp(c) - 1) is applied
  to the answers as coded (x / 10 at c = 0).
- The reference ranking (YC4) is that of the reference question's mean with
  the supplied weights, all modes, in the reference round: the ladder in
  GFS wave 3, life satisfaction in ESS round 11 and in EVS/WVS.

Outputs: YC1 Kendall tau-b between the run's ranking and the WHR 2026
ranking of the same countries; YC2 the vector of ranks; YC3 whether the run's
top country is the WHR's top country within the set; YC4 the number of
pairs of countries in the opposite order to the reference ranking.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .experiment import level

STATISTICS = ["mean", "median", "share 7 or above", "one minus share 4 or below"]
WEIGHTS = ["as supplied", "none", "trimmed at 1st and 99th percentiles"]
MODES = ["as observed", "dominant mode"]
MODE_ORDER = ["f2f", "tel", "web", "video", "sc"]
OUTPUTS = ["YC1", "YC2", "YC3", "YC4"]
INTEGER = {"YC1": False, "YC2": True, "YC3": True, "YC4": True}
MIN_ANSWERS = 300


@dataclass
class Companion:
    dataset: str
    iso3: np.ndarray          # the dataset's countries, in WHR 2026 order
    questions: list           # levels of C1
    rounds: list              # levels of C6
    n_modes: int              # levels of C5 (1 where the dataset has no mode input)
    values: np.ndarray        # answer values
    pmf: np.ndarray           # (rounds, questions, 3 weightings, modes, countries, values)
    whr_rank: np.ndarray      # WHR 2026 ranks of the countries
    reference: np.ndarray     # reference scores (YC4)
    report: dict

    @property
    def inputs(self):
        return [("C1 question", "categorical", len(self.questions)),
                ("C2 statistic", "categorical", len(STATISTICS)),
                ("C3 transformation", "continuous", None),
                ("C4 weights", "categorical", len(WEIGHTS)),
                ("C5 mode", "categorical", self.n_modes),
                ("C6 round", "categorical", len(self.rounds)),
                ("C7 dummy", "continuous", None)]

    @property
    def pairs(self):
        return np.triu_indices(len(self.iso3), k=1)


def weightings(frame):
    """The three weightings of C4 as columns w0 (supplied), w1 (none) and w2
    (trimmed), normalised to mean 1 within sample and country."""
    keys = [frame["sample"], frame["round"], frame["iso3"]]
    g = frame.weight.groupby(keys)
    lo = g.transform(lambda x: x.quantile(0.01))
    hi = g.transform(lambda x: x.quantile(0.99))
    t = frame.weight.clip(lo, hi)
    return pd.DataFrame({"w0": frame.weight / g.transform("mean"), "w1": 1.0,
                         "w2": t / t.groupby(keys).transform("mean")}, index=frame.index)


def dominant_modes(frame):
    """Dominant mode of each country and round (None: no known mode)."""
    known = frame[frame["mode"].notna() & (frame["mode"] != "unknown")]
    out = {}
    for key, s in known.groupby(["round", "iso3"]):
        n = s["mode"].value_counts()
        if n.empty:
            continue
        rank = {m: (MODE_ORDER.index(m) if m in MODE_ORDER else len(MODE_ORDER)) for m in n.index}
        out[key] = sorted(n.index, key=lambda m: (-n[m], rank[m], m))[0]
    return out


def build(frame, current, questions, rounds, ref_question, ref_round, values, n_modes=2, dataset=None):
    """The companion experiment of one dataset from its standard frame.
    current: whr.current() (the 147 countries in published order); values:
    the answer scale (Source.values)."""
    frame = frame[frame["round"].isin(rounds)].reset_index(drop=True)
    values = np.asarray(values, float)
    for q in questions:
        if frame[q].notna().sum() == 0:
            raise ValueError(f"no answers to {q}")
    # country set
    counts = frame.groupby(["round", "iso3"])[questions].count()
    whr_order = list(current.iso3)
    keep = []
    for c in whr_order:
        ok = all((r, c) in counts.index and (counts.loc[(r, c), questions] >= MIN_ANSWERS).all() for r in rounds)
        if ok:
            keep.append(c)
    if len(keep) < 3:
        raise ValueError("fewer than three countries")
    frame = frame[frame.iso3.isin(keep)].reset_index(drop=True)
    W = weightings(frame)
    dom = dominant_modes(frame)
    in_dom = np.array([dom.get((r, c)) in (None, m) for r, c, m in
                       zip(frame["round"], frame.iso3, frame["mode"])])
    n, K = len(keep), len(values)
    pmf = np.full((len(rounds), len(questions), 3, n_modes, n, K), np.nan)
    pos = {c: i for i, c in enumerate(keep)}
    ci = frame.iso3.map(pos).to_numpy()
    ri = frame["round"].map({r: i for i, r in enumerate(rounds)}).to_numpy()
    for qi, q in enumerate(questions):
        x = frame[q].to_numpy(float)
        for wi in range(3):
            w = W[f"w{wi}"].to_numpy(float)
            for mi in range(n_modes):
                ok = ~np.isnan(x) & (in_dom if mi == 1 else True)
                k = np.searchsorted(values, x[ok])
                idx = (ri[ok] * n + ci[ok]) * K + k
                tot = np.bincount(idx, weights=w[ok], minlength=len(rounds) * n * K).reshape(len(rounds), n, K)
                pmf[:, qi, wi, mi] = tot / tot.sum(axis=2, keepdims=True)
    if np.isnan(pmf).any():
        raise ValueError("a country has no answers in some combination of question, mode and round")
    rank = {c: i + 1 for i, c in enumerate(whr_order)}
    ref = (pmf[rounds.index(ref_round), questions.index(ref_question), 0, 0] * values).sum(axis=1)
    report = {"countries": n, "dropped": [c for c in frame.iso3.unique() if c not in pos],
              "dominant modes": {f"{r} {c}": m for (r, c), m in dom.items()},
              "interviews outside the dominant mode": int((~in_dom).sum())}
    return Companion(dataset or str(frame.dataset.iloc[0]), np.array(keep), list(questions), list(rounds),
                     n_modes, values.astype(float), pmf, np.array([rank[c] for c in keep]), ref, report)


def transform(values, c):
    """f_c(values) for each run's c: shape (B, K)."""
    c = np.asarray(c, float)[:, None]
    small = np.abs(c) < 1e-9
    cs = np.where(small, 1.0, c)
    return np.where(small, values[None, :] / 10, np.expm1(cs * values[None, :] / 10) / np.expm1(cs))


def statistics(P, values, c):
    """The four statistics of the distributions P (B, n, K): (4, B, n)."""
    mean = np.einsum("bnk,bk->bn", P, transform(values, c))
    F = np.cumsum(P, axis=2)
    kmed = (F < 0.5).sum(axis=2)
    kmed = np.minimum(kmed, P.shape[2] - 1)
    f_prev = np.where(kmed > 0, np.take_along_axis(F, np.maximum(kmed - 1, 0)[..., None], 2)[..., 0], 0.0)
    p_k = np.take_along_axis(P, kmed[..., None], 2)[..., 0]
    median = values[kmed] - 0.5 + (0.5 - f_prev) / p_k
    share7 = P[..., values >= 7].sum(axis=2)
    not4 = 1.0 - P[..., values <= 4].sum(axis=2)
    return np.stack([mean, median, share7, not4])


def scores(C, X):
    """Country scores of the runs X (B, 7)."""
    q = level(X[:, 0], len(C.questions))
    s = level(X[:, 1], len(STATISTICS))
    c = -3.0 + 6.0 * X[:, 2]
    w = level(X[:, 3], len(WEIGHTS))
    m = level(X[:, 4], C.n_modes)
    r = level(X[:, 5], len(C.rounds))
    P = C.pmf[r, q, w, m]
    st = statistics(P, C.values, c)
    return np.take_along_axis(st, s[None, :, None], 0)[0]


def run(C, X, batch=2048):
    """Outputs YC1-YC4 of the runs X."""
    iu, ju = C.pairs
    y = -C.whr_rank.astype(float)
    sy = np.sign(y[iu] - y[ju])
    sref = np.sign(C.reference[iu] - C.reference[ju])
    n0 = len(iu)
    out = {o: [] for o in OUTPUTS}
    for start in range(0, len(X), batch):
        sc = scores(C, X[start:start + batch])
        B, n = sc.shape
        order = np.argsort(-sc, axis=1, kind="stable")
        ranks = np.empty((B, n))
        np.put_along_axis(ranks, order, np.arange(1, n + 1, dtype=float)[None, :].repeat(B, 0), axis=1)
        sx = np.sign(sc[:, iu] - sc[:, ju])
        ties = (sx == 0).sum(axis=1)
        out["YC1"].append((sx * sy).sum(axis=1) / np.sqrt((n0 - ties) * n0))
        out["YC2"].append(ranks)
        out["YC3"].append((order[:, 0] == np.argmin(C.whr_rank)).astype(float))
        out["YC4"].append(((sx * sref) < 0).sum(axis=1).astype(float))
    return {o: np.concatenate(v) for o, v in out.items()}
