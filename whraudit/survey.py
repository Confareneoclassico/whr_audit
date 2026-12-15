"""Design-based estimates from the survey microdata (protocol, Sections 3, 5.2,
5.3 and 7).

Every estimate taken from the microdata is a function of weighted counts of
the answers. For the sample of one country in one wave or round, T[p, j, k]
is the sum of the weights of the respondents of primary sampling unit p who
gave answer k to question j. A respondent without a valid answer to question
j is left out of question j only (missing answers are dropped item by item).
Means, distribution functions and shares follow from the counts summed over
the PSUs, and bootstrap replicates from the same counts with each
replicate's multipliers of the PSU weights.

Bootstrap of PSUs within strata: the rescaling bootstrap of Rao and Wu
(1988) without finite-population correction. In a stratum with n PSUs, n - 1
are drawn with replacement, and the weights of a PSU drawn t times are
multiplied by t n / (n - 1); for a linear statistic the expected bootstrap
variance equals the usual with-replacement estimator
sum_h n_h / (n_h - 1) sum_p (z_hp - mean_h z)^2. PSU codes are read within
strata and strata within countries. A respondent without a PSU code is a PSU
of its own; respondents without a stratum code form one stratum; strata with
a single PSU are pooled into one stratum, and if the pool holds a single PSU
its weights are kept in every replicate.
"""
import zlib
from dataclasses import dataclass

import numpy as np
import pandas as pd

CHUNK = 50      # replicates drawn at a time; fixed, since the stream depends on it


def seed_for(base, *labels):
    """A seed that depends on a base seed and on labels (country, wave, ...),
    not on the order in which samples are processed."""
    return np.random.SeedSequence([int(base)] + [zlib.crc32(str(x).encode()) for x in labels])


def psu_structure(stratum, psu):
    """PSU index of each respondent and stratum index of each PSU, with the
    rules of the module docstring. Returns (psu_of_respondent (n,),
    stratum_of_psu (P,)), the pooled stratum of single-PSU strata coded -1."""
    n = len(stratum)
    s = pd.Series(np.asarray(stratum, dtype=object)).astype(object)
    s = s.where(s.notna(), "<no stratum>").astype(str)
    p = pd.Series(np.asarray(psu, dtype=object)).astype(object)
    own = p.isna().to_numpy()
    p = p.astype(str)
    p[own] = "<own PSU " + pd.Series(np.arange(n))[own].astype(str) + ">"
    psu_id = pd.DataFrame({"s": s, "p": p}).groupby(["s", "p"], sort=False).ngroup().to_numpy()
    member = np.zeros(psu_id.max() + 1, dtype=np.int64)
    member[psu_id] = np.arange(n)          # a respondent of each PSU; all share its stratum
    st_id = pd.Series(s.to_numpy()[member]).groupby(s.to_numpy()[member], sort=False).ngroup().to_numpy()
    size = np.bincount(st_id)
    st_id = np.where(size[st_id] == 1, -1, st_id)
    return psu_id.astype(np.int64), st_id.astype(np.int64)


def rao_wu(stratum_of_psu, R, seed, chunk=CHUNK):
    """Multipliers of the PSU weights, (chunk, P) at a time, R in total."""
    rng = np.random.default_rng(seed)
    strata = np.asarray(stratum_of_psu)
    groups = [np.flatnonzero(strata == h) for h in np.unique(strata)]
    groups = [g for g in groups if len(g) > 1]
    P = len(strata)
    for start in range(0, R, chunk):
        c = min(chunk, R - start)
        m = np.ones((c, P))
        for g in groups:
            n = len(g)
            m[:, g] = rng.multinomial(n - 1, np.full(n, 1.0 / n), size=c) * (n / (n - 1))
        yield m


@dataclass
class Counts:
    """Weighted answer counts of one sample.

    T: (P, J, K) counts by PSU, question and answer value.
    strata: (P,) stratum of each PSU (-1 for the pool of single-PSU strata).
    n_valid: (J,) number of respondents with a valid answer to each question.
    values: (K,) the answer values.
    """
    T: np.ndarray
    strata: np.ndarray
    n_valid: np.ndarray
    values: np.ndarray

    def total(self):
        return self.T.sum(axis=0)


def counts(answers, weights, stratum, psu, values):
    """Counts of one sample. answers: (n, J) array of answer values with NaN
    for missing; weights: (n,) positive; stratum, psu: (n,) codes or NaN."""
    answers = np.asarray(answers, dtype=float)
    if answers.ndim == 1:
        answers = answers[:, None]
    weights = np.asarray(weights, dtype=float)
    values = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(weights) & (weights > 0)):
        raise ValueError("weights must be positive")
    n, J = answers.shape
    K = len(values)
    psu_id, strata = psu_structure(stratum, psu)
    P = len(strata)
    T = np.zeros((P, J, K))
    n_valid = np.zeros(J, dtype=np.int64)
    for j in range(J):
        x = answers[:, j]
        ok = ~np.isnan(x)
        k = np.searchsorted(values, x[ok])
        if np.any(k >= K) or np.any(values[np.minimum(k, K - 1)] != x[ok]):
            raise ValueError("an answer is not one of the answer values")
        T[:, j, :] = np.bincount(psu_id[ok] * K + k, weights=weights[ok], minlength=P * K).reshape(P, K)
        n_valid[j] = ok.sum()
    return Counts(T, strata, n_valid, values)


def replicates(c, R, seed, chunk=CHUNK):
    """(R + 1, J, K) weighted counts: the full sample first, then R Rao-Wu
    bootstrap replicates."""
    P, J, K = c.T.shape
    flat = c.T.reshape(P, J * K)
    out = np.empty((R + 1, J * K))
    out[0] = flat.sum(axis=0)
    r = 1
    for m in rao_wu(c.strata, R, seed, chunk):
        out[r:r + len(m)] = m @ flat
        r += len(m)
    return out.reshape(R + 1, J, K)


def mean_of(w_counts, values):
    """Weighted mean from counts (..., K)."""
    w_counts = np.asarray(w_counts, dtype=float)
    return (w_counts * values).sum(axis=-1) / w_counts.sum(axis=-1)


def pmf_of(w_counts):
    w_counts = np.asarray(w_counts, dtype=float)
    return w_counts / w_counts.sum(axis=-1, keepdims=True)


def linearised_variance(x, w, stratum, psu):
    """With-replacement linearisation variance of a weighted mean (for checks):
    sum_h n_h / (n_h - 1) sum_p (z_hp - mean_h z)^2, z the PSU totals of
    w (x - mean) / sum w, with the strata rules of the bootstrap."""
    x, w = np.asarray(x, float), np.asarray(w, float)
    ok = ~np.isnan(x)
    psu_id, strata = psu_structure(np.asarray(stratum, dtype=object)[ok], np.asarray(psu, dtype=object)[ok])
    x, w = x[ok], w[ok]
    mu = np.average(x, weights=w)
    z = np.bincount(psu_id, weights=w * (x - mu) / w.sum())
    v = 0.0
    for h in np.unique(strata):
        zh = z[strata == h]
        if len(zh) > 1:
            v += len(zh) / (len(zh) - 1) * ((zh - zh.mean()) ** 2).sum()
    return v
