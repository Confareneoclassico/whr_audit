"""Debugging pass of 19 December 2026: a second implementation of the
companion experiment (protocol, Section 5.3 and its table of inputs C1-C7),
written from the protocol and the rules recorded in DEVIATIONS.md, compared
run by run with whraudit.companion.

It takes the standard frame of a dataset from whraudit.microdata (the readers
are checked apart: the R recheck of the calibration found the same valid
answers in every country) and shares only experiment.level for the encoding
of the inputs. Everything else is written anew: the set of countries (at
least 300 valid answers to every question in every round used, all modes
counted), the three weightings (supplied; none; capped at the 1st and 99th
percentiles), each normalised to mean 1 within sample, round and country, the
dominant mode (the known mode with the most interviews, ties in the order
f2f, tel, web, video, sc; all interviews where no mode is known), the
weighted distribution of the answers, the transformation
f_c(x) = (exp(c x / 10) - 1) / (exp(c) - 1) (x / 10 at c = 0), the four
statistics (the median interpolated within its category, each value v
standing for [v - 1/2, v + 1/2]), the ranking and YC1-YC4.

    python3 -I debug/companion_check.py --dataset ESS --ess <folder> [--runs 20] [--seed 1]
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import kendalltau  # noqa: E402

from whraudit.experiment import level  # noqa: E402

MODE_ORDER = ["f2f", "tel", "web", "video", "sc"]


def f_c(x, c):
    x = np.asarray(x, float)
    return x / 10 if abs(c) < 1e-9 else np.expm1(c * x / 10) / np.expm1(c)


def statistic(p, values, s, c):
    """Statistic s (0 mean, 1 median, 2 share 7 or above, 3 one minus share 4
    or below) of the distribution p over values."""
    if s == 0:
        return float(p @ f_c(values, c))
    if s == 1:
        F = np.cumsum(p)
        k = int(np.argmax(F >= 0.5))
        below = F[k - 1] if k > 0 else 0.0
        return float(values[k] - 0.5 + (0.5 - below) / p[k])
    if s == 2:
        return float(p[values >= 7].sum())
    return float(1.0 - p[values <= 4].sum())


class Second:
    def __init__(self, frame, current, questions, rounds, ref_question, ref_round, values, n_modes, **_):
        self.q, self.r, self.values, self.n_modes = questions, rounds, np.asarray(values, float), n_modes
        f = frame[frame["round"].isin(rounds)].copy()
        whr_iso3 = list(current.iso3)
        counts = {c: min(int(f[(f.iso3 == c) & (f["round"] == r)][q].notna().sum()) for r in rounds for q in questions)
                  for c in whr_iso3}
        self.iso3 = [c for c in whr_iso3 if counts[c] >= 300]
        f = f[f.iso3.isin(self.iso3)]
        self.whr_rank = current.set_index("iso3").loc[self.iso3, "rank"].to_numpy(float)
        # weightings, each normalised to mean 1 within sample, round and country
        w = {0: f.weight.to_numpy(float).copy(), 1: np.ones(len(f)), 2: f.weight.to_numpy(float).copy()}
        out = {0: np.empty(len(f)), 1: np.ones(len(f)), 2: np.empty(len(f))}
        for _, idx in f.groupby(["sample", "round", "iso3"]).indices.items():
            x = w[0][idx]
            out[0][idx] = x / x.mean()
            capped = np.clip(x, np.percentile(x, 1), np.percentile(x, 99))
            out[2][idx] = capped / capped.mean()
        self.w = out
        # dominant mode of each round and country
        self.dominant = {}
        known = f[f["mode"].notna() & (f["mode"] != "unknown")]
        for key, s in known.groupby(["round", "iso3"]):
            n = s["mode"].value_counts()
            self.dominant[key] = min(n.index, key=lambda m: (-n[m], MODE_ORDER.index(m) if m in MODE_ORDER else 99, m))
        self.f = f.reset_index(drop=True)
        self.reference = np.array([self.pmf(c, ref_question, ref_round, 0, 0) @ self.values for c in self.iso3])

    def pmf(self, c, q, r, w, m):
        f = self.f
        sel = ((f.iso3 == c) & (f["round"] == r) & f[q].notna()).to_numpy()
        if m == 1 and (r, c) in self.dominant:
            sel = sel & (f["mode"] == self.dominant[(r, c)]).to_numpy()
        x, wt = f[q].to_numpy(float)[sel], self.w[w][sel]
        return np.array([wt[x == v].sum() for v in self.values]) / wt.sum()

    def run(self, u):
        q = self.q[level(u[0], len(self.q))]
        s = level(u[1], 4)
        c = -3.0 + 6.0 * u[2]
        w = level(u[3], 3)
        m = level(u[4], self.n_modes)
        r = self.r[level(u[5], len(self.r))]
        sc = np.array([statistic(self.pmf(k, q, r, w, m), self.values, s, c) for k in self.iso3])
        order = np.argsort(-sc, kind="stable")
        ranks = np.empty(len(sc))
        ranks[order] = np.arange(1, len(sc) + 1)
        n = len(sc)
        opposite = sum(1 for i in range(n) for j in range(i + 1, n)
                       if (sc[i] - sc[j]) * (self.reference[i] - self.reference[j]) < 0)
        return sc, {"YC1": kendalltau(sc, -self.whr_rank).statistic, "YC2": ranks,
                    "YC3": float(np.argmax(sc) == np.argmin(self.whr_rank)), "YC4": float(opposite)}


def compare(frame, name, runs=20, seed=1):
    from whraudit import companion, pipeline, whr
    spec = pipeline.COMPANION[name]
    current = whr.current()
    C = companion.build(frame, current, dataset=name, **spec)
    S = Second(frame, current, **spec)
    assert list(S.iso3) == list(C.iso3), (S.iso3, C.iso3)
    X = np.random.default_rng(seed).random((runs, 7))
    X[: min(4, runs), 2] = 0.5                       # c = 0, the identity of the transformation
    X[: min(4, runs), 1] = (np.arange(min(4, runs)) + 0.5) / 4    # each statistic
    ref_scores = companion.scores(C, X)
    ref = companion.run(C, X)
    rows = []
    for b, u in enumerate(X):
        sc, out = S.run(u)
        row = {"run": b, "scores": float(np.max(np.abs(sc - ref_scores[b])))}
        for o in ["YC1", "YC2", "YC3", "YC4"]:
            row[o] = float(np.max(np.abs(np.asarray(out[o], float) - np.asarray(ref[o][b], float))))
        rows.append(row)
    return pd.DataFrame(rows), len(S.iso3)


if __name__ == "__main__":
    from whraudit import microdata
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dataset", required=True, choices=["GFS", "ESS", "EVS/WVS"])
    p.add_argument("--gfs", type=Path)
    p.add_argument("--ess", type=Path)
    p.add_argument("--evs-wvs", type=Path)
    p.add_argument("--runs", type=int, default=20)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    if a.dataset == "GFS":
        frame, _ = microdata.read_all([microdata.gfs_source(a.gfs, 3)])
    elif a.dataset == "ESS":
        frame, _ = microdata.read_all(microdata.ess_sources(a.ess))
    else:
        frame, _ = microdata.read_all([microdata.evs_wvs_source(a.evs_wvs)])
    t, n = compare(frame, a.dataset, a.runs, a.seed)
    print(f"{a.dataset}: {n} countries, {len(t)} runs; largest differences:", t.drop(columns="run").max().to_dict())
    if a.save:
        t.to_csv(a.save, index=False)
