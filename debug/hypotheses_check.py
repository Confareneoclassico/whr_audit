"""Debugging pass of 19 December 2026: the five confirmatory hypotheses
rechecked with code written apart from whraudit.hypotheses and
whraudit.survey, from the protocol (Section 7).

H1 and H2 from the standard frame of GFS wave 3: weighted country means and
answer distributions of the countries with at least 300 valid answers
(missing answers dropped item by item); Spearman's rho, Kendall's tau-b and
the top-down correlation of Iman and Conover (1987),
(sum S(R_i) S(Q_i) - n) / (n - S(1)) with the Savage scores
S(i) = sum_{j=i..n} 1/j; for the pairs adjacent in the ladder ranking,
max_k [F_a(k) - F_b(k)] and max_k [F_b(k) - F_a(k)] over the answers 0 to 9.
The intervals come from a separate implementation of the Rao-Wu bootstrap of
PSUs within strata, with the rules of the protocol and of the survey module's
documentation (a respondent without a PSU is a PSU of its own; respondents
without a stratum form one stratum; strata with a single PSU are pooled, and
a pool of one PSU keeps its weights), drawn with other seeds: point
estimates must agree exactly, bounds within Monte Carlo error, which the
spread between seeds measures.

H4 from the stored outputs Y2 on A and B (a fresh bootstrap of the base
rows), and H5 from the stored bootstrap replicates of the total-order
indices of Y1 (exactly). H3 is rechecked in R (metafor).

    python3 -I debug/hypotheses_check.py --out <output folder> [--gfs <GFS file>] [--seeds 3]
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import kendalltau, spearmanr  # noqa: E402

LEVEL = 0.99
LO, HI = 100 * (1 - LEVEL) / 2, 100 * (1 + LEVEL) / 2
VALUES = np.arange(11.0)


# ------------------------------------------------------------------ statistics
def top_down(x, y):
    n = len(x)
    S = np.cumsum(1.0 / np.arange(n, 0, -1))[::-1]           # S[i - 1] = sum_{j=i..n} 1/j
    sx, sy = np.empty(n), np.empty(n)
    sx[np.argsort(-np.asarray(x), kind="stable")] = S
    sy[np.argsort(-np.asarray(y), kind="stable")] = S
    return float((sx @ sy - n) / (n - S[0]))


def correlations(x, y):
    return [spearmanr(x, y).statistic, kendalltau(x, y).statistic, top_down(x, y)]


# ------------------------------------------------------------------ bootstrap
def psu_strata(stratum, psu):
    s = pd.Series(stratum, dtype=object).where(pd.notna(stratum), "<no stratum>").astype(str).to_numpy()
    p = pd.Series(psu, dtype=object)
    own = p.isna().to_numpy()
    p = p.astype(str).to_numpy()
    p[own] = np.char.add("<own ", np.arange(len(p))[own].astype(str))
    key = np.char.add(np.char.add(s.astype(str), "|"), p.astype(str))
    psus, psu_of = np.unique(key, return_inverse=True)
    st_of_psu = np.array([k.split("|", 1)[0] for k in psus])
    names, st_idx = np.unique(st_of_psu, return_inverse=True)
    size = np.bincount(st_idx)
    st_idx = np.where(size[st_idx] == 1, -1, st_idx)            # single-PSU strata pooled
    return psu_of, st_idx


def multipliers(st_idx, R, rng):
    m = np.ones((R, len(st_idx)))
    for h in np.unique(st_idx):
        g = np.flatnonzero(st_idx == h)
        if len(g) > 1:
            m[:, g] = rng.multinomial(len(g) - 1, np.full(len(g), 1 / len(g)), size=R) * len(g) / (len(g) - 1)
    return m


def country_distributions(f, questions, R, rng):
    """Weighted distributions over 0..10 of each question: (R + 1, J, 11),
    the full sample first, and the valid answers."""
    psu_of, st_idx = psu_strata(f.stratum.to_numpy(object), f.psu.to_numpy(object))
    M = np.vstack([np.ones(len(st_idx)), multipliers(st_idx, R, rng)])
    out = np.empty((R + 1, len(questions), 11))
    n = []
    for j, q in enumerate(questions):
        x = f[q].to_numpy(float)
        ok = ~np.isnan(x)
        n.append(int(ok.sum()))
        T = np.zeros((len(st_idx), 11))
        np.add.at(T, (psu_of[ok], x[ok].astype(int)), f.weight.to_numpy(float)[ok])
        D = M @ T
        out[:, j] = D / D.sum(axis=1, keepdims=True)
    return out, n


def h1_h2(frame, R=2000, seed=1, min_answers=300):
    f = frame[frame["round"] == 3]
    dist, ok = {}, []
    rng = np.random.default_rng(seed)
    for c, s in f.groupby("iso3", sort=True):
        d, n = country_distributions(s, ["ladder", "lifesat"], R, rng)
        dist[c] = d
        if min(n) >= min_answers:
            ok.append(c)
    mean = {c: dist[c] @ VALUES for c in ok}                     # (R + 1, 2)
    lad = np.array([mean[c][:, 0] for c in ok])                   # (n, R + 1)
    ls = np.array([mean[c][:, 1] for c in ok])
    reps = np.array([correlations(lad[:, r], ls[:, r]) for r in range(R + 1)])
    h1 = {"countries": ok, "point": reps[0], "lo": np.percentile(reps[1:], LO, axis=0),
          "hi": np.percentile(reps[1:], HI, axis=0)}
    order = sorted(ok, key=lambda c: -mean[c][0, 0])
    pairs = []
    for a, b in zip(order[:-1], order[1:], strict=True):
        Fa, Fb = np.cumsum(dist[a][:, 0], axis=1)[:, :10], np.cumsum(dist[b][:, 0], axis=1)[:, :10]
        dab, dba = (Fa - Fb).max(axis=1), (Fb - Fa).max(axis=1)
        pairs.append({"pair": [a, b], "max_ab": dab[0], "max_ba": dba[0], "lo_ab": np.percentile(dab[1:], LO),
                      "lo_ba": np.percentile(dba[1:], LO)})
    return h1, {"order": order, "pairs": pairs}


# ------------------------------------------------------------------ H4, H5
def h4(out, R=2000, seed=1, chunk=100):
    Z = np.load(Path(out) / "experiment" / "outputs_AB.npz")
    y = np.asarray(Z["Y2"][0], float) + np.asarray(Z["Y2"][1], float)    # per base row, A and B
    N = len(y)
    rng = np.random.default_rng(seed)
    reps = np.concatenate([y[rng.integers(0, N, (min(chunk, R - s), N))].sum(axis=1) / (2 * N)
                           for s in range(0, R, chunk)])
    return {"point": y.sum() / (2 * N), "lo": np.percentile(reps, LO), "hi": np.percentile(reps, HI)}


def h5(out):
    z = np.load(Path(out) / "experiment" / "indices.npz")
    point, reps = z["Y1|ST|point"], z["Y1|ST|reps"]
    diff = reps[:, 1:8].max(axis=1) - reps[:, 0]
    return {"point": float(point[1:8].max() - point[0]), "lo": np.percentile(diff, LO), "hi": np.percentile(diff, HI),
            "largest_input": 1 + int(np.argmax(point[1:8]))}


def report(out, frame=None, seeds=3):
    saved = json.loads((Path(out) / "hypotheses.json").read_text())
    rows = []
    for s in range(seeds):
        r = h4(out, seed=100 + s)
        rows += [{"hypothesis": "H4", "seed": s, "quantity": k, "recomputed": r[k], "saved": saved["H4"][k]}
                 for k in ["point", "lo", "hi"]]
    r = h5(out)
    rows += [{"hypothesis": "H5", "seed": 0, "quantity": k, "recomputed": r[k], "saved": saved["H5"][k]}
             for k in ["point", "lo", "hi", "largest_input"]]
    if frame is not None:
        for s in range(seeds):
            a, b = h1_h2(frame, seed=200 + s)
            assert a["countries"] == saved["H1"]["countries"], (a["countries"], saved["H1"]["countries"])
            for i, st in enumerate(saved["H1"]["statistics"]):
                rows += [{"hypothesis": "H1", "seed": s, "quantity": f"{st} {k}", "recomputed": a[k][i],
                          "saved": saved["H1"][k][i]} for k in ["point", "lo", "hi"]]
            assert b["order"] == saved["H2"]["order"]
            for p, q in zip(b["pairs"], saved["H2"]["pairs"], strict=True):
                assert p["pair"] == q["pair"]
                rows += [{"hypothesis": "H2", "seed": s, "quantity": f"{'-'.join(p['pair'])} {k}",
                          "recomputed": p[k], "saved": q[k]} for k in ["max_ab", "max_ba", "lo_ab", "lo_ba"]]
    t = pd.DataFrame(rows)
    t["diff"] = t.recomputed - t.saved
    return t


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--gfs", type=Path)
    p.add_argument("--seeds", type=int, default=3)
    p.add_argument("--save", type=Path)
    a = p.parse_args()
    frame = None
    if a.gfs:
        from whraudit import microdata
        frame, _ = microdata.read_all([microdata.gfs_source(a.gfs, 3)])
    t = report(a.out, frame, a.seeds)
    pd.set_option("display.width", 200)
    print(t.groupby(["hypothesis", "quantity"])["diff"].agg(["min", "max"]).to_string())
    if a.save:
        t.to_csv(a.save, index=False)
