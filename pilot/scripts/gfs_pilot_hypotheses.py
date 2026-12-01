"""Exploratory pilot on the open GFS waves 1-2, run before registration and
disclosed in the protocol (Appendix A). It computes, for waves 1 and 2, the
statistics behind the confirmatory hypotheses H1-H3, which are tested on wave 3.

H1: Spearman correlation of country means, ladder (WB_TODAY) against life
    satisfaction (LIFE_SAT), same respondents, cross-sectional weights.
H2: share of pairs of countries adjacent in the ladder ranking whose weighted
    response distributions cross (neither first-order stochastically dominates),
    so that some increasing transformation of the 0-10 scale reverses their order.
H3: between-country SD of GFS-minus-WHR ladder gaps net of sampling variance
    (DerSimonian-Laird), and tau = SD / sqrt(2).

Usage: python3 -I gfs_pilot_hypotheses.py <gfs_all_countries_wave2.csv> <WHR26_Data_Figure_2.1.xlsx>
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

gfs_path, whr_path = sys.argv[1], sys.argv[2]
B = 300            # bootstrap replicates (pilot; the protocol uses 1,000 PSU-within-strata replicates)
ALPHA = 0.05       # pilot level; the confirmatory rule is Bonferroni-adjusted
rng = np.random.default_rng(20261130)
names = {1: "Argentina", 2: "Australia", 3: "Brazil", 4: "Egypt", 5: "Germany", 6: "India",
         7: "Indonesia", 8: "Israel", 9: "Japan", 10: "Kenya", 11: "Mexico", 12: "Nigeria",
         13: "Philippines", 14: "Poland", 16: "South Africa", 17: "Spain", 18: "Tanzania",
         19: "Türkiye", 20: "United Kingdom", 22: "United States", 23: "Sweden",
         24: "Hong Kong", 25: "China"}
items = ["WB_TODAY", "LIFE_SAT", "HAPPY"]
cols = ["COUNTRY"] + [f"{v}_Y{w}" for v in items for w in (1, 2)] + ["ANNUAL_WEIGHT_C1", "ANNUAL_WEIGHT_C2"]
g = pd.read_csv(gfs_path, usecols=cols, low_memory=False)
for c in cols[1:]:
    g[c] = pd.to_numeric(g[c], errors="coerce")
for v in items:
    for w in (1, 2):
        c = f"{v}_Y{w}"
        g.loc[~g[c].between(0, 10), c] = np.nan
g["country"] = g.COUNTRY.map(names)

whr = pd.read_excel(whr_path)
whr.columns = ["year", "rank", "country", "ladder", "lo", "hi"] + list(whr.columns[6:])
whr["country"] = whr.country.replace({"Hong Kong SAR of China": "Hong Kong"})
whr["se"] = (whr.hi - whr.lo) / (2 * 1.959964)


def cdf(x, w):
    p = np.bincount(x.astype(int), weights=w, minlength=11)
    return np.cumsum(p / p.sum())[:10]          # F(0..9); F(10) = 1 for all


def wmean_se(x, w):
    mu = np.average(x, weights=w)
    neff = w.sum() ** 2 / (w ** 2).sum()
    return mu, np.sqrt(np.average((x - mu) ** 2, weights=w) / neff)


for wave in (1, 2):
    wcol = f"ANNUAL_WEIGHT_C{wave}"
    data, rows = {}, []
    for c, s in g.groupby("country"):
        r = {"country": c}
        for v in items:
            m = s[f"{v}_Y{wave}"].notna() & s[wcol].notna() & (s[wcol] > 0)
            x, w = s.loc[m, f"{v}_Y{wave}"].to_numpy(), s.loc[m, wcol].to_numpy()
            r[v], r[v + "_se"] = wmean_se(x, w) if len(x) >= 300 else (np.nan, np.nan)
            if v == "WB_TODAY" and len(x) >= 300:
                data[c] = (x, w)
        rows.append(r)
    T = pd.DataFrame(rows).dropna(subset=["WB_TODAY", "LIFE_SAT"])
    rho_ls = spearmanr(T.WB_TODAY, T.LIFE_SAT)[0]
    TH = T.dropna(subset=["HAPPY"])
    rho_h = spearmanr(TH.WB_TODAY, TH.HAPPY)[0]
    print(f"\n=== wave {wave}: {len(T)} countries")
    print(f"H1 pilot: Spearman(ladder, life satisfaction) = {rho_ls:.2f}; Spearman(ladder, happiness) = {rho_h:.2f}")

    # H2: crossing of weighted CDFs for adjacent pairs in the ladder ranking
    order = T.sort_values("WB_TODAY", ascending=False).country.tolist()
    order = [c for c in order if c in data]
    F = {c: cdf(*data[c]) for c in order}
    boot = {}
    for c in order:
        x, w = data[c]
        n = len(x)
        bs = np.empty((B, 10))
        for b in range(B):
            i = rng.integers(0, n, n)
            bs[b] = cdf(x[i], w[i])
        boot[c] = bs
    sens = []
    for a, b in zip(order[:-1], order[1:]):
        d_ab = (boot[a] - boot[b]).max(axis=1)      # > 0 somewhere: a not dominating b there
        d_ba = (boot[b] - boot[a]).max(axis=1)
        lo_ab, lo_ba = np.quantile(d_ab, ALPHA / 2), np.quantile(d_ba, ALPHA / 2)
        crossing = (lo_ab > 0) and (lo_ba > 0)
        sens.append(crossing)
    allpairs = [(a, b) for i, a in enumerate(order) for b in order[i + 1:]]
    cross_all = np.mean([(F[a] - F[b]).max() > 0 and (F[b] - F[a]).max() > 0 for a, b in allpairs])
    print(f"H2 pilot: adjacent pairs whose distributions cross significantly: {sum(sens)} of {len(sens)} "
          f"({np.mean(sens):.2f}); all pairs crossing at point estimates: {cross_all:.2f}")

    # H3: DerSimonian-Laird between-country variance of GFS - WHR gaps
    yr = 2024 if wave == 1 else 2025          # WHR windows 2022-24 (WHR 2025) and 2023-25 (WHR 2026)
    W = whr[whr.year == yr][["country", "ladder", "se"]]
    M = T.merge(W, on="country", how="inner")
    d = (M.WB_TODAY - M.ladder).to_numpy()
    v = (M.WB_TODAY_se ** 2 + M.se ** 2).to_numpy()
    for label, mask in [("all", np.ones(len(M), bool)),
                        ("high income w/o Hong Kong", M.country.isin(
                            ["Sweden", "Israel", "Australia", "Germany", "United States", "Poland",
                             "United Kingdom", "Spain", "Japan"]).to_numpy())]:
        dd, vv = d[mask], v[mask]
        wi = 1 / vv
        mu = (wi * dd).sum() / wi.sum()
        Q = (wi * (dd - mu) ** 2).sum()
        k = len(dd)
        s2 = max(0.0, (Q - (k - 1)) / (wi.sum() - (wi ** 2).sum() / wi.sum()))
        print(f"H3 pilot ({label}, k={k}): between-country SD of gaps {np.sqrt(s2):.2f}, "
              f"tau = SD/sqrt(2) = {np.sqrt(s2 / 2):.2f}, mean gap {dd.mean():+.2f}")
