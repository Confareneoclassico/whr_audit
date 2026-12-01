"""Pilot audit of WHR 2026 Figure 2.1 data (public file).

Usage: python3 -I pilot.py <path to WHR26_Data_Figure_2.1.xlsx>
"""
import sys
import math
import itertools
import numpy as np
import pandas as pd

path = sys.argv[1]
df = pd.read_excel(path)
df.columns = ["year", "rank", "country", "ladder", "lo", "hi",
              "e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr", "dyst_res"]
d = df[df.year == 2025].copy().sort_values("rank").reset_index(drop=True)
print("countries ranked in 2025 (WHR 2026):", len(d))

E = ["e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr"]
names = {"e_gdp": "log GDP", "e_ss": "social support", "e_hle": "healthy life exp.",
         "e_free": "freedom", "e_gen": "generosity", "e_corr": "corruption"}
beta = {"e_gdp": 0.297, "e_ss": 2.82, "e_hle": 0.035, "e_free": 1.546,
        "e_gen": 0.339, "e_corr": -0.662}   # WHR 2026 Table 2.1, col. 1
DYST = 1.16

# ---------------------------------------------------------------- checks
ident = d.ladder - d[E].sum(axis=1) - d.dyst_res
print("identity ladder = sum(E) + dystopia+residual: max abs dev %.4f" % ident.abs().max())
print("missing factor data:", d[E].isna().any(axis=1).sum(), "countries")
print("\nminimum contribution among ranked countries (0 would mean the Dystopia value is a ranked country):")
for k in E:
    i = d[k].idxmin()
    print("  %-18s min %.3f (%s), implied gap of the lowest ranked country to Dystopia: %.2f units"
          % (names[k], d.loc[i, k], d.loc[i, "country"], d.loc[i, k] / abs(beta[k])))

# ------------------------------------------- P1 sampling-only rank intervals
rng = np.random.default_rng(20261129)
se = (d.hi - d.lo).to_numpy() / (2 * 1.959964)
mu = d.ladder.to_numpy()
n = len(d)


def rank_sim(tau, R=20000, chunk=2000):
    """Rank distribution under sampling error plus country-specific
    non-sampling error N(0, tau^2), independent across countries."""
    counts = np.zeros(n * n, dtype=np.int64)   # counts[i*n + r] = times country i at rank r
    sd = np.sqrt(se ** 2 + tau ** 2)
    offs = (np.arange(n) * n)[None, :]
    for _ in range(R // chunk):
        draw = mu + sd * rng.standard_normal((chunk, n))
        ranks = (-draw).argsort(axis=1).argsort(axis=1)  # 0-based
        counts += np.bincount((offs + ranks).ravel(), minlength=n * n)
    return counts.reshape(n, n) / R


def interval(p_row, lo=0.025, hi=0.975):
    c = np.cumsum(p_row)
    return int(np.searchsorted(c, lo) + 1), int(np.searchsorted(c, hi) + 1)


published = {"Finland": "1-1", "Iceland": "2-4", "Denmark": "2-4", "Costa Rica": "2-4",
             "Sweden": "5-8", "Norway": "5-8", "Netherlands": "5-8", "Israel": "5-9",
             "Luxembourg": "8-17", "Switzerland": "9-19"}
P0 = rank_sim(0.0)
print("\nP1. sampling only (SE from the whiskers), 95% rank interval vs WHR published:")
for i in range(10):
    a, b = interval(P0[i])
    print("  %2d %-12s %.3f  SE %.3f  sim %d-%d  published %s"
          % (i + 1, d.country[i], mu[i], se[i], a, b, published[d.country[i]]))
print("  P(Finland first) = %.4f" % P0[0, 0])
print("  lead of Finland over 2nd: %.3f = %.1f x the SE of the difference"
      % (mu[0] - mu[1], (mu[0] - mu[1]) / np.hypot(se[0], se[1])))

# ---------------------------------- P2 adding non-sampling error of size tau
print("\nP2. adding independent country-specific non-sampling error N(0, tau^2):")
print("  tau   P(FIN 1st)  FIN 95%  ISL 95%  CRI 95%  SWE 95%  mean width top-10")
icr = d.index[d.country == "Costa Rica"][0]
isl = d.index[d.country == "Iceland"][0]
swe = d.index[d.country == "Sweden"][0]
for tau in [0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
    P = P0 if tau == 0 else rank_sim(tau)
    w = np.mean([np.subtract(*interval(P[i])[::-1]) + 1 for i in range(10)])
    f = interval(P[0]); s = interval(P[isl]); c = interval(P[icr]); sw = interval(P[swe])
    print("  %.2f  %.3f       %d-%d     %d-%d     %d-%d     %d-%d     %.1f"
          % (tau, P[0, 0], *f, *s, *c, *sw, w))

# -------------------------------------------- P3 residual: the unexplained bar
d["resid"] = d.dyst_res - DYST
latam = ["Argentina", "Bolivia", "Brazil", "Chile", "Colombia", "Costa Rica",
         "Dominican Republic", "Ecuador", "El Salvador", "Guatemala", "Honduras",
         "Jamaica", "Mexico", "Nicaragua", "Panama", "Paraguay", "Peru", "Uruguay",
         "Venezuela"]
eastasia = ["Japan", "South Korea", "China", "Taiwan Province of China",
            "Hong Kong SAR of China", "Mongolia"]
print("\nP3. residual = (Dystopia + residual) - 1.16")
print("  mean residual Latin America (%d found): %.2f" %
      (d.country.isin(latam).sum(), d.resid[d.country.isin(latam)].mean()))
print("  mean residual East Asia (%d found): %.2f  [%s]" %
      (d.country.isin(eastasia).sum(), d.resid[d.country.isin(eastasia)].mean(),
       ", ".join(d.country[d.country.isin(eastasia)])))
print("  mean residual rest: %.2f" % d.resid[~d.country.isin(latam + eastasia)].mean())
print("  largest positive residuals:",
      ", ".join("%s %.2f" % t for t in d.nlargest(8, "resid")[["country", "resid"]].itertuples(index=False)))
print("  largest negative residuals:",
      ", ".join("%s %.2f" % t for t in d.nsmallest(8, "resid")[["country", "resid"]].itertuples(index=False)))
for c in ["Finland", "Costa Rica", "Mexico", "Japan"]:
    r = d[d.country == c].iloc[0]
    print("  %-10s ladder %.3f  predicted %.3f  residual %+.3f  (%.0f%% of the ladder unexplained)"
          % (c, r.ladder, r.ladder - r.resid, r.resid, 100 * r.resid / r.ladder))

# ----------------------------------------------------- P4 baseline dependence
print("\nP4. Finland's bars against three baselines (share of the explained gap):")
for c in ["Finland", "Costa Rica"]:
    r = d[d.country == c].iloc[0]
    out = []
    for label, base in [("Dystopia", 0.0), ("world mean", d[E].mean()), ("world median", d[E].median())]:
        g = r[E] - base
        out.append((label, g, g / g.sum()))
    print("  " + c)
    print("    %-18s %18s %18s %18s" % ("factor", "vs Dystopia", "vs world mean", "vs median"))
    for k in E:
        print("    %-18s %8.3f (%4.0f%%)  %8.3f (%4.0f%%)  %8.3f (%4.0f%%)"
              % (names[k], out[0][1][k], 100 * out[0][2][k], out[1][1][k], 100 * out[1][2][k],
                 out[2][1][k], 100 * out[2][2][k]))
    for lab, g, s in out:
        print("    order vs %-11s: %s" % (lab, " > ".join(names[k] for k in g.sort_values(ascending=False).index)))

# --------------------------- P5 variance-based importance with dependent inputs
dd = d.dropna(subset=E).reset_index(drop=True)
assert dd.country[0] == "Finland"
n = len(dd)
print("\n(P5-P6 use the %d countries with all six factors)" % n)
X = pd.DataFrame({k: dd[k] / beta[k] for k in E})          # covariates up to a shift
y = dd.ladder.to_numpy()
Xc = (X - X.mean()).to_numpy()
b = np.array([beta[k] for k in E])
S = np.cov(Xc, rowvar=False)
yhat = Xc @ b
print("\nP5. importance of the six factors for cross-country variance (2023-25, WHR betas)")
print("  corr(log GDP, HLE) %.2f, corr(log GDP, social support) %.2f, corr(HLE, social support) %.2f"
      % (np.corrcoef(X.e_gdp, X.e_hle)[0, 1], np.corrcoef(X.e_gdp, X.e_ss)[0, 1],
         np.corrcoef(X.e_hle, X.e_ss)[0, 1]))
idx = range(6)


def vexp(sub):
    """Var(E[f(X)|X_sub]) for linear f under a Gaussian approximation of X."""
    sub = list(sub)
    if not sub:
        return 0.0
    Sss = S[np.ix_(sub, sub)]
    Sas = S[:, sub]
    return float(b @ Sas @ np.linalg.solve(Sss, Sas.T) @ b)


def r2(sub):
    sub = list(sub)
    if not sub:
        return 0.0
    A = np.column_stack([np.ones(n), Xc[:, sub]])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ coef
    return 1 - res.var() / y.var()


def shapley(val):
    phi = np.zeros(6)
    for k in idx:
        others = [j for j in idx if j != k]
        for m in range(6):
            for T in itertools.combinations(others, m):
                wgt = math.factorial(m) * math.factorial(5 - m) / math.factorial(6)
                phi[k] += wgt * (val(T + (k,)) - val(T))
    return phi


vt = vexp(idx)
sh = shapley(vexp) / vt
lmg = shapley(r2)
mean_bar = dd[E].mean() / dd[E].mean().sum()
first = np.array([vexp((k,)) for k in idx]) / vt
total = np.array([vt - vexp([j for j in idx if j != k]) for k in idx]) / vt
print("  %-18s %10s %10s %10s %10s %12s" % ("factor", "mean bar", "first-ord", "total", "Shapley", "LMG (R2)"))
for j, k in enumerate(E):
    print("  %-18s %9.0f%% %9.0f%% %9.0f%% %9.0f%% %11.3f"
          % (names[k], 100 * mean_bar[k], 100 * first[j], 100 * total[j], 100 * sh[j], lmg[j]))
print("  R2 of all six on the 2023-25 cross-section: %.3f (LMG sum %.3f)" % (r2(idx), lmg.sum()))

# -------------------- P6 specification fork: which regressors enter the model
print("\nP6. Finland's 'explained by' (vs Dystopia) when the cross-section is re-estimated")
print("    on every subset of the six regressors containing the factor (OLS, %d countries)" % n)
rows = []
for m in range(1, 7):
    for T in itertools.combinations(idx, m):
        A = np.column_stack([np.ones(n), X.to_numpy()[:, list(T)]])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        for jj, k in enumerate(T):
            rows.append((E[k], coef[jj + 1], coef[jj + 1] * X.iloc[0, k]))
R = pd.DataFrame(rows, columns=["k", "coef", "fin"])
fin_whr = dd.iloc[0]
for k in E:
    s = R[R.k == k]
    print("  %-18s WHR bar %.3f | re-estimated: min %.3f, median %.3f, max %.3f over %d specs"
          % (names[k], fin_whr[k], s.fin.min(), s.fin.median(), s.fin.max(), len(s)))
full = R.groupby("k").size()
A = np.column_stack([np.ones(n), X.to_numpy()])
coef, *_ = np.linalg.lstsq(A, y, rcond=None)
print("  all six, 2023-25 cross-section betas:",
      ", ".join("%s %.3f" % (names[k], c) for k, c in zip(E, coef[1:])))
print("  WHR pooled 2005-2025 betas:            ",
      ", ".join("%s %.3f" % (names[k], beta[k]) for k in E))

# ------------------------------------------------ P7 rank history of the top
print("\nP7. rank history (WHR edition = data year + 1)")
for c in ["Finland", "Denmark", "Iceland", "Costa Rica", "Mexico", "Israel"]:
    h = df[df.country == c].sort_values("year")[["year", "rank"]]
    print("  %-11s" % c, " ".join("%d:%d" % (y + 1, r) for y, r in h.itertuples(index=False)))
