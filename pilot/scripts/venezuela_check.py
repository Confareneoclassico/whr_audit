"""Leverage of the Venezuela GDP datum in the 2023-25 cross-section, the
decomposition with a corrected anchor, and a finer tau grid for Finland.
Usage: python3 -I venezuela_check.py <xlsx>"""
import sys
import numpy as np
import pandas as pd

df = pd.read_excel(sys.argv[1])
df.columns = ["year", "rank", "country", "ladder", "lo", "hi",
              "e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr", "dyst_res"]
E = ["e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr"]
beta = np.array([0.297, 2.82, 0.035, 1.546, 0.339, -0.662])
d = df[df.year == 2025].dropna(subset=E).reset_index(drop=True)
X = d[E].to_numpy() / beta
y = d.ladder.to_numpy()
iv = d.index[d.country == "Venezuela"][0]


def ols(X, y):
    A = np.column_stack([np.ones(len(y)), X])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ c
    H = A @ np.linalg.pinv(A.T @ A) @ A.T
    h = np.diag(H)
    p = A.shape[1]
    s2 = res @ res / (len(y) - p)
    cook = res ** 2 / (p * s2) * h / (1 - h) ** 2
    return c, h, cook


nm = ["GDP", "soc.sup", "HLE", "freedom", "generos", "corrupt"]
c0, h0, cook0 = ols(X, y)
print("cross-section OLS, all 145:          ", " ".join("%s %.3f" % t for t in zip(nm, c0[1:])))
print("  Venezuela leverage h = %.3f (mean %.3f), Cook's D = %.3f (rank %d of %d)"
      % (h0[iv], h0.mean(), cook0[iv], (cook0 > cook0[iv]).sum() + 1, len(y)))
m = np.ones(len(y), bool); m[iv] = False
c1, _, _ = ols(X[m], y[m])
print("cross-section OLS, without Venezuela:", " ".join("%s %.3f" % t for t in zip(nm, c1[1:])))
Xf = X.copy(); Xf[iv, 0] = np.log(8000 / 89)   # IMF-order PPP level instead of $89
c2, _, _ = ols(Xf, y)
print("cross-section OLS, VEN GDP ~ $8,000:  ", " ".join("%s %.3f" % t for t in zip(nm, c2[1:])))

# Decomposition with Yemen ($917) as the GDP floor instead of Venezuela ($89)
shift = 0.297 * np.log(917 / 89)
print("\nmoving the GDP anchor from $89 to $917 shifts every GDP bar by %.3f and Dystopia to %.2f"
      % (shift, 1.16 + shift))
avg = {"GDP": 1.54, "social support": 1.2, "HLE": 0.61, "freedom": 0.88,
       "generosity": 0.11, "corruption": 0.15}      # WHR 2026 SA, Table 20
tot = sum(avg.values())
alt = dict(avg); alt["GDP"] -= shift
tot2 = sum(alt.values())
print("average country vs Dystopia (SA Table 20), share of explained excess:")
for k in avg:
    print("  %-15s WHR %.2f (%2.0f%%)  ->  %.2f (%2.0f%%)" % (k, avg[k], 100 * avg[k] / tot,
                                                         alt[k], 100 * alt[k] / tot2))
cnt = (d.e_gdp - shift < d[["e_ss", "e_hle", "e_free", "e_gen", "e_corr"]].max(axis=1)).sum()
cnt0 = (d.e_gdp < d[["e_ss", "e_hle", "e_free", "e_gen", "e_corr"]].max(axis=1)).sum()
print("countries whose largest bar is NOT GDP: WHR %d of %d, corrected anchor %d of %d"
      % (cnt0, len(d), cnt, len(d)))
top = d.nsmallest(20, "rank")
cntt = (top.e_gdp - shift >= top[["e_ss", "e_hle", "e_free", "e_gen", "e_corr"]].max(axis=1)).sum()
cntt0 = (top.e_gdp >= top[["e_ss", "e_hle", "e_free", "e_gen", "e_corr"]].max(axis=1)).sum()
print("top 20 countries whose largest bar IS GDP: WHR %d, corrected anchor %d" % (cntt0, cntt))

# Finer tau grid for Finland
dd = df[df.year == 2025].sort_values("rank").reset_index(drop=True)
mu = dd.ladder.to_numpy(); se = (dd.hi - dd.lo).to_numpy() / (2 * 1.959964)
rng = np.random.default_rng(1)
print("\nP(Finland first) under sampling + N(0, tau^2) country error:")
for tau in [0.04, 0.06, 0.08, 0.10, 0.12]:
    draw = mu + np.sqrt(se ** 2 + tau ** 2) * rng.standard_normal((200000, len(mu)))
    print("  tau %.2f: %.3f" % (tau, (draw.argmax(axis=1) == 0).mean()))
