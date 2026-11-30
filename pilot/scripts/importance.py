"""Factor importance under different notions, with Venezuela's GDP as published
and with an IMF-order value. Usage: python3 -I importance.py <xlsx>"""
import sys
import math
import itertools
import numpy as np
import pandas as pd

df = pd.read_excel(sys.argv[1])
df.columns = ["year", "rank", "country", "ladder", "lo", "hi",
              "e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr", "dyst_res"]
E = ["e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr"]
nm = ["GDP", "social support", "HLE", "freedom", "generosity", "corruption"]
b = np.array([0.297, 2.82, 0.035, 1.546, 0.339, -0.662])
d = df[df.year == 2025].dropna(subset=E).reset_index(drop=True)
iv = d.index[d.country == "Venezuela"][0]
y = d.ladder.to_numpy()


def run(X, label):
    Xc = X - X.mean(axis=0)
    S = np.cov(Xc, rowvar=False)
    n = len(y)

    def vexp(sub):
        sub = list(sub)
        if not sub:
            return 0.0
        Sas = S[:, sub]
        return float(b @ Sas @ np.linalg.solve(S[np.ix_(sub, sub)], Sas.T) @ b)

    def r2(sub):
        sub = list(sub)
        if not sub:
            return 0.0
        A = np.column_stack([np.ones(n), Xc[:, sub]])
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        return 1 - (y - A @ c).var() / y.var()

    def shap(val):
        phi = np.zeros(6)
        for k in range(6):
            o = [j for j in range(6) if j != k]
            for m in range(6):
                w = math.factorial(m) * math.factorial(5 - m) / math.factorial(6)
                for T in itertools.combinations(o, m):
                    phi[k] += w * (val(T + (k,)) - val(T))
        return phi

    vt = vexp(range(6))
    first = np.array([vexp((k,)) for k in range(6)]) / vt
    total = np.array([vt - vexp([j for j in range(6) if j != k]) for k in range(6)]) / vt
    sh = shap(vexp) / vt
    lmg = shap(r2)
    contrib = X * b          # bars vs the floor of each column
    contrib = contrib - contrib.min(axis=0)
    bar = contrib.mean(axis=0) / contrib.mean(axis=0).sum()
    print("\n" + label)
    print("  sum of first-order %.2f, sum of total %.2f" % (first.sum(), total.sum()))
    print("  %-15s %9s %9s %9s" % ("factor", "mean bar", "Shapley", "LMG/R2"))
    for j in range(6):
        print("  %-15s %8.0f%% %8.0f%% %8.0f%%" % (nm[j], 100 * bar[j], 100 * sh[j], 100 * lmg[j] / lmg.sum()))
    for lab, v in [("mean bar", bar), ("Shapley", sh), ("LMG", lmg)]:
        print("  order by %-9s" % lab, " > ".join(nm[j] for j in np.argsort(-v)))


X = d[E].to_numpy() / b
run(X, "Venezuela GDP as published ($89)")
X2 = X.copy(); X2[iv, 0] = np.log(8000 / 89)
run(X2, "Venezuela GDP at an IMF-order value (~$8,000)")
