"""Pilot: P(Finland first) and Finland's 95% rank interval in the WHR 2026 when an
independent country-level error with the pilot's tau estimates is added to the
sampling error (high-income tau from the GFS-minus-WHR gaps of waves 1 and 2,
Hong Kong excluded, and the all-country value). Run on 30 November 2026.

Usage: python3 -I tau_calibrated_preview.py <WHR26_Data_Figure_2.1.xlsx>
"""
import sys
import numpy as np
import pandas as pd

df = pd.read_excel(sys.argv[1])
df.columns = ["year", "rank", "country", "ladder", "lo", "hi"] + list(df.columns[6:])
d = df[df.year == 2025].sort_values("rank").reset_index(drop=True)
mu = d.ladder.to_numpy()
se = (d.hi - d.lo).to_numpy() / (2 * 1.959964)
# high-income GFS-minus-WHR gaps (wave 1 against WHR 2022-24, wave 2 against WHR 2023-25)
w1 = {"Sweden": -0.14, "Israel": 0.10, "Australia": -0.19, "Germany": -0.01, "United States": 0.22,
      "Poland": 0.45, "United Kingdom": -0.17, "Spain": 0.20, "Japan": -0.23}
w2 = {"Sweden": 6.73 - 7.26, "Israel": 7.19 - 7.19, "Australia": 6.78 - 6.92, "Germany": 6.49 - 6.88,
      "United States": 6.75 - 6.82, "Poland": 7.43 - 6.77, "United Kingdom": 6.35 - 6.69,
      "Spain": 6.50 - 6.54, "Japan": 5.57 - 6.13}
for lab, v in [("wave 1", w1), ("wave 2", w2)]:
    a = np.array(list(v.values()))
    print("high-income GFS-WHR gap %s: mean %+.2f SD %.2f -> tau %.2f"
          % (lab, a.mean(), a.std(ddof=1), a.std(ddof=1) / np.sqrt(2)))
rng = np.random.default_rng(7)
for tau in [0.16, 0.27, 0.37]:
    draw = mu + np.sqrt(se ** 2 + tau ** 2) * rng.standard_normal((100000, len(mu)))
    fin = (-draw).argsort(axis=1).argsort(axis=1)[:, 0] + 1
    lo, hi = np.percentile(fin, [2.5, 97.5])
    print("tau %.2f: P(Finland first) %.2f, Finland 95%% rank interval %d-%d" % (tau, (fin == 1).mean(), lo, hi))
