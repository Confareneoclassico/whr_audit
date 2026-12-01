"""Pilot: the size of the country-level error tau at which P(Finland first) in the
WHR 2026 falls below 0.99, 0.95, 0.90 and 0.80, with the error added independently
to the sampling error as in pilot.py. Common random numbers across the grid of tau,
so the curve is monotone up to Monte Carlo error. Run on 1 December 2026.

Usage: python3 -I tau_thresholds.py <WHR26_Data_Figure_2.1.xlsx>
"""
import sys
import numpy as np
import pandas as pd

df = pd.read_excel(sys.argv[1])
df.columns = ["year", "rank", "country", "ladder", "lo", "hi"] + list(df.columns[6:])
d = df[df.year == 2025].sort_values("rank").reset_index(drop=True)
assert d.country[0] == "Finland"
mu = d.ladder.to_numpy()
se = (d.hi - d.lo).to_numpy() / (2 * 1.959964)
rng = np.random.default_rng(20261201)
z = rng.standard_normal((100000, len(mu)))
grid = np.round(np.arange(0.0, 0.2001, 0.0025), 4)
p = []
for tau in grid:
    draw = mu + np.sqrt(se ** 2 + tau ** 2) * z
    p.append((draw[:, 0] > draw[:, 1:].max(axis=1)).mean())
p = np.array(p)
for tau, pr in zip(grid, p):
    if abs(tau * 100 - round(tau * 100)) < 1e-9:
        print("tau %.2f: P(Finland first) %.3f" % (tau, pr))
for target in [0.99, 0.95, 0.90, 0.80]:
    i = int(np.argmax(p < target))
    t = grid[i - 1] + (p[i - 1] - target) / (p[i - 1] - p[i]) * (grid[i] - grid[i - 1])
    print("P(Finland first) falls below %.2f at tau of about %.3f" % (target, t))
