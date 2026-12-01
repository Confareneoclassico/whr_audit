"""Same question, same fieldwork firm, different survey design: GFS (Gallup for
Baylor/Harvard, open waves 1-2) against the WHR's Gallup World Poll ladder.
Gives a first empirical handle on the country-level non-sampling error (tau).

Usage: python3 -I gfs_vs_whr.py <gfs_all_countries_wave2.csv> <WHR26_Data_Figure_2.1.xlsx>
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

gfs_path, whr_path = sys.argv[1], sys.argv[2]
names = {1: "Argentina", 2: "Australia", 3: "Brazil", 4: "Egypt", 5: "Germany", 6: "India",
         7: "Indonesia", 8: "Israel", 9: "Japan", 10: "Kenya", 11: "Mexico", 12: "Nigeria",
         13: "Philippines", 14: "Poland", 16: "South Africa", 17: "Spain", 18: "Tanzania",
         19: "Türkiye", 20: "United Kingdom", 22: "United States", 23: "Sweden",
         24: "Hong Kong", 25: "China"}
cols = ["COUNTRY", "MODE_ANNUAL", "DOI_ANNUAL_Y1", "DOI_ANNUAL_Y2", "WB_TODAY_Y1", "WB_TODAY_Y2",
        "LIFE_SAT_Y1", "LIFE_SAT_Y2", "ANNUAL_WEIGHT_C1", "ANNUAL_WEIGHT_C2"]
g = pd.read_csv(gfs_path, usecols=cols, low_memory=False)
for c in cols[4:]:
    g[c] = pd.to_numeric(g[c], errors="coerce")
for c in ["WB_TODAY_Y1", "WB_TODAY_Y2", "LIFE_SAT_Y1", "LIFE_SAT_Y2"]:
    g.loc[~g[c].between(0, 10), c] = np.nan
g["country"] = g.COUNTRY.map(names)


def wmean(x, w):
    m = x.notna() & w.notna() & (w > 0)
    x, w = x[m], w[m]
    if len(x) < 30:
        return np.nan, np.nan, 0
    mu = np.average(x, weights=w)
    neff = w.sum() ** 2 / (w ** 2).sum()
    se = np.sqrt(np.average((x - mu) ** 2, weights=w) / neff)
    return mu, se, len(x)


rows = []
for c, s in g.groupby("country"):
    r = {"country": c}
    for y, wcol in [("1", "ANNUAL_WEIGHT_C1"), ("2", "ANNUAL_WEIGHT_C2")]:
        r["cl" + y], r["cl_se" + y], r["n" + y] = wmean(s["WB_TODAY_Y" + y], s[wcol])
        r["ls" + y], _, _ = wmean(s["LIFE_SAT_Y" + y], s[wcol])
        yrs = pd.to_datetime(s["DOI_ANNUAL_Y" + y], errors="coerce").dt.year.dropna()
        r["years" + y] = "%d-%d" % (yrs.min(), yrs.max()) if len(yrs) else ""
    m = s.MODE_ANNUAL.value_counts(normalize=True)
    r["mode"] = "/".join("%s %.0f%%" % ({1: "CAPI", 2: "CATI", 3: "CAWI"}[k], 100 * v)
                         for k, v in m.items() if v > 0.02)
    rows.append(r)
G = pd.DataFrame(rows)

w = pd.read_excel(whr_path)
w.columns = ["year", "rank", "country", "ladder", "lo", "hi"] + list(w.columns[6:])
w["country"] = w.country.replace({"Hong Kong SAR of China": "Hong Kong", "Turkiye": "Türkiye",
                                   "Türkiye": "Türkiye", "State of Palestine": "Palestine"})
for yr, lab in [(2024, "whr25"), (2025, "whr26")]:   # windows 2022-24 and 2023-25
    G = G.merge(w[w.year == yr][["country", "ladder", "rank"]].rename(
        columns={"ladder": lab, "rank": lab + "_rank"}), on="country", how="left")

pd.set_option("display.width", 220)
show = G[["country", "years1", "n1", "cl1", "ls1", "years2", "n2", "cl2", "ls2", "whr25", "whr26", "mode"]]
print(show.round(2).sort_values("whr26", ascending=False).to_string(index=False))

print("\nCountries matched to the WHR:", G.whr26.notna().sum(), "of", len(G))
H = G.dropna(subset=["cl1", "whr25"])
for lab, a, b in [("GFS ladder w1 - WHR 2022-24", "cl1", "whr25"),
                  ("GFS ladder w2 - WHR 2023-25", "cl2", "whr26"),
                  ("GFS life sat w1 - GFS ladder w1 (same people)", "ls1", "cl1"),
                  ("GFS ladder w2 - GFS ladder w1 (same design)", "cl2", "cl1")]:
    K = G.dropna(subset=[a, b])
    d = K[a] - K[b]
    print("%-48s n=%2d  mean %+.2f  SD %.2f  range %+.2f to %+.2f  Spearman %.2f"
          % (lab, len(K), d.mean(), d.std(ddof=1), d.min(), d.max(), spearmanr(K[a], K[b])[0]))
K = G.dropna(subset=["cl1", "whr25"]).copy()
K["d"] = K.cl1 - K.whr25
print("\nlargest GFS-WHR gaps (wave 1):",
      ", ".join("%s %+.2f" % t for t in K.reindex(K.d.abs().sort_values(ascending=False).index)[["country", "d"]].head(8).itertuples(index=False)))
print("typical sampling SE of a GFS country mean (wave 1): %.3f" % G.cl_se1.median())
sd = (K.d - K.d.mean()).std(ddof=1)
print("implied tau if both designs carry independent errors of equal size: SD/sqrt(2) = %.2f" % (sd / np.sqrt(2)))

# rank agreement among the matched countries
K["r_gfs"] = K.cl1.rank(ascending=False); K["r_whr"] = K.whr25.rank(ascending=False)
K["r_ls"] = K.ls1.rank(ascending=False)
print("\nrank among the %d matched countries (WHR 2022-24 / GFS ladder w1 / GFS life sat w1):" % len(K))
print(", ".join("%s %d/%d/%d" % (r.country, r.r_whr, r.r_gfs, r.r_ls)
                for r in K.sort_values("r_whr").itertuples()))
