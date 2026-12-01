"""Who sets the Dystopia anchor for each factor, by edition, and how far the
anchor sits from the next country. Usage: python3 -I gdp_anchor.py <xlsx>"""
import sys
import numpy as np
import pandas as pd

df = pd.read_excel(sys.argv[1])
df.columns = ["year", "rank", "country", "ladder", "lo", "hi",
              "e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr", "dyst_res"]
E = ["e_gdp", "e_ss", "e_hle", "e_free", "e_gen", "e_corr"]
have = df.dropna(subset=["e_gdp"])
print("editions with factor contributions:", sorted((have.year + 1).unique().tolist()))

d = df[df.year == 2025].dropna(subset=["e_gdp"]).sort_values("e_gdp")
print("\nWHR 2026, lowest GDP contributions (0 = the Dystopia anchor):")
print(d[["country", "e_gdp", "ladder", "rank"]].head(8).to_string(index=False))
b = 0.297
gap = d.e_gdp.iloc[1] - d.e_gdp.iloc[0]
print("gap anchor -> next country: %.3f ladder points = %.2f log points (x%.1f in GDP)"
      % (gap, gap / b, np.exp(gap / b)))
fin = d[d.country == "Finland"].iloc[0]
print("Finland's GDP bar %.3f; with the next country as anchor it would be %.3f"
      % (fin.e_gdp, fin.e_gdp - gap))
print("implied Finland / Venezuela GDP ratio under beta=%.3f: x%.0f" % (b, np.exp(fin.e_gdp / b)))

# What would Finland's bars and their order look like with the anchor moved?
alt = fin[E].copy()
alt["e_gdp"] -= gap
nm = {"e_gdp": "GDP", "e_ss": "social support", "e_hle": "HLE", "e_free": "freedom",
      "e_gen": "generosity", "e_corr": "corruption"}
print("order of Finland's bars, WHR:      ", " > ".join(nm[k] for k in fin[E].sort_values(ascending=False).index))
print("order with next-poorest as anchor: ", " > ".join(nm[k] for k in alt.sort_values(ascending=False).index))
print("Dystopia would be %.2f instead of 1.16" % (1.16 + gap))

print("\nGDP anchor by edition, and Finland's / Denmark's GDP bars:")
for y in sorted(have.year.unique()):
    s = have[have.year == y]
    a = s.loc[s.e_gdp.idxmin()]
    s2 = s.sort_values("e_gdp")
    g = s2.e_gdp.iloc[1] - s2.e_gdp.iloc[0]
    f = s[s.country == "Finland"].e_gdp
    dk = s[s.country == "Denmark"].e_gdp
    dr = s.dyst_res.min()
    print("  WHR %d: anchor %-28s next gap %.3f | FIN %.3f DNK %.3f | min(dyst+res) %.3f"
          % (y + 1, a.country, g, f.iloc[0] if len(f) else np.nan,
             dk.iloc[0] if len(dk) else np.nan, dr))

v = df[df.country == "Venezuela"].sort_values("year")
print("\nVenezuela by edition (rank, ladder, GDP bar):")
print(v[["year", "rank", "ladder", "e_gdp", "dyst_res"]].assign(year=v.year + 1).to_string(index=False))
