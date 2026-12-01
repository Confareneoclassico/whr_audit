"""Where Venezuela's $89 comes from: Penn World Table 11.0 (and 10.01) via FRED.

Download the FRED CSVs first (from a shell):
  for s in RGDPESVEA666NRUG RGDPESYEA666NRUG RGDPESFIA666NRUG POPTTLVEA148NRUG \
           POPTTLYEA148NRUG POPTTLFIA148NRUG RGDPNAVEA666NRUG PLGDPOVEA670NRUG; do
    curl -s -o $s.csv "https://fred.stlouisfed.org/graph/fredgraph.csv?id=$s"; done
  curl -s -o RGDPESVEA666NRUG_v10.csv "https://alfred.stlouisfed.org/graph/alfredgraph.csv?id=RGDPESVEA666NRUG&vintage_date=2025-10-01"
  curl -s -o POPTTLVEA148NRUG_v10.csv "https://alfred.stlouisfed.org/graph/alfredgraph.csv?id=POPTTLVEA148NRUG&vintage_date=2025-10-01"
Usage: python3 -I pwt_check.py <directory with the CSVs>
"""
import csv
import os
import sys

root = sys.argv[1]


def load(name):
    with open(os.path.join(root, name + ".csv")) as f:
        rows = list(csv.reader(f))[1:]
    return {r[0][:4]: float(r[1]) for r in rows if r[1] not in (".", "")}


print("PWT 11.0, expenditure-side real GDP per head (rgdpe/pop, 2021 int. $)")
for iso, name in [("VE", "Venezuela"), ("YE", "Yemen"), ("FI", "Finland")]:
    g, p = load("RGDPES%sA666NRUG" % iso), load("POPTTL%sA148NRUG" % iso)
    print("  %-9s" % name, " ".join("%s:%s" % (y, format(round(g[y] / p[y]), ",")) for y in sorted(g)
                                    if int(y) >= 2010 and y in p))
g, p = load("RGDPNAVEA666NRUG"), load("POPTTLVEA148NRUG")
print("PWT 11.0, Venezuela national-accounts real GDP per head (rgdpna/pop):")
print("  ", " ".join("%s:%s" % (y, format(round(g[y] / p[y]), ",")) for y in sorted(g) if int(y) >= 2005))
pl = load("PLGDPOVEA670NRUG")
print("PWT 11.0, Venezuela price level of output-side GDP (USA 2021 = 1):")
print("  ", " ".join("%s:%.1f" % (y, pl[y]) for y in sorted(pl) if int(y) >= 2013))
g, p = load("RGDPESVEA666NRUG_v10"), load("POPTTLVEA148NRUG_v10")
print("PWT 10.01 (vintage 2025-10-01), Venezuela rgdpe (million 2017 $) and per head:")
print("  ", " ".join("%s:%s/%s" % (y, format(round(g[y]), ","), format(round(g[y] / p[y]), ","))
                     for y in sorted(g) if int(y) >= 2013 and y in p))
