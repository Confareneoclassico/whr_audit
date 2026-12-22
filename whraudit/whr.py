"""World Happiness Report data used by the experiment: the panel of three-year
means in the data for Figure 2.1 of WHR 2026, the published contributions of
the six factors, the coefficients of Table 2.1 (published and re-estimated by
the WHR team), and the alternative values of Venezuela's GDP (input X10).

All files are public and pinned in data/pins.sha256, except the WHR team's
re-estimates, which are in data/external (with permission to use them).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
EXTERNAL = ROOT / "data" / "external"

Z975 = 1.959964
FACTORS = ["gdp", "ss", "hle", "free", "gen", "corr"]
E_COLS = ["e_" + f for f in FACTORS]
LABELS = {"gdp": "log GDP per head", "ss": "social support", "hle": "healthy life expectancy",
          "free": "freedom to make life choices", "gen": "generosity", "corr": "perceptions of corruption"}
# the worse end of perceptions of corruption is its highest value
HIGH_IS_WORSE = np.array([f == "corr" for f in FACTORS])
# WHR 2026 Statistical Appendix, Table 20: share of the average country's explained
# excess happiness over Dystopia due to each factor
TABLE20 = {"gdp": .34, "ss": .27, "hle": .14, "free": .20, "gen": .02, "corr": .03}
# the published edition is the year of the last survey year plus one
EDITION_YEAR = 2025


def countries():
    """The country crosswalk built by scripts/01_countries.py."""
    return pd.read_csv(EXTERNAL / "countries.csv", keep_default_na=False)


def name_to_iso3(cw=None):
    cw = countries() if cw is None else cw
    out = {}
    for r in cw.itertuples():
        for n in r.whr_names.split(";"):
            if n:
                out[n] = r.iso3
    return out


def panel(path=None):
    """Three-year means of every edition in the WHR 2026 file, with the
    sampling standard error from the whiskers and the ISO3 code. The year is
    the last survey year of each window."""
    path = RAW / "whr" / "WHR26_Data_Figure_2.1.xlsx" if path is None else path
    df = pd.read_excel(path)
    df.columns = ["year", "rank", "country", "ladder", "lo", "hi"] + E_COLS + ["dyst_res"]
    codes = name_to_iso3()
    df["iso3"] = df.country.map(codes)
    if df.iso3.isna().any():
        raise ValueError(f"WHR names without a code: {sorted(df.country[df.iso3.isna()].unique())}")
    df["se"] = (df.hi - df.lo) / (2 * Z975)
    return df


def imputed_iso3():
    """Countries of the 2026 decomposition with factor values imputed by the WHR."""
    t = pd.read_csv(EXTERNAL / "whr_team_imputed_2026.csv", comment="#")
    return set(t.isocode.replace({"KSV": "XKX"}))


def current(p=None):
    """The 147 countries of WHR 2026 in published order, with their three-year
    mean (2023-2025), its standard error, the six published contributions,
    the factors recovered from them (x = E / beta, the distance from Dystopia),
    whether they enter the decomposition and whether a factor was imputed."""
    p = panel() if p is None else p
    d = p[p.year == EDITION_YEAR].sort_values("rank").reset_index(drop=True)
    beta = coefficients()["published"].to_numpy()
    for f, b in zip(FACTORS, beta):
        d["x_" + f] = d["e_" + f] / b
    d["decomposed"] = d[E_COLS].notna().all(axis=1)
    d["imputed"] = d.iso3.isin(imputed_iso3())
    cw = countries().set_index("iso3")
    d["region"] = d.iso3.map(cw.region)
    d["income"] = d.iso3.map(cw.income_fy2026)
    return d


def rank_ranges(d=None):
    """The ranges of ranks that WHR 2026 prints beside each rank in Figure 2.1:
    confidence intervals for the rank given the sampling error of all the means
    (Mogstad et al. 2024), transcribed in data/external, in published order with
    the ISO3 code. The transcription must agree with the data for Figure 2.1 in
    rank, name and score, and each range must contain its own rank."""
    d = current() if d is None else d
    t = pd.read_csv(EXTERNAL / "whr2026_rank_ranges.csv", comment="#").sort_values("rank").reset_index(drop=True)
    if (len(t) != len(d) or not (t["rank"].to_numpy() == d["rank"].to_numpy()).all()
            or not (t.country.to_numpy() == d.country.to_numpy()).all()
            or not np.allclose(t.ladder.to_numpy(), d.ladder.round(3).to_numpy(), rtol=0, atol=5e-4)):
        raise ValueError("whr2026_rank_ranges.csv does not match the data for Figure 2.1")
    if not ((t.range_lo <= t["rank"]) & (t["rank"] <= t.range_hi)).all():
        raise ValueError("a published range of ranks does not contain its rank")
    t["iso3"] = d.iso3.to_numpy()
    return t[["rank", "iso3", "country", "range_lo", "range_hi"]]


def previous_window(p=None):
    """Three-year means of the WHR 2023 window (2020-2022) from the same file."""
    p = panel() if p is None else p
    return p[p.year == EDITION_YEAR - 3].set_index("iso3")[["ladder", "se"]]


def coefficients():
    """Table 2.1, column 1: published, and the WHR team's three re-estimates
    (rows: the six factors; columns: published, drop_ven_2015_2025, drop_ven,
    ven_gdp_replaced)."""
    t = pd.read_csv(EXTERNAL / "whr_team_table21_col1.csv", comment="#").set_index("variable")
    rows = ["log_gdp_per_head", "social_support", "healthy_life_expectancy", "freedom",
            "generosity", "corruption"]
    b = t.loc[rows].astype(float)
    b.index = FACTORS
    return b


def dystopia_published():
    """Dystopia's predicted score in the published configuration: the mean
    over the decomposed countries of the score minus the six contributions."""
    d = current()
    d = d[d.decomposed]
    return float((d.ladder - d[E_COLS].sum(axis=1)).mean())


def venezuela_log_gdp():
    """Venezuela's log GDP per head (2021 international dollars, mean of the
    logs over 2023-2025) under the alternatives of X10, and the published value.

    imf: IMF World Economic Outlook (DataMapper): GDP per head at PPP in 2021
    carried forward with real GDP growth and population (protocol, Section 4).
    whr_team: the WHR team's correction, about $4,100 in 2023 (2014 level
    carried forward with World Bank real growth); only the 2023 level was
    reported, so it stands for the window.
    published: 4.49, the value of the WHR 2026 Statistical Appendix (Table 20).
    """
    series = {}
    for code in ["PPPPC", "NGDP_RPCH", "LP"]:
        j = json.load(open(RAW / "imf" / f"{code}_VEN.json"))
        v = j["values"][code]["VEN"]
        series[code] = {int(y): float(x) for y, x in v.items()}
    level, growth, pop = series["PPPPC"], series["NGDP_RPCH"], series["LP"]
    gdp = {2021: level[2021] * pop[2021]}
    for y in range(2022, 2026):
        gdp[y] = gdp[y - 1] * (1 + growth[y] / 100)
    per_head = {y: gdp[y] / pop[y] for y in range(2023, 2026)}
    return {"published": 4.49,
            "imf": float(np.mean([np.log(v) for v in per_head.values()])),
            "whr_team": float(np.log(4100.0))}
