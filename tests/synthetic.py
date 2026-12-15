"""Synthetic microdata for the tests: standard frames and raw files shaped
like the GFS, ESS and EVS/WVS files, with known properties. No real
microdata are used before the analysis code is deposited."""
import numpy as np
import pandas as pd

from whraudit import microdata


def frame(countries, rounds=(3,), n=900, strata=6, psus=8, mu=None, offset=None, seed=1,
          dataset="GFS", modes=("f2f", "web"), mode_p=None, scale=(0, 10), lonely=True):
    """A standard frame. Country c has latent mean mu[c]; ladder answers are
    the rounded latent value plus PSU and individual noise, life satisfaction
    adds offset[c], happiness adds 0.5. Weights are lognormal. Some answers
    are missing at random. The last stratum of each country has one PSU when
    lonely is set."""
    rng = np.random.default_rng(seed)
    lo, hi = scale
    mu = {c: 4 + 3 * rng.random() for c in countries} if mu is None else mu
    offset = {c: 0.0 for c in countries} if offset is None else offset
    rows = []
    for r in rounds:
        for c in countries:
            st = rng.integers(0, strata, n)
            psu = rng.integers(0, psus, n)
            if lonely:
                psu[st == strata - 1] = 0
            eff = rng.normal(0, 0.4, (strata, psus))
            latent = mu[c] + eff[st, psu] + rng.normal(0, 2.0, n)
            p = mode_p[c] if mode_p is not None else None
            mode = rng.choice(list(modes), n, p=p)
            ans = {}
            for q, shift in [("ladder", 0.0), ("lifesat", offset[c]), ("happy", 0.5)]:
                x = np.clip(np.round(latent + shift + rng.normal(0, 0.5, n)), lo, hi)
                x[rng.random(n) < 0.03] = np.nan
                ans[q] = x
            rows.append(pd.DataFrame({
                "dataset": dataset, "round": r, "sample": f"{dataset} {r}", "iso3": c, "mode": mode,
                "weight": rng.lognormal(0, 0.5, n), "stratum": [f"s{v}" for v in st],
                "psu": [f"p{v}" for v in psu], **ans}))
    return pd.DataFrame(pd.concat(rows, ignore_index=True), columns=microdata.COLUMNS)


def gfs_csv(path, seed=2):
    """A wide CSV shaped like the GFS file (waves 1-3), with its missing codes."""
    rng = np.random.default_rng(seed)
    n = 400
    codes = rng.choice([1, 5, 22, 15], n)                      # 15 is not a GFS country
    df = pd.DataFrame({"ID": np.arange(n), "COUNTRY": codes, "STRATA": rng.integers(1, 4, n),
                       "PSU": rng.integers(1, 9, n), "MODE_ANNUAL": rng.choice([1, 2, 3, 9], n)})
    for w in (1, 2, 3):
        for v in ["WB_TODAY", "LIFE_SAT", "HAPPY"]:
            x = rng.integers(0, 11, n).astype(object)
            x[rng.random(n) < 0.05] = 98
            x[rng.random(n) < 0.05] = -98
            x[rng.random(n) < 0.05] = 99
            x[rng.random(n) < 0.05] = ""
            df[f"{v}_Y{w}"] = x
        wt = rng.lognormal(0, 0.3, n).astype(object)
        wt[rng.random(n) < 0.2] = ""                             # not in the wave
        df[f"ANNUAL_WEIGHT_C{w}"] = wt
    df.to_csv(path, index=False)
    return df


def gfs_wide(path, n=450, seed=10):
    """A wide GFS-shaped file with the 23 countries and waves 1-3."""
    rng = np.random.default_rng(seed)
    parts = []
    for code in microdata.GFS_COUNTRIES:
        mu = rng.uniform(4, 8)
        k = n
        df = pd.DataFrame({"COUNTRY": code, "STRATA": rng.integers(1, 5, k), "PSU": rng.integers(1, 11, k),
                           "MODE_ANNUAL": rng.choice([1, 2, 3], k, p=[0.2, 0.2, 0.6])})
        for w in (1, 2, 3):
            lat = mu + rng.normal(0, 2, k)
            for v, s in [("WB_TODAY", 0), ("LIFE_SAT", rng.normal(0.3, 0.3)), ("HAPPY", 0.5)]:
                x = np.clip(np.round(lat + s + rng.normal(0, 0.7, k)), 0, 10).astype(object)
                x[rng.random(k) < 0.04] = 98
                x[rng.random(k) < 0.02] = ""
                df[f"{v}_Y{w}"] = x
            df[f"ANNUAL_WEIGHT_C{w}"] = rng.lognormal(0, 0.4, k)
        parts.append(df)
    pd.concat(parts, ignore_index=True).to_csv(path, index=False)


def _ess(rng, countries, n, modes=None):
    rows = []
    for c in countries:
        mu = rng.uniform(5, 8)
        lat = mu + rng.normal(0, 2, n)
        d = pd.DataFrame({
            "cntry": c, "stflife": np.where(rng.random(n) < 0.03, 88, np.clip(np.round(lat), 0, 10)),
            "happy": np.where(rng.random(n) < 0.03, 77, np.clip(np.round(lat + 0.4), 0, 10)),
            "anweight": rng.lognormal(0, 0.3, n), "stratum": rng.integers(1, 6, n), "psu": rng.integers(1, 40, n)})
        if modes is not None:
            d["mode"] = rng.choice(modes[0], n, p=modes[1])
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def ess_archives(folder, n=420, seed=11):
    import zipfile
    rng = np.random.default_rng(seed)
    common = ["FI", "DK", "DE", "FR", "GB", "ES", "IT", "PL", "CZ", "SE", "NL", "IE"]
    files = {"ESS9e03_3": (common, None),
             "ESS10e03_3": ([c for c in common if c not in ("DE", "ES", "PL", "SE")], ([1, 2, 9], [0.85, 0.13, 0.02])),
             "ESS10SCe03_2": (["DE", "ES", "PL", "SE"], ([3, 4], [0.6, 0.4])),
             "ESS11e04_2": (common, ([1, 2], [0.95, 0.05])), "ESS11SC_CZ_e03": (["CZ"], ([3, 4], [0.7, 0.3]))}
    for f, (cs, modes) in files.items():
        d = _ess(rng, cs, n, modes)
        with zipfile.ZipFile(folder / f"{f}.zip", "w") as z:
            if f == "ESS11SC_CZ_e03":                     # semicolons and decimal commas, as the real file
                z.writestr(f"{f}.csv", d.to_csv(index=False, sep=";", decimal=","))
            else:
                z.writestr(f"{f}.csv", d.to_csv(index=False))


def evs_archive(folder, n=500, seed=12):
    import zipfile
    rng = np.random.default_rng(seed)
    rows = []
    for c in ["DE", "JP", "BR", "NG", "IN", "FI", "MX", "EG", "ID", "AR", "TR", "PH", "US", "KE", "PK"]:
        lat = rng.uniform(4, 8) + rng.normal(0, 2, n)
        rows.append(pd.DataFrame({"cntry_AN": c, "A170": np.where(rng.random(n) < 0.03, -1,
                                                                  np.clip(np.round(lat), 1, 10)),
                                  "gwght": rng.lognormal(0, 0.3, n), "study": rng.choice([1, 2], n)}))
    with zipfile.ZipFile(folder / "F00012158-EVS_WVS_Joint_Csv_v5_0.zip", "w") as z:
        z.writestr("EVS_WVS_Joint_Csv_v5_0.csv", pd.concat(rows).to_csv(index=False))


def mode_inputs(current, seed=13):
    """A synthetic Gallup country-year table and WHR panel for the mode model,
    so that no estimate is made from the real panel before the code deposit."""
    rng = np.random.default_rng(seed)
    cy, panel = [], []
    for c in current.iso3:
        a = rng.uniform(4, 7)
        for y in range(2012, 2026):
            t = rng.dirichlet([2, 2, 1]) * 1000
            cy.append({"iso3": c, "year": y, "total": 1000, "f2f": t[0], "tel": t[1], "web": t[2]})
        for y in range(2014, 2026):
            panel.append({"iso3": c, "year": y, "ladder": a + rng.normal(0, 0.2)})
    return pd.DataFrame(cy), pd.DataFrame(panel)
