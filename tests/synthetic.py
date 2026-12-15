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
