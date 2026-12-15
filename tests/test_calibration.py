"""Calibration: DerSimonian-Laird, the Q-profile interval, the mode model and
the question offsets, on synthetic data with known answers."""
import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2

import synthetic
from whraudit import calibration as cal, whr


def test_dersimonian_laird_and_q_profile_with_equal_variances():
    """With equal variances v, sigma2_DL = s^2 - v and the Q-profile bounds
    are (k - 1) s^2 / chi2 quantile - v."""
    rng = np.random.default_rng(1)
    d = rng.normal(0.1, 0.4, 25)
    v = np.full(25, 0.01)
    s2 = np.var(d, ddof=1)
    dl = cal.dersimonian_laird(d, v)
    assert np.isclose(dl["sigma2"], s2 - 0.01)
    lo, hi = cal.q_profile(d, v, 0.95)
    assert np.isclose(lo, 24 * s2 / chi2.ppf(0.975, 24) - 0.01, rtol=1e-8)
    assert np.isclose(hi, 24 * s2 / chi2.ppf(0.025, 24) - 0.01, rtol=1e-8)
    t = cal.design_error(d, v)
    assert np.isclose(t["tau_lo"], np.sqrt(lo / 2)) and np.isclose(t["tau"], np.sqrt(dl["sigma2"] / 2))


def test_q_profile_bounds_are_zero_without_heterogeneity():
    d = np.array([0.0, 0.01, -0.01, 0.005])
    v = np.full(4, 0.04)
    assert cal.dersimonian_laird(d, v)["sigma2"] == 0
    assert cal.q_profile(d, v) == (0.0, 0.0)


def test_q_profile_coverage_is_exact():
    """Under the normal model with known variances the generalised Q at the
    true sigma^2 is chi-square with k - 1 degrees of freedom, so the interval
    covers with probability 0.95."""
    rng = np.random.default_rng(2)
    k, s2, hits = 20, 0.05, 0
    v = rng.uniform(0.001, 0.02, k)
    n = 1500
    for _ in range(n):
        d = rng.normal(0, np.sqrt(v + s2))
        lo, hi = cal.q_profile(d, v)
        hits += lo <= s2 <= hi
    assert abs(hits / n - 0.95) < 0.02


def test_gaps_add_the_two_variances():
    current = pd.DataFrame({"iso3": ["A", "B", "C"], "ladder": [7.0, 6.0, 5.0], "se": [0.03, 0.04, 0.05]})
    means = pd.DataFrame({"iso3": ["A", "B", "D"], "question": "ladder", "n": 1000,
                          "mean": [7.5, 5.5, 4.0], "var": [0.01, 0.02, 0.03]})
    g = cal.gaps(means, current, "ladder")
    assert list(g.iso3) == ["A", "B"]
    assert np.allclose(g.d, [0.5, -0.5]) and np.allclose(g.v, [0.01 + 0.03 ** 2, 0.02 + 0.04 ** 2])


def test_country_means_apply_the_300_answer_rule():
    f = synthetic.frame(["FIN", "DNK"], n=900, seed=3)
    f.loc[(f.iso3 == "DNK") & (f.index % 3 > 0), "happy"] = np.nan        # about 290 answers left
    reps = cal.country_replicates(f, ["ladder", "happy"], np.arange(11), R=50)
    m = cal.country_means(reps, ["ladder", "happy"], np.arange(11))
    row = m.set_index(["iso3", "question"])
    assert row.loc[("DNK", "happy"), "n"] < 300 and np.isnan(row.loc[("DNK", "happy"), "mean"])
    ok = f[(f.iso3 == "FIN") & f.ladder.notna()]
    assert np.isclose(row.loc[("FIN", "ladder"), "mean"], np.average(ok.ladder, weights=ok.weight))
    assert row.loc[("FIN", "ladder"), "var"] > 0


def _panel(rng, beta=(-0.3, 0.2)):
    rows = []
    regions = ["R1", "R2", "R3"]
    for c in range(45):
        r = regions[c % 3]
        a = rng.normal(5.5, 1)
        for y in range(2012, 2026):
            p_tel = np.clip(rng.uniform(-0.3, 1.0), 0, 1)
            p_web = np.clip(rng.uniform(-0.6, 1 - p_tel), 0, 1 - p_tel)
            g = 0.05 * (y - 2012) * (regions.index(r) - 1)
            rows.append({"iso3": f"C{c:02d}", "year": y, "region": r, "p_tel": p_tel, "p_web": p_web,
                         "ladder": a + g + beta[0] * p_tel + beta[1] * p_web + rng.normal(0, 0.1)})
    return pd.DataFrame(rows)


def test_mode_effects_recover_the_shares_effects():
    import warnings
    import statsmodels.api as sm
    rng = np.random.default_rng(4)
    P = _panel(rng)
    b, V, fit = cal.mode_effects(P)
    se = np.sqrt(np.diag(V))
    assert np.all(np.abs(b - [-0.3, 0.2]) < 4 * se) and np.all(se < 0.05)
    # the same fit with region-by-year dummies coded another way (all cells, one dropped overall)
    X, groups = cal.mode_design(P)
    assert X.shape[1] == 2 + 45 + 3 * 13
    with warnings.catch_warnings():                 # rank deficient on purpose
        warnings.simplefilter("ignore")
        alt = sm.OLS(P.ladder, np.column_stack([P.p_tel, P.p_web, pd.get_dummies(P.iso3).to_numpy(float),
                                                pd.get_dummies(P.region + P.year.astype(str)).to_numpy(float)])).fit()
    assert np.allclose(alt.params.to_numpy()[:2], b, atol=1e-8)


def test_mode_panel_takes_the_window_of_each_edition():
    cy = pd.DataFrame({"iso3": "FIN", "year": [2021, 2022, 2023, 2024, 2025],
                       "total": 1000, "f2f": [0, 0, 1000, 0, 0], "tel": [1000, 1000, 0, 500, 0],
                       "web": [0, 0, 0, 500, 1000]})
    panel = pd.DataFrame({"iso3": ["FIN", "FIN", "XXX"], "year": [2024, 2025, 2025], "ladder": [7.7, 7.8, 5.0]})
    cw = pd.DataFrame({"iso3": ["FIN", "XXX"], "region": ["Western Europe", ""]})
    P, rep = cal.mode_panel(cy, panel, cw)
    assert rep["no region"] == 1 and len(P) == 2
    assert np.allclose(P.p_tel, [(1000 + 0 + 500) / 3000, 500 / 3000])
    assert np.allclose(P.p_web, [500 / 3000, 1500 / 3000])


def test_offsets_use_the_region_or_all_gfs_countries():
    current = pd.DataFrame({"iso3": ["A1", "A2", "A3", "A4", "B1", "B2", "C1"],
                            "region": ["A", "A", "A", "A", "B", "B", "C"]})
    means = pd.DataFrame({"iso3": ["A1", "A1", "A2", "A3", "B1"], "wave": [1, 2, 1, 1, 1],
                          "ladder": [6.0, 6.0, 5.0, 5.0, 4.0], "lifesat": [6.5, 6.7, 5.2, 4.9, 4.4]})
    off, mean, sd = cal.question_offsets(means, current)
    q = {"A1": 0.6, "A2": 0.2, "A3": -0.1, "B1": 0.4}
    assert np.allclose(off[:5], [0.6, 0.2, -0.1, np.nan, 0.4], equal_nan=True) and np.isnan(off[5:]).all()
    region_a = np.array([0.6, 0.2, -0.1])
    assert np.allclose(mean[:4], region_a.mean()) and np.allclose(sd[:4], region_a.std(ddof=1))
    every = np.array(list(q.values()))
    assert np.allclose(mean[4:], every.mean()) and np.allclose(sd[4:], every.std(ddof=1))


def test_wave_means_for_the_offsets():
    f = synthetic.frame(["FIN", "DNK"], rounds=(1, 2), n=700, seed=8, offset={"FIN": 0.5, "DNK": -0.5})
    m = cal.gfs_wave_means(f, [1, 2])
    assert len(m) == 4
    off, _, _ = cal.question_offsets(m, pd.DataFrame({"iso3": ["FIN", "DNK"], "region": ["W", "W"]}))
    assert off[0] > 0.3 and off[1] < -0.3


def test_assemble_feeds_the_experiment():
    t = [{"tau_lo": 0.1, "tau_hi": 0.3}, {"tau_lo": 0.05, "tau_hi": 0.2}, {"tau_lo": 0.2, "tau_hi": 0.5}]
    c = cal.assemble(t, [-0.1, 0.1], np.eye(2) * 0.01, np.zeros(3), np.zeros(3), np.ones(3))
    assert c.tau.shape == (3, 2) and np.allclose(c.tau[2], [0.2, 0.5])
