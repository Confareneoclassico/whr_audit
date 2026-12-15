"""Decision rules of H1-H5 on synthetic inputs."""
import numpy as np
import pandas as pd

import synthetic
from whraudit import calibration as cal, hypotheses as hy


def test_top_down_is_the_correlation_of_savage_scores():
    rng = np.random.default_rng(1)
    x, y = rng.random(9), rng.random(9)
    assert np.isclose(hy.top_down(x, y), np.corrcoef(hy.savage(x), hy.savage(y))[0, 1])
    assert np.isclose(hy.top_down(x, x), 1) and np.isclose(hy.top_down([1, 2], [2, 1]), -1)
    s = hy.savage([3.0, 3.0, 1.0])
    assert np.isclose(s[0], s[1]) and np.isclose(s.sum(), 3)
    # agreement at the top weighs more than agreement at the bottom
    base = np.arange(10.0)[::-1]
    swap_top, swap_bottom = base.copy(), base.copy()
    swap_top[[0, 1]] = swap_top[[1, 0]]
    swap_bottom[[8, 9]] = swap_bottom[[9, 8]]
    assert hy.top_down(base, swap_top) < hy.top_down(base, swap_bottom)


def _reps(f, R=200):
    return cal.country_replicates(f, ["ladder", "lifesat"], np.arange(11), R=R, label="test")


def test_h1_decisions_follow_the_upper_bounds():
    countries = ["FIN", "DNK", "ISL", "SWE", "NLD", "CRI", "NOR", "ISR", "LUX", "MEX", "AUS", "NZL"]
    mu = {c: 5 + 0.25 * i for i, c in enumerate(countries)}
    off = {c: (-1) ** i * 0.6 for i, c in enumerate(countries)}
    f = synthetic.frame(countries, n=1200, seed=2, mu=mu, offset=off)
    r = hy.h1(_reps(f), 0, 1, np.arange(11.0))
    assert len(r["countries"]) == 12 and np.all(r["lo"] <= r["point"] + 1e-9)
    for t, h in r["holds"].items():
        assert h == bool(np.all(r["hi"] < t))
    same = synthetic.frame(countries, n=1500, seed=3, mu={c: 2 + 0.6 * i for i, c in enumerate(countries)})
    r2 = hy.h1(_reps(same), 0, 1, np.arange(11.0))
    assert r2["point"][0] > 0.95 and r2["share"] < 1


def _fixed(dist, n=2000, seed=0):
    """A frame whose ladder answers follow the given distributions exactly."""
    rng = np.random.default_rng(seed)
    rows = []
    for c, p in dist.items():
        x = np.repeat(np.arange(11), np.round(np.asarray(p) * n).astype(int))
        rows.append(pd.DataFrame({"dataset": "GFS", "round": 3, "sample": "s", "iso3": c, "mode": "web",
                                  "weight": 1.0, "stratum": "a", "psu": [f"p{i % 40}" for i in range(len(x))],
                                  "ladder": rng.permutation(x).astype(float), "lifesat": np.nan,
                                  "happy": np.nan}))
    return pd.concat(rows, ignore_index=True)


def test_h2_detects_crossing_and_dominance():
    split = np.zeros(11); split[[0, 10]] = 0.5                       # mean 5
    centre = np.zeros(11); centre[[5, 6]] = [0.6, 0.4]               # mean 5.4, crosses split
    low = np.zeros(11); low[0] = 1.0                                 # dominated by both
    f = _fixed({"AAA": centre, "BBB": split, "CCC": low})
    r = hy.h2(cal.country_replicates(f, ["ladder"], np.arange(11), R=300), 0, np.arange(11.0))
    assert r["order"] == ["AAA", "BBB", "CCC"]
    assert [p["crossing"] for p in r["pairs"]] == [True, False]
    assert r["crossing_share"] == 0.5 and r["holds"] == {0.5: False, 0.75: False, 0.9: False}


def test_h3_h4_h5_decisions():
    rng = np.random.default_rng(4)
    v = rng.uniform(0.001, 0.003, 23)
    d = rng.normal(0, np.sqrt(v + 2 * 0.12 ** 2))
    r = hy.h3(d, v)
    assert all(h == (r["sigma2_lo"] > 2 * t ** 2) for t, h in r["holds"].items())
    assert r["sigma2_lo"] < cal.q_profile(d, v, 0.95)[0]               # 99% is wider than 95%
    y = (rng.random((2, 4096)) < 0.9).astype(float)
    r4 = hy.h4(y[0], y[1])
    assert abs(r4["point"] - 0.9) < 0.01 and r4["lo"] < r4["point"] < r4["hi"]
    assert r4["holds"] == {p: r4["hi"] < p for p in hy.GRIDS["H4"]}
    st = np.zeros(14); st[0], st[3] = 0.2, 0.5
    reps = st + rng.normal(0, 0.02, (1000, 14))
    r5 = hy.h5(st, reps)
    assert r5["largest_input"] == 3 and np.isclose(r5["point"], 0.3) and r5["holds"] == {None: True}
    st2 = st.copy(); st2[3] = 0.21
    assert not hy.h5(st2, st2 + rng.normal(0, 0.02, (1000, 14)))["holds"][None]
