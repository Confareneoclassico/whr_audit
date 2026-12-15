"""Companion experiment on synthetic microdata."""
import numpy as np
import pandas as pd
import pytest

import synthetic
from whraudit import companion as co, sensitivity as sa, whr


@pytest.fixture(scope="module")
def current():
    return whr.current()


def test_statistics_of_known_distributions():
    v = np.arange(11.0)
    P = np.full((1, 1, 11), 1 / 11)                            # uniform on 0-10
    st = co.statistics(P, v, np.array([0.0]))
    assert np.isclose(st[0, 0, 0], 0.5)                         # mean of x / 10
    assert np.isclose(st[1, 0, 0], 5.0)                         # interpolated median
    assert np.isclose(st[2, 0, 0], 4 / 11) and np.isclose(st[3, 0, 0], 6 / 11)
    P2 = np.zeros((1, 1, 11))
    P2[0, 0, [6, 7]] = [0.4, 0.6]                               # median in category 7
    assert np.isclose(co.statistics(P2, v, np.array([1.0]))[1, 0, 0], 6.5 + (0.5 - 0.4) / 0.6)


def test_transformation_is_increasing_and_continuous_at_zero():
    v = np.arange(11.0)
    f = co.transform(v, np.array([-3.0, -1e-12, 0.0, 1e-6, 3.0]))
    assert np.all(np.diff(f, axis=1) > 0)
    assert np.allclose(f[:, 0], 0) and np.allclose(f[:, -1], 1)
    assert np.allclose(f[1], f[2]) and np.allclose(f[3], f[2], atol=1e-6)
    assert f[0, 5] > 0.5 > f[4, 5]                              # concave for c < 0, convex for c > 0


def test_weightings_trim_within_sample_and_country():
    f = synthetic.frame(["FIN", "DNK"], n=1000, seed=3)
    W = co.weightings(f)
    for c, s in f.groupby("iso3"):
        w = s.weight
        t = w.clip(w.quantile(0.01), w.quantile(0.99))
        assert np.allclose(W.loc[s.index, "w2"], t / t.mean())
        assert np.isclose(W.loc[s.index, "w0"].mean(), 1) and np.allclose(W.loc[s.index, "w1"], 1)


def test_dominant_mode():
    f = pd.DataFrame({"round": 3, "iso3": ["A"] * 5 + ["B"] * 4 + ["C"] * 2,
                      "mode": ["web", "web", "f2f", "unknown", "unknown", "tel", "web", "tel", "web",
                               "unknown", "unknown"]})
    d = co.dominant_modes(f)
    assert d == {(3, "A"): "web", (3, "B"): "tel"}             # tie: telephone before web; C has none


def _companion(current, seed=4, rounds=(9, 10, 11), n=800):
    countries = list(current.iso3[:12])
    mu = {c: 8 - 0.35 * i for i, c in enumerate(countries)}  # follows the WHR order
    f = synthetic.frame(countries, rounds=rounds, n=n, seed=seed, mu=mu, dataset="ESS",
                        modes=("f2f", "sc"), mode_p={c: (0.7, 0.3) for c in countries})
    return f, co.build(f, current, ["lifesat", "happy"], list(rounds), "lifesat", 11, np.arange(11))


def test_build_keeps_countries_with_300_answers_everywhere(current):
    f, C = _companion(current)
    assert len(C.iso3) == 12 and np.allclose(C.pmf.sum(axis=-1), 1)
    small = f[~((f.iso3 == C.iso3[3]) & (f["round"] == 10) & (f.index % 4 > 0))]
    C2 = co.build(small, current, ["lifesat", "happy"], [9, 10, 11], "lifesat", 11, np.arange(11))
    assert C.iso3[3] not in C2.iso3 and len(C2.iso3) == 11
    assert np.array_equal(C.whr_rank, np.arange(1, 13))


def test_pmf_mean_equals_the_weighted_mean_of_transformed_answers(current):
    f, C = _companion(current)
    c = 1.7
    s = f[(f.iso3 == C.iso3[0]) & (f["round"] == 10) & f.happy.notna()]
    direct = np.average(np.expm1(c * s.happy / 10) / np.expm1(c), weights=s.weight)
    X = np.array([[0.75, 0.1, (c + 3) / 6, 0.1, 0.1, 0.5, 0.5]])      # happy, mean, c, supplied, observed, round 10
    assert np.isclose(co.scores(C, X)[0, 0], direct)
    dom = s[s["mode"] == "f2f"]
    X[0, 4] = 0.9                                                       # dominant mode
    assert np.isclose(co.scores(C, X)[0, 0], np.average(np.expm1(c * dom.happy / 10) / np.expm1(c),
                                                         weights=dom.weight))


def test_outputs_when_every_statistic_agrees_with_the_whr(current):
    """Countries far apart in the WHR order: every scoring ranks them in that
    order, so tau-b is 1, the top country is the WHR's and there are no
    reversals."""
    countries = list(current.iso3[[0, 30, 60, 90, 120]])
    mu = {c: 9 - 1.7 * i for i, c in enumerate(countries)}
    f = synthetic.frame(countries, rounds=(3,), n=3000, seed=5, mu=mu)
    C = co.build(f, current, ["ladder", "lifesat", "happy"], [3], "ladder", 3, np.arange(11))
    X = np.random.default_rng(1).random((500, 7))
    out = co.run(C, X)
    assert np.allclose(out["YC1"], 1) and np.allclose(out["YC3"], 1) and np.allclose(out["YC4"], 0)
    assert np.allclose(out["YC2"], np.arange(1, 6))


def test_kendall_and_reversals_against_a_brute_force_count(current):
    from scipy.stats import kendalltau
    f, C = _companion(current, seed=6)
    X = np.random.default_rng(2).random((300, 7))
    out = co.run(C, X)
    sc = co.scores(C, X)
    for b in range(0, 300, 37):
        assert np.isclose(out["YC1"][b], kendalltau(sc[b], -C.whr_rank).statistic)
        n_rev = sum((sc[b, i] - sc[b, j]) * (C.reference[i] - C.reference[j]) < 0
                    for i in range(12) for j in range(i + 1, 12))
        assert out["YC4"][b] == n_rev
        assert np.array_equal(np.argsort(out["YC2"][b]), np.argsort(-sc[b], kind="stable"))


def test_inert_inputs_and_the_driver(current):
    f, C = _companion(current, seed=7)
    res = sa.sequential(lambda X: co.run(C, X), C.inputs, co.INTEGER, seed=3, m0=5, m_max=6, R=20,
                        log=lambda s: None)
    assert res["Y"]["YC2"].shape == (len(C.inputs) + 2, res["N"], 12)
    for o in co.OUTPUTS:
        if o in res["indices"]:
            st = res["indices"][o]["ST"][0]
            assert st.shape == (7,)
    # C3 acts only through the mean: with the median it changes nothing
    X = np.random.default_rng(3).random((50, 7))
    X[:, 1] = 0.3
    Y = X.copy()
    Y[:, 2] = 1 - X[:, 2]
    assert np.allclose(co.scores(C, X), co.scores(C, Y))
