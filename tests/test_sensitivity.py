"""Checks of the estimators on functions whose indices are known."""
import numpy as np
import pytest
from scipy.stats import norm

from whraudit import sensitivity as sa


def run_design(f, k, m, seed=7):
    d = sa.Design(k, seed)
    blocks = d.blocks(d.base(m))
    return blocks, np.array([f(b) for b in blocks])


def ishigami(X, a=7.0, b=0.1):
    x = -np.pi + 2 * np.pi * X[:, :3]
    return np.sin(x[:, 0]) + a * np.sin(x[:, 1]) ** 2 + b * x[:, 2] ** 4 * np.sin(x[:, 0])


def test_design_doubling_keeps_the_runs():
    d = sa.Design(5, 3)
    assert np.array_equal(d.base(6), d.base(7)[:64])
    blocks = d.blocks(d.base(4))
    assert len(blocks) == 7
    assert np.array_equal(blocks[2][:, 1:], blocks[0][:, 1:]) and np.array_equal(blocks[2][:, 0], blocks[1][:, 0])


def test_w2sq_exact():
    rng = np.random.default_rng(0)
    x, y = rng.normal(size=200), rng.normal(1, 2, size=200)
    assert sa.w2sq(x, y) == pytest.approx(np.mean((np.sort(x) - np.sort(y)) ** 2), rel=1e-12)
    z = rng.normal(size=37)
    u = (np.arange(200 * 37) + 0.5) / (200 * 37)
    qx = np.sort(x)[(u * 200).astype(int)]
    qz = np.sort(z)[(u * 37).astype(int)]
    assert sa.w2sq(x, z) == pytest.approx(np.mean((qx - qz) ** 2), rel=1e-12)
    w = rng.integers(0, 3, 37).astype(float)
    assert sa.w2sq(x, np.repeat(z, w.astype(int))) == pytest.approx(sa.w2sq(x, z, wy=w), rel=1e-12)


@pytest.mark.parametrize("integer", [False, True])
def test_given_data_ot_equals_the_direct_computation(integer):
    rng = np.random.default_rng(1)
    n = 3000
    y = rng.normal(size=n)
    y = np.round(3 * y) if integer else y
    part = rng.integers(0, 6, n)
    y = y + (part if not integer else part // 2)
    gd = sa.GivenData(y, [part], integer)
    for w in [np.ones(n), rng.multinomial(n, np.full(n, 1 / n)).astype(float)]:
        ind, _ = gd.indices(w)
        mu = np.average(y, weights=w)
        var = np.average((y - mu) ** 2, weights=w)
        direct = sum(w[part == c].sum() / w.sum() * sa.w2sq(y, y[part == c], w, w[part == c])
                     for c in range(6) if w[part == c].sum() > 0) / (2 * var)
        assert ind["ot"][0] == pytest.approx(direct, rel=1e-9)
        assert ind["loc"][0] + ind["scale"][0] + ind["shape"][0] == pytest.approx(ind["ot"][0])


def test_sobol_indices_of_ishigami():
    blocks, Y = run_design(ishigami, 4, 13)
    S1, ST = sa.sobol_indices(Y[0][:, None], Y[1][:, None], Y[2:][:, :, None], np.ones((1, len(Y[0]))))
    assert np.allclose(S1[0], [0.3139, 0.4424, 0.0, 0.0], atol=0.02)
    assert np.allclose(ST[0], [0.5576, 0.4424, 0.2437, 0.0], atol=0.02)


def test_ot_of_a_linear_gaussian_model():
    """Y = X1 + 2 X2 with standard normal inputs: Y | X_i is normal, so the
    shape part is zero and iota_i = (a_i^2 + (sigma - sigma_-i)^2) / (2 sigma^2)."""
    a = np.array([1.0, 2.0, 0.0])
    f = lambda X: norm.ppf(X[:, :3]) @ a  # noqa: E731
    blocks, Y = run_design(f, 3, 14)
    inputs = [("X1", "continuous", None), ("X2", "continuous", None), ("X3", "continuous", None)]
    res, shifts = sa.analyse(blocks, {"Y": Y}, inputs, {"Y": False}, R=20)
    s2 = (a ** 2).sum()
    s_minus = np.sqrt(s2 - a ** 2)
    expected = (a ** 2 + (np.sqrt(s2) - s_minus) ** 2) / (2 * s2)
    ot = res["Y"]["ot"][0]
    assert np.allclose(ot, expected, atol=0.02)
    assert np.allclose(res["Y"]["loc"][0], a ** 2 / s2 / 2, atol=0.02)
    assert np.allclose(res["Y"]["shape"][0], 0, atol=0.01)
    assert np.allclose(res["Y"]["S1"][0], a ** 2 / s2, atol=0.02)
    # the class means increase with X2: positive signed shifts at the top
    assert shifts["Y"][1][-1] > 0 > shifts["Y"][1][0]


def test_delta_of_a_categorical_input():
    f = lambda X: np.minimum((X[:, 0] * 4).astype(int), 3).astype(float)  # noqa: E731
    blocks, Y = run_design(f, 2, 12)
    inputs = [("X1", "categorical", 4), ("X2", "continuous", None)]
    res, _ = sa.analyse(blocks, {"Y": Y}, inputs, {"Y": True}, R=20)
    assert res["Y"]["delta"][0][0] == pytest.approx(0.75, abs=1e-9)
    assert res["Y"]["delta"][0][1] < 0.05
    assert res["Y"]["ot"][0][0] == pytest.approx(1.0 / 2 + 0.0 + res["Y"]["scale"][0][0] + res["Y"]["shape"][0][0], abs=1e-9)


def test_seeds_get_no_given_data_index_and_intervals_cover():
    blocks, Y = run_design(ishigami, 4, 11)
    inputs = [("X1", "continuous", None), ("X2", "continuous", None), ("X3", "continuous", None),
              ("X4", "seed", None)]
    res, _ = sa.analyse(blocks, {"Y": Y}, inputs, {"Y": False}, R=100)
    for fam in ["delta", "ot"]:
        assert np.isnan(res["Y"][fam][0][3]) and not np.isnan(res["Y"][fam][0][:3]).any()
    for fam in ["S1", "ST", "delta", "ot"]:
        point, reps = res["Y"][fam]
        ok = ~np.isnan(point)
        lo, hi = np.percentile(reps[:, ok], 0.5, axis=0), np.percentile(reps[:, ok], 99.5, axis=0)
        assert np.all(lo <= point[ok] + 1e-9) and np.all(point[ok] <= hi + 1e-9)
    st = sa.convergence(*res["Y"]["ST"])
    assert set(st) == {"widest", "screening", "ranking", "change"}


def test_parallel_and_serial_given_data_agree():
    blocks, Y = run_design(ishigami, 4, 9)
    inputs = [("X1", "continuous", None), ("X2", "continuous", None), ("X3", "categorical", 3),
              ("X4", "seed", None)]
    a, _ = sa.analyse(blocks, {"Y": Y, "V": np.round(Y)}, inputs, {"Y": False, "V": True}, R=30)
    b, _ = sa.analyse(blocks, {"Y": Y, "V": np.round(Y)}, inputs, {"Y": False, "V": True}, R=30, workers=2)
    for o in a:
        for f in a[o]:
            assert np.allclose(a[o][f][1], b[o][f][1], equal_nan=True)


def test_sequential_doubling_keeps_runs_and_stops():
    calls = []

    def model(X):
        calls.append(len(X))
        return {"Y": ishigami(X)}
    inputs = [("X1", "continuous", None), ("X2", "continuous", None), ("X3", "continuous", None),
              ("X4", "continuous", None)]
    out = sa.sequential(model, inputs, {"Y": False}, seed=11, m0=8, m_max=11, R=200, log=lambda s: None)
    assert calls[0] == 6 * 2 ** 8 and all(c == 6 * 2 ** (8 + i - 1) for i, c in enumerate(calls[1:], 1))
    assert out["Y"]["Y"].shape == (6, out["N"])
    assert [h["N"] for h in out["history"]] == [2 ** m for m in range(8, 8 + len(calls))]
    assert not out["history"][0]["converged"]          # no change criterion at the first stage
    d = sa.Design(4, 11)
    full = np.array([ishigami(b) for b in d.blocks(d.base(int(np.log2(out["N"]))))])
    assert np.allclose(out["Y"]["Y"], full)              # the runs kept equal a fresh design


def test_variance_based_estimators_equal_salib():
    """The first- and total-order estimators are those of SALib (Saltelli
    2010 and Jansen 1999, normalised by the variance of A and B)."""
    from SALib.analyze import sobol as salib
    blocks, Y = run_design(ishigami, 4, 10)
    fA, fB, fAB = Y[0][:, None], Y[1][:, None], Y[2:][:, :, None]
    S1, ST = sa.sobol_indices(fA, fB, fAB, np.ones((1, len(fA))))
    for i in range(4):
        assert np.isclose(S1[0, i], salib.first_order(Y[0], Y[2 + i], Y[1]), rtol=1e-10, atol=1e-12)
        assert np.isclose(ST[0, i], salib.total_order(Y[0], Y[2 + i], Y[1]), rtol=1e-10, atol=1e-12)
    # the same through SALib's own layout: rows A, A_B^(1..k), B for each base point
    flat = np.stack([Y[0], *Y[2:], Y[1]], axis=1).ravel()
    problem = {"num_vars": 4, "names": list("abcd"), "bounds": [[0, 1]] * 4}
    out = salib.analyze(problem, flat, calc_second_order=False, num_resamples=10, print_to_console=False,
                        seed=1)
    assert np.allclose(out["ST"], ST[0], atol=1e-10)
    assert np.allclose(out["S1"], S1[0], atol=0.02)          # SALib centres the outputs first


def test_class_count_is_the_exact_cube_root():
    assert sa.class_count(4096) == 16                       # the protocol's example
    assert [sa.class_count(2 * 2 ** m) for m in (10, 11, 14, 15, 16, 17)] == [12, 16, 32, 40, 50, 64]
    for n in range(1, 5000):
        m = sa.class_count(n)
        assert m ** 3 <= n < (m + 1) ** 3
