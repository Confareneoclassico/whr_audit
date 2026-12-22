"""Checks of the main experiment on public data only: the published
configuration must reproduce the published ranking, bars, Dystopia and Table
20, and the building blocks must behave as specified. The calibration used
here is a placeholder; no survey microdata are read."""
import numpy as np
import pytest

from whraudit import experiment as ex
from whraudit import whr


def placeholder_calibration(n=147, tau=(0.0, 0.0)):
    return ex.Calibration(
        tau=np.array([tau, tau, tau], dtype=float), mode_beta=np.array([0.10, -0.05]),
        mode_cov=np.diag([0.02, 0.03]) ** 2, offsets=np.full(n, np.nan),
        offset_mean=np.zeros(n), offset_sd=np.full(n, 0.2))


@pytest.fixture(scope="module")
def S():
    return ex.build(placeholder_calibration())


def published_point(**levels):
    """A run whose categorical inputs are at their published level (level 0)."""
    x = np.full(ex.K, 0.01)
    for k, v in levels.items():
        x[int(k[1:]) - 1] = v
    return x[None, :]


def test_published_ranking(S):
    # the published ranks break the ties of the three-decimal scores
    score = S.published - 1e-9 * np.arange(len(S.published))
    o = ex.ranking_outputs(S, score[None, :])
    assert o["Y1"][0] == 1 and o["Y2"][0] == 1
    assert o["Y3"][0] == pytest.approx(1.0)
    assert o["Y4"][0] == 0
    assert np.array_equal(o["Y5"][0], np.arange(1, 11))


def test_published_decomposition(S):
    d = whr.current()
    X = published_point()
    o = ex.decomposition_outputs(S, S.published[None, :], X, {})
    assert o["Y10"][0] == pytest.approx(1.1633, abs=1e-4)
    C = ex.decomp_config(S, 0, 0)
    assert np.allclose(C.anchors[0], 0.0, atol=1e-12)        # Dystopia: the worse end of each factor
    E = S.betas[0] * (C.x - C.anchors[0])
    assert np.allclose(E, d.loc[C.rows, whr.E_COLS].to_numpy(), atol=1e-9)
    assert o["Y6"][0] == pytest.approx(whr.TABLE20["gdp"], abs=0.005)
    assert o["Y8"][0] == 0 and o["Y9"][0] == 1
    assert o["Y7"][0] == 20


def test_published_ranges_of_ranks(monkeypatch, tmp_path):
    d = whr.current()
    t = whr.rank_ranges(d)
    assert len(t) == 147 and t.iso3.tolist() == d.iso3.tolist()
    assert (t.iloc[0].range_lo, t.iloc[0].range_hi) == (1, 1)            # Finland alone at the top
    assert ((t.range_lo <= t["rank"]) & (t["rank"] <= t.range_hi)).all()
    # a transcription that disagrees with the data for Figure 2.1, or a range without its rank, is refused
    src = (whr.EXTERNAL / "whr2026_rank_ranges.csv").read_text(encoding="utf-8")
    monkeypatch.setattr(whr, "EXTERNAL", tmp_path)
    for old, new in [("2,2,4,Iceland,7.540", "2,2,4,Iceland,7.541"), ("1,1,1,Finland", "1,2,3,Finland")]:
        assert old in src
        (tmp_path / "whr2026_rank_ranges.csv").write_text(src.replace(old, new), encoding="utf-8")
        with pytest.raises(ValueError):
            whr.rank_ranges(d)


def test_published_table20_shares(S):
    C = ex.decomp_config(S, 0, 0)
    E = S.betas[0] * (C.x - C.anchors[0])
    share = E.mean(axis=0) / E.mean(axis=0).sum()
    assert np.allclose(share, S.table20, atol=0.006)


def test_shapley_and_lmg_match_the_pilot(S):
    """The pilot's independent implementation (pilot/output/importance.txt):
    Shapley 30, 27, 23, 12, 1, 8 and LMG/R2 22, 34, 18, 20, 0, 5 per cent."""
    out = {}
    for lev, name in [(0.5, "Shapley"), (0.9, "LMG")]:
        X = published_point(X12=lev)
        C = ex.decomp_config(S, 0, 0)
        beta = S.betas[0]
        if name == "Shapley":
            v = np.einsum("i,sij,j->s", beta, C.M, beta)
        else:
            y = S.published[C.rows]
            r = ((y - y.mean()) / y.std()) @ C.xs / len(C.rows)
            v = np.einsum("i,sij,j->s", r, C.Q, r)
        phi = v @ ex.SHAPLEY_W
        out[name] = 100 * phi / phi.sum()
        o = ex.decomposition_outputs(S, S.published[None, :], X, {})
        assert o["Y6"][0] == pytest.approx(out[name][0] / 100)
    assert np.allclose(out["Shapley"], [30, 27, 23, 12, 1, 8], atol=1)
    assert np.allclose(out["LMG"], [22, 34, 18, 20, 0, 5], atol=1)


def test_anchor_orientation(S):
    """The 5th percentile counts from the worse end: the 95th for corruption."""
    C = ex.decomp_config(S, 0, 0)
    a5 = C.anchors[1]
    assert np.allclose(a5[:5], np.percentile(C.x[:, :5], 5, axis=0))
    assert a5[5] == pytest.approx(np.percentile(C.x[:, 5], 95))


def test_x10_and_x13_change_the_decomposed_set(S):
    full = ex.decomp_config(S, 0, 0)
    no_imp = ex.decomp_config(S, 0, 1)
    no_ven = ex.decomp_config(S, 3, 0)
    assert len(full.rows) == 145 and len(no_imp.rows) == 133 and len(no_ven.rows) == 144
    imf = ex.decomp_config(S, 1, 0)
    v = np.flatnonzero(imf.rows == S.ven)[0]
    assert imf.x[v, 0] == pytest.approx(np.log(7183 / 89), abs=0.01)
    assert imf.anchors[0, 0] > 0           # Venezuela no longer sets the GDP floor


def test_huber_matches_statsmodels(S):
    sm = pytest.importorskip("statsmodels.api")
    C = ex.decomp_config(S, 0, 0)
    rng = np.random.default_rng(1)
    Y = S.published[C.rows][None, :] + rng.normal(0, 0.3, (3, len(C.rows)))
    ours = ex.huber(C.A, Y)
    for i in range(3):
        ref = sm.RLM(Y[i], C.A, M=sm.robust.norms.HuberT()).fit().params
        assert np.allclose(ours[i], ref, atol=1e-5)


def test_normals_are_standard_and_deterministic():
    seeds = ex.seed(np.random.default_rng(2).random(4000))
    a = ex.normals(seeds, 1, 50)
    assert abs(a.mean()) < 0.01 and abs(a.std() - 1) < 0.01
    assert np.array_equal(a, ex.normals(seeds, 1, 50))
    b = ex.normals(seeds, 2, 50)
    assert abs(np.corrcoef(a.ravel(), b.ravel())[0, 1]) < 0.01


def test_sampling_draws_have_the_window_standard_errors(S):
    X = np.tile(published_point(), (20000, 1))
    X[:, 0] = np.random.default_rng(3).random(20000)       # only the sampling seed varies
    sc = ex.scores(S, X)
    dev = sc - S.m[0]
    assert np.allclose(dev.mean(axis=0), 0, atol=4 * S.s[0] / np.sqrt(20000))
    assert np.allclose(dev.std(axis=0) / S.s[0], 1, atol=0.03)


def test_windows(S):
    prev = whr.previous_window()
    mp = np.array([prev.ladder.get(c, np.nan) for c in S.iso3])
    sp = np.array([prev.se.get(c, np.nan) for c in S.iso3])
    has = ~np.isnan(mp)
    assert has.sum() == 137
    assert np.allclose(S.m[1][has], (S.m[0][has] + mp[has]) / 2)
    assert np.allclose(S.s[1][has], np.sqrt(S.s[0][has] ** 2 + sp[has] ** 2) / 2)
    assert np.allclose(S.m[2][has], 2 / 3 * S.m[0][has] + mp[has] / 3)
    assert np.array_equal(S.m[3][~has], S.m[0][~has])       # no 2020-2022 mean: 2023-2025 kept
    w = (S.m[3][has] - mp[has]) / (S.m[0][has] - mp[has])
    assert np.all((w > 0) & (w < 1))
    assert np.all(S.p_tel + S.p_web <= 1 + 1e-12)


def test_the_model_runs_through_the_sensitivity_driver(S):
    """Plumbing only, at a tiny N and with the placeholder calibration: every
    output gets every index family, and the seeds get no given-data index."""
    from whraudit import sensitivity as sa
    out = sa.sequential(lambda X: ex.run(S, X), ex.INPUTS, ex.INTEGER, seed=5, m0=5, m_max=6, R=10,
                        log=lambda s: None)
    assert set(out["indices"]) == set(ex.OUTPUTS)
    for o in ex.OUTPUTS:
        for f in sa.FAMILIES:
            point, reps = out["indices"][o][f]
            assert point.shape == (ex.K,) and reps.shape == (10, ex.K)
        assert np.isnan(out["indices"][o]["ot"][0][[0, 4]]).all()
    assert out["Y"]["Y5"].shape == (ex.K + 2, out["N"], 10)


def test_published_outputs(S):
    o = ex.published_outputs(S)
    assert o["Y1"] == 1 and o["Y2"] == 1 and o["Y3"] == pytest.approx(1) and o["Y4"] == 0
    assert np.array_equal(o["Y5"], np.arange(1, 11)) and o["Y10"] == pytest.approx(1.1633, abs=1e-4)
    assert o["Y6"] == pytest.approx(0.34, abs=0.005) and o["Y7"] == 20 and o["Y8"] == 0 and o["Y9"] == 1
