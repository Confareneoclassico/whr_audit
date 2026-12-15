"""Design-based estimates: PSU structure and the Rao-Wu bootstrap."""
import numpy as np

import synthetic
from whraudit import survey


def test_psu_structure_rules():
    stratum = np.array(["a", "a", "a", "b", "b", None, None, "c", "d"], dtype=object)
    psu = np.array([1, 1, 2, 7, 7, 3, 4, 1, None], dtype=object)
    psu_id, strata = survey.psu_structure(stratum, psu)
    assert psu_id[0] == psu_id[1] != psu_id[2]
    assert len(strata) == psu_id.max() + 1 == 7
    # strata b, c and d have one PSU each and are pooled; the missing stratum has two PSUs
    pooled = strata == -1
    assert pooled.sum() == 3
    assert strata[psu_id[5]] == strata[psu_id[6]] != -1


def test_multipliers_sum_to_the_number_of_psus_in_each_stratum():
    strata = np.array([0, 0, 0, 1, 1, -1, 5])
    m = np.vstack(list(survey.rao_wu(strata, 120, 7)))
    assert m.shape == (120, 7)
    assert np.allclose(m[:, :3].sum(1), 3) and np.allclose(m[:, 3:5].sum(1), 2)
    assert np.allclose(m[:, 5:], 1)               # a lonely PSU is not resampled
    again = np.vstack(list(survey.rao_wu(strata, 120, 7)))
    assert np.array_equal(m, again)


def test_bootstrap_variance_matches_the_linearised_variance():
    f = synthetic.frame(["FIN"], n=3000, strata=8, psus=12, seed=5)
    c = survey.counts(f[["ladder"]].to_numpy(), f.weight, f.stratum, f.psu, np.arange(11))
    reps = survey.replicates(c, 4000, survey.seed_for(1, "FIN"))
    m = survey.mean_of(reps[:, 0], np.arange(11.0))
    ok = f.ladder.notna()
    assert np.isclose(m[0], np.average(f.ladder[ok], weights=f.weight[ok]))
    v_lin = survey.linearised_variance(f.ladder, f.weight, f.stratum, f.psu)
    assert abs(np.var(m[1:], ddof=1) / v_lin - 1) < 0.1


def test_counts_drop_missing_answers_item_by_item():
    f = synthetic.frame(["FIN"], n=500, seed=6)
    c = survey.counts(f[["ladder", "lifesat"]].to_numpy(), f.weight, f.stratum, f.psu, np.arange(11))
    tot = c.total()
    for j, q in enumerate(["ladder", "lifesat"]):
        ok = f[q].notna()
        assert c.n_valid[j] == ok.sum()
        assert np.isclose(tot[j].sum(), f.weight[ok].sum())
        assert np.allclose(tot[j], np.bincount(f[q][ok].astype(int), weights=f.weight[ok], minlength=11))
