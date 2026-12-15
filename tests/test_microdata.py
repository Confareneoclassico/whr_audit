"""Readers, on synthetic files shaped like the real ones."""
import zipfile

import numpy as np
import pandas as pd
import pytest

import synthetic
from whraudit import microdata as md


def test_gfs_reader_keeps_the_wave_and_drops_missing_codes(tmp_path):
    raw = synthetic.gfs_csv(tmp_path / "gfs.csv")
    out, rep = md.read(md.gfs_source(tmp_path / "gfs.csv", 3))
    w = pd.to_numeric(raw.ANNUAL_WEIGHT_C3, errors="coerce")
    expect = raw[(w > 0) & raw.COUNTRY.isin([1, 5, 22])]
    assert len(out) == len(expect)
    assert set(out.iso3) == {"ARG", "DEU", "USA"}
    assert rep["unmapped codes"] == ["15"]
    for v, q in [("WB_TODAY_Y3", "ladder"), ("LIFE_SAT_Y3", "lifesat"), ("HAPPY_Y3", "happy")]:
        x = pd.to_numeric(expect[v], errors="coerce")
        x = x.where(x.between(0, 10)).to_numpy()
        assert np.array_equal(np.isnan(x), out[q].isna().to_numpy())
        assert np.allclose(x[~np.isnan(x)], out[q].dropna())
    assert set(out["mode"]) <= {"f2f", "tel", "web", "unknown"}
    assert (out["mode"] == "unknown").sum() == (expect.MODE_ANNUAL == 9).sum()
    assert out["round"].eq(3).all()


def test_ess_reader_reads_a_zip_member_and_maps_two_letter_codes(tmp_path):
    rng = np.random.default_rng(3)
    n = 200
    df = pd.DataFrame({"idno": range(n), "cntry": rng.choice(["GB", "CZ", "XX", "NA"], n),
                       "stflife": rng.choice([0, 5, 10, 77, 88, 99], n), "happy": rng.choice([3, 88], n),
                       "anweight": rng.random(n) + 0.1, "stratum": rng.integers(1, 5, n),
                       "psu": rng.integers(1, 30, n), "mode": rng.choice([1, 2, 3, 4, 9], n)})
    with zipfile.ZipFile(tmp_path / "ESS11e04_2.zip", "w") as z:
        z.writestr("ESS11e04_2.csv", df.to_csv(index=False))
    src = md.ess_sources(tmp_path)[3]
    out, rep = md.read(src)
    assert set(out.iso3) == {"GBR", "CZE", "NAM"}                    # "NA" is Namibia, not missing
    assert rep["unmapped codes"] == ["XX"]
    assert out.lifesat.dropna().isin([0, 5, 10]).all() and out.happy.dropna().eq(3).all()
    assert out.ladder.isna().all() and out["round"].eq(11).all()
    codes = df[df.cntry.isin(["GB", "CZ", "NA"])]["mode"].map({1: "f2f", 2: "video", 3: "web", 4: "paper"})
    assert out["mode"].tolist() == codes.fillna("unknown").tolist()


def test_ess_round_9_has_no_mode_and_czechia_uses_semicolons_and_decimal_commas(tmp_path):
    df = pd.DataFrame({"cntry": ["CZ", "CZ"], "stflife": [5, 8], "happy": [7, 88],
                       "anweight": ["1,60491336291944", ",300169368028698"], "stratum": [1440, 1440],
                       "psu": [20461, 20456], "mode": [3, 4]})
    with zipfile.ZipFile(tmp_path / "ESS11SC_CZ_e03.zip", "w") as z:
        z.writestr("ESS11SC_CZ_e03.csv", df.to_csv(index=False, sep=";"))
    out, _ = md.read(md.ess_sources(tmp_path)[4])
    assert np.allclose(out.weight, [1.60491336291944, 0.300169368028698])
    assert out["mode"].tolist() == ["web", "paper"] and out.happy.isna().tolist() == [False, True]
    r9 = pd.DataFrame({"cntry": ["FI"], "stflife": [8], "happy": [8], "anweight": [1.0], "stratum": [1], "psu": [1]})
    with zipfile.ZipFile(tmp_path / "ESS9e03_3.zip", "w") as z:
        z.writestr("ESS9e03_3.csv", r9.to_csv(index=False))
    out9, _ = md.read(md.ess_sources(tmp_path)[0])
    assert out9["mode"].tolist() == ["f2f"]


def test_evs_wvs_reader_labels_the_studies(tmp_path):
    rng = np.random.default_rng(4)
    n = 100
    df = pd.DataFrame({"cntry_AN": rng.choice(["DE", "JP"], n), "A170": rng.choice([-2, -1, 1, 10], n),
                       "gwght": rng.random(n) + 0.5, "study": rng.choice([1, 2], n)})
    with zipfile.ZipFile(tmp_path / "F00012158-EVS_WVS_Joint_Csv_v5_0.zip", "w") as z:
        z.writestr("EVS_WVS_Joint_Csv_v5_0.csv", df.to_csv(index=False))
    out, _ = md.read(md.evs_wvs_source(tmp_path))
    assert set(out["sample"]) == {"EVS", "WVS"}
    assert out.lifesat.dropna().isin([1, 10]).all()
    assert (out.lifesat.notna().sum()) == df.A170.isin([1, 10]).sum()


def test_a_missing_column_is_reported(tmp_path):
    synthetic.gfs_csv(tmp_path / "gfs.csv")
    with pytest.raises(KeyError, match="WB_TODAY_Y4"):
        md.read(md.gfs_source(tmp_path / "gfs.csv", 4))
