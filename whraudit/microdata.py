"""Readers of the survey microdata (protocol, Section 3): the GFS, the ESS and
the joint EVS/WVS file, each read into one standard frame.

Variable names and codes are configuration. The defaults for the GFS are the
names of the open waves 1-2 file, with the wave number in place of {w}; those
of GFS wave 3, the ESS and the EVS/WVS file are taken from their
documentation and confirmed against their codebooks once the analysis code
has been deposited. A reader stops with the list of columns it could not
find, and any name changed then is recorded in DEVIATIONS.md before results
are computed.

Standard frame, one row per respondent of a sample with a positive weight
(for the GFS, the respondents of the wave): dataset, round (GFS wave or ESS
round; 1 for EVS/WVS), sample (file or study), iso3, mode ('unknown' where
the mode column is blank), weight, stratum, psu, and the answers ladder,
lifesat and happy, NaN where missing or not asked. Answers outside the valid
values (missing codes, blanks, anything else) are missing.
"""
import io
import zipfile
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
import pandas as pd

from . import whr

QUESTIONS = ["ladder", "lifesat", "happy"]
COLUMNS = ["dataset", "round", "sample", "iso3", "mode", "weight", "stratum", "psu"] + QUESTIONS

# GFS country codes (open waves 1-2 codebook), 23 countries
GFS_COUNTRIES = {1: "ARG", 2: "AUS", 3: "BRA", 4: "EGY", 5: "DEU", 6: "IND", 7: "IDN", 8: "ISR",
                 9: "JPN", 10: "KEN", 11: "MEX", 12: "NGA", 13: "PHL", 14: "POL", 16: "ZAF",
                 17: "ESP", 18: "TZA", 19: "TUR", 20: "GBR", 22: "USA", 23: "SWE", 24: "HKG",
                 25: "CHN"}
GFS_MODES = {1: "f2f", 2: "tel", 3: "web"}      # CAPI, CATI, CAWI


@dataclass
class Source:
    """One file of a dataset.

    path: a CSV file, or a ZIP archive with member the CSV inside it.
    names: question or design variable -> column name ({w}: the GFS wave);
        a variable mapped to None is absent (a question not asked, no mode
        column, no design variables).
    values: the valid answer values.
    mode: the mode of every interview when the file has no mode column.
    mode_codes: values of the mode column -> mode labels.
    country_codes: 'gfs' (numeric GFS codes) or 'iso2'.
    sample: label of the file; study_codes, if names['study'] is set, label
        the samples of a file that holds several studies.
    sep, decimal: the field separator and the decimal mark of the CSV file.
    """
    dataset: str
    round: int
    path: Path
    member: str = None
    names: dict = field(default_factory=dict)
    values: tuple = tuple(range(0, 11))
    mode: str = None
    mode_codes: dict = None
    country_codes: str = "iso2"
    sample: str = None
    study_codes: dict = None
    sep: str = ","
    decimal: str = "."


GFS_NAMES = {"country": "COUNTRY", "ladder": "WB_TODAY_Y{w}", "lifesat": "LIFE_SAT_Y{w}",
             "happy": "HAPPY_Y{w}", "weight": "ANNUAL_WEIGHT_C{w}", "stratum": "STRATA",
             "psu": "PSU", "mode": "MODE_ANNUAL"}

ESS_NAMES = {"country": "cntry", "ladder": None, "lifesat": "stflife", "happy": "happy",
             "weight": "anweight", "stratum": "stratum", "psu": "psu", "mode": "mode"}
# variable mode of rounds 10 and 11 (codebooks); 9, not available, is missing
ESS_MODES = {1: "f2f", 2: "video", 3: "web", 4: "paper"}

EVS_WVS_NAMES = {"country": "cntry_AN", "ladder": None, "lifesat": "A170", "happy": None,
                 "weight": "gwght", "stratum": None, "psu": None, "mode": None, "study": "study"}


def gfs_source(path, wave, names=None, **kw):
    n = dict(GFS_NAMES, **(names or {}))
    n = {k: (v.format(w=wave) if isinstance(v, str) else v) for k, v in n.items()}
    return Source("GFS", wave, Path(path), names=n, mode_codes=dict(GFS_MODES), country_codes="gfs",
                  sample=f"GFS wave {wave}", **kw)


def ess_sources(folder, names=None):
    """The ESS files of the protocol: integrated files of rounds 9-11, the
    self-completion integrated file of round 10 and Czechia's self-completion
    file of round 11 (archives as downloaded, data/restricted/ess). Round 9
    has no mode variable and was face-to-face; Czechia's file is
    semicolon-separated with decimal commas."""
    folder = Path(folder)
    files = [("ESS9e03_3", 9, False, ","), ("ESS10e03_3", 10, True, ","), ("ESS10SCe03_2", 10, True, ","),
             ("ESS11e04_2", 11, True, ","), ("ESS11SC_CZ_e03", 11, True, ";")]
    out = []
    for f, r, has_mode, sep in files:
        n = dict(ESS_NAMES)
        if not has_mode:
            n["mode"] = None
        n.update(names or {})
        out.append(Source("ESS", r, folder / f"{f}.zip", f"{f}.csv", names=n, mode=None if has_mode else "f2f",
                          mode_codes=dict(ESS_MODES) if has_mode else None, sample=f, sep=sep,
                          decimal="," if sep == ";" else "."))
    return out


def evs_wvs_source(folder, names=None):
    folder = Path(folder)
    return Source("EVS/WVS", 1, folder / "F00012158-EVS_WVS_Joint_Csv_v5_0.zip",
                  "EVS_WVS_Joint_Csv_v5_0.csv", names=dict(EVS_WVS_NAMES, **(names or {})),
                  values=tuple(range(1, 11)), sample="EVS/WVS", study_codes={1: "EVS", 2: "WVS"})


def _open(src):
    if src.member is None:
        return open(src.path, "rb")
    z = zipfile.ZipFile(src.path)
    return io.BufferedReader(z.open(src.member))


def _header(src):
    with _open(src) as f:
        return pd.read_csv(f, nrows=0, sep=src.sep).columns.tolist()


def read(src, iso2=None):
    """The standard frame of one source, and a report of what was left out."""
    wanted = {k: v for k, v in src.names.items() if v is not None}
    cols = _header(src)
    missing = [v for v in wanted.values() if v not in cols]
    if missing:
        raise KeyError(f"{src.sample}: columns not found: {missing}")
    with _open(src) as f:
        raw = pd.read_csv(f, usecols=list(set(wanted.values())), dtype=str, keep_default_na=False, sep=src.sep)

    def num(c):
        x = raw[c].str.strip()
        if src.decimal != ".":
            x = x.str.replace(src.decimal, ".", regex=False)
        return pd.to_numeric(x, errors="coerce")
    out = pd.DataFrame(index=raw.index)
    out["dataset"], out["round"] = src.dataset, src.round
    out["sample"] = src.sample
    if "study" in wanted and src.study_codes:
        out["sample"] = num(wanted["study"]).map(src.study_codes).fillna(src.sample)
    code = raw[wanted["country"]].str.strip()
    if src.country_codes == "gfs":
        out["iso3"] = pd.to_numeric(code, errors="coerce").map(GFS_COUNTRIES)
    else:
        if iso2 is None:
            cw = whr.countries()
            iso2 = dict(zip(cw.iso2, cw.iso3))
        out["iso3"] = code.map({k: v for k, v in iso2.items() if k})
    if "mode" in wanted:
        m = num(wanted["mode"])
        out["mode"] = (m.map(src.mode_codes) if src.mode_codes
                       else m.astype("Int64").astype(str).replace("<NA>", np.nan)).fillna("unknown")
    else:
        out["mode"] = src.mode or "unknown"
    out["weight"] = num(wanted["weight"])
    for v in ["stratum", "psu"]:
        out[v] = raw[wanted[v]].str.strip().replace("", np.nan) if v in wanted else np.nan
    valid = np.array(src.values, dtype=float)
    for q in QUESTIONS:
        if q in wanted:
            x = num(wanted[q])
            out[q] = x.where(x.isin(valid))
        else:
            out[q] = np.nan
    report = {"sample": src.sample, "round": src.round, "rows": len(out),
              "no country": int(out.iso3.isna().sum()),
              "unmapped codes": sorted(code[out.iso3.isna()].unique().tolist())[:50],
              "no weight": int((~(out.weight > 0)).sum()),
              "mode unknown": int((out["mode"] == "unknown").sum())}
    keep = out.iso3.notna() & (out.weight > 0)
    return out.loc[keep, COLUMNS].reset_index(drop=True), report


def read_all(sources, iso2=None):
    frames, reports = zip(*[read(s, iso2) for s in sources])
    return pd.concat(frames, ignore_index=True), list(reports)
