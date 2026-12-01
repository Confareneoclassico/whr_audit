# whr_audit

Uncertainty and sensitivity analysis of the World Happiness Report (WHR) ranking and of its six-factor decomposition. The analyst's choices in measuring, aggregating and explaining life evaluations are treated as uncertain inputs, and the uncertainty of the ranking and of the decomposition is apportioned among them.

Status: preregistration in preparation (protocol version 0.2, not frozen). No confirmatory analysis has been run. The exploratory pilot of 29 November to 1 December 2026 is archived in `pilot/` and disclosed in Appendix A of the protocol.

## Layout

`prereg/` holds the protocol (`preregistration.tex`, built with `latexmk -pdf`) the answers for the Global Flourishing Study Registry form (`gfs_registry_form.md`) and the steps of the freeze and of its Zenodo record (`zenodo_freeze.md`). `scripts/` holds the numbered pipeline, so far `00_fetch_public.py`, which downloads every public source into `data/raw/` and checks it against `data/pins.sha256`. `pilot/` holds the exploratory scripts exactly as they were run, with their outputs. `DATA.md` is the data registry (sources, terms, access status) and `DEVIATIONS.md` records departures from the protocol once it is frozen.

## Reproducing the pilot

From the repository root, with the packages of `requirements.txt`:

    python3 scripts/00_fetch_public.py
    sh pilot/run_all.sh

`pilot/run_all.sh` writes the outputs to `pilot/output/` again. They should match the archived ones byte for byte.

## Data that are not in this repository

`data/raw/` and `data/restricted/` are not tracked. Public files are fetched by script and pinned by hash. GFS wave 3 (after the registry grants access), the European Social Survey and the joint EVS/WVS file are downloaded by hand into `data/restricted/` as described in `DATA.md`. GFS wave 3 must stay with the contributors named in the GFS registration until the data are public, and licensed Gallup data, if any, are never shared.
