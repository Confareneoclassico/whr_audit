# whr_audit

Uncertainty and sensitivity analysis of the World Happiness Report (WHR) ranking and of its six-factor decomposition. The analyst's choices in measuring, aggregating and explaining life evaluations are treated as uncertain inputs, and the uncertainty of the ranking and of the decomposition is apportioned among them.

Status: protocol version 1.0, frozen on 9 December 2026 (tag `prereg-v1.0`, Zenodo doi:10.5281/zenodo.25015047) and registered on the Global Flourishing Study Registry on 14 December 2026 (doi:10.17605/OSF.IO/WJKER). The analysis code (commit 98bd548) was deposited on Zenodo on 15 December 2026, before any confirmatory result was computed, with its files restricted until the paper was submitted and their checksums public (doi:10.5281/zenodo.25232437). Version 1.0.1 (doi:10.5281/zenodo.25233829) changes only the readers of the ESS files, as recorded in `DEVIATIONS.md`. Version 1.0.2 (doi:10.5281/zenodo.25482662), deposited on 21 December 2026, adds the scripts that report and replay the runs and continue them beyond the cap, the generator of the paper and its supplement, and the checks described in `DEBUG.md`. Version 1.0.3 (doi:10.5281/zenodo.25858820), deposited on 1 January 2027 with the submission of the paper, adds the comparison of the rank intervals with the ranges of ranks that the WHR publishes and the editions of the paper (named, anonymous, preprint), and changes no analysis. Every change since the first version that bears on an analysis is recorded in `DEVIATIONS.md`. The files of every version have been public since 21 December 2026, and the concept doi:10.5281/zenodo.25232436 resolves to the latest version. The exploratory pilot of 29 November to 1 December 2026 is archived in `pilot/` and disclosed in Appendix A of the protocol.

## Layout

`prereg/` holds the protocol (`preregistration.tex`, built with `latexmk -pdf`), the answers for the Global Flourishing Study Registry form (`gfs_registry_form.md`) and the steps of the freeze and of its Zenodo record (`zenodo_freeze.md`). `whraudit/` is the analysis code: the WHR data and the Gallup interview modes (`whr.py`, `gallup.py`), the main experiment (`experiment.py`), the estimators, bootstrap and convergence loop (`sensitivity.py`), the survey microdata (`microdata.py`, `survey.py`), the calibration (`calibration.py`), the companion experiment (`companion.py`), the decisions of H1-H5 (`hypotheses.py`), the tables (`report.py`, `anchors.py`), the tables, figures and facts of the paper (`results.py`), its LaTeX sources as single files (`latex.py`), the replay of the sequential design with a record of every sample size (`history.py`) and the steps that tie them together (`pipeline.py`). `scripts/` holds the numbered steps. `tests/` checks every part on public data and synthetic microdata. `pilot/` holds the exploratory scripts exactly as they were run, with their outputs. `DATA.md` is the data registry (sources, terms, access status) and `DEVIATIONS.md` records departures from the protocol and the rules fixed while writing the code.

## Reproducing the pilot

From the repository root, with the packages of `requirements.txt`:

    python3 scripts/00_fetch_public.py
    sh pilot/run_all.sh

`pilot/run_all.sh` writes the outputs to `pilot/output/` again. They should match the archived ones byte for byte.

## Running the confirmatory analysis

The environment is that of `requirements-lock.txt` (Python 3.10.12, run in the Claude Science virtual machine on the author's computer). The tests use public data and synthetic microdata only:

    python3 -m pytest

The steps read the restricted files where `DATA.md` places them and write to an output folder that stays on the author's computer, since it holds results from GFS wave 3. Run them in this order from the repository root (`--workers` sets the processes of the given-data indices):

    python3 -I scripts/10_calibration.py --gfs <gfs_all_countries_Y1_Y2_Y3.csv> --ess <ESS folder> --out <out>
    python3 -I scripts/20_experiment.py --out <out> --workers 3
    python3 -I scripts/23_huber_check.py --out <out>
    python3 -I scripts/30_companion.py --dataset GFS --gfs <csv> --out <out> --workers 3
    python3 -I scripts/30_companion.py --dataset ESS --ess <ESS folder> --out <out> --workers 3
    python3 -I scripts/30_companion.py --dataset EVS/WVS --evs-wvs <EVS/WVS folder> --out <out> --workers 3
    python3 -I scripts/40_hypotheses.py --out <out>
    python3 -I scripts/05_anchors.py --out <out>

Step `23` counts the Huber fits of X11 that reach their iteration limit, which the protocol asks to report. The exploratory pooled run of GFS waves 1-3 is `--dataset "GFS waves 1-3"`. Two reporting steps then save the statistics of convergence at the final N and the indices at N/2, recomputed on the same Sobol' points (`21` for the main experiment, `31` once for each companion run, with the dataset's arguments), and the last step writes the tables, figures and facts of the paper from the output folder and copies the templates `paper/manuscript.tex` (the paper) and `paper/supplement.tex` (its Supplementary Material, a separate document with its own references), with their shared `paper/preamble.tex` and the style of their references, `paper/plainnat-doi.bst` (plainnat with the DOIs of data sets and working papers printed too). The two documents cite each other's sections, tables and figures through the LaTeX package xr-hyper, so `--compile` builds them in turn (`manuscript.pdf`, `supplement.pdf`). The text that states findings (abstract, Results, Discussion, Conclusions) is kept with the results on the author's computer and passed with `--text`:

    python3 -I scripts/21_convergence_table.py --out <out>
    python3 -I scripts/31_companion_convergence_table.py --dataset GFS --gfs <csv> --out <out>
    python3 -I scripts/50_results.py --out <out> --paper <folder> --text <folder> --compile

`--edition` sets the identity that the paper carries and its layout, never a result: `named` (the default, with line numbers), `anonymous` (for anonymous review, without the author, the acknowledgements and the addresses of the study's own deposits) or `preprint` (named, without line numbers). What identifies the author is kept apart from the templates, in `paper/identity_named.tex` and `paper/deposits_named.bib`. A compiled build becomes one self-contained LaTeX source with its figures, zipped, for a journal (`--as paper`, the paper alone) or a preprint server (`--as preprint`, the paper and its Supplementary Material in one document):

    python3 -I scripts/52_sources.py --build <folder> --dest <new folder> --as paper

A track-changes version of each document between two builds (facts expanded, so that changed numbers are marked; a redrawn figure is shown crossed out above the new one) needs latexdiff:

    python3 -I scripts/51_track_changes.py --old <build> --new <build> --dest <folder>

Each run logged, at every N, only the largest value of each convergence statistic. Two more reporting steps replay the runs step for step from the same inputs, check that they reproduce them (except at the sample sizes whose statistics the exact number of classes changed, `DEVIATIONS.md`), and keep every index with its interval and the four statistics of every output and metric at every N (`22` for the main experiment, `32` once for each companion run, with the dataset's arguments):

    python3 -I scripts/22_convergence_history.py --out <out> --workers 3
    python3 -I scripts/32_companion_convergence_history.py --dataset GFS --gfs <csv> --out <out> --workers 3

Beyond the protocol, and reported apart as exploratory (`DEVIATIONS.md`), `60` carries one run past the cap of N = 2^16, up to `--m-max` (19 by default), with the same stopping rule, writing to a folder of its own:

    python3 -I scripts/60_beyond_the_cap.py --dataset main --out <out> --dest <folder> --workers 3

Given that folder, the Supplementary Material adds a section of its own on these runs, with a table and a figure that carries the figure of convergence on past the cap:

    python3 -I scripts/50_results.py --out <out> --beyond <folder> --text <folder> --paper <folder> --compile

The paper folder and the text hold results from GFS wave 3, so they stay on the author's computer like the output folder, and only the templates and their references are tracked. Variable names that differ from the defaults of `whraudit/microdata.py` are passed with `--names names.json`; any such change is recorded in `DEVIATIONS.md` before results are computed. Seeds are fixed in the code.

## Data that are not in this repository

`data/raw/` and `data/restricted/` are not tracked. Public files are fetched by script and pinned by hash. GFS wave 3 (after the registry grants access), the European Social Survey and the joint EVS/WVS file are downloaded by hand into `data/restricted/` as described in `DATA.md`. GFS wave 3 must stay with the contributors named in the GFS registration until the data are public.

## Licence

The code is released under the MIT licence (`LICENSE`) when the repository is made public. The data are not part of the repository and keep their own terms (`DATA.md`).
