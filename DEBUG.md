# Debugging pass of 19 December 2026

Before submission, the code that produced the confirmatory results was checked against the protocol (version 1.0, doi:10.5281/zenodo.25015047) and the record of clarifications in `DEVIATIONS.md`, in seven steps: a trace of every item of the protocol to the code and its tests; a second implementation of the main experiment written from the protocol; independent recomputations of the sensitivity indices, of the calibration (in R), of the hypotheses, of the companion experiment and of the uncertainty tables; and static checks with coverage.

Each independent check is a script under `debug/`. Every script runs on public data and synthetic microdata in `tests/test_debug.py`, and on the author's computer each was run against the confirmatory outputs. While GFS wave 3 is not public, the numbers of those runs stay there, in `debug_report.md`, and this file gives only the verdicts.

## Findings

1. **Number of classes of the given-data indices.** The protocol sets M to the integer part of the cube root of the 2N points of A and B, with the example of 16 classes at 4,096 points. The code computes `floor((2N) ** (1/3))` in floating point, which falls just below the integer when 2N is a perfect cube, and so takes 15, 31 and 63 classes at N = 2^11, 2^14 and 2^17 instead of 16, 32 and 64. Only δ and the OT index of the continuous inputs (X3 and X14, and C3 and C7 in the companion experiment) at those sample sizes are affected: points of the convergence records of the confirmatory sequence (2^11 and 2^14) and of the exploratory continuation (2^17). The indices at the final N = 2^16 (M = 50), the hypotheses and every stopping decision are not: at each affected sample size and at each step that compares with one, in the main and the companion runs, the widest-interval criterion failed by a margin far larger than the effect of one class, so no run could have stopped there. Fixed with the author's agreement: `sensitivity.class_count` computes the exact integer cube root (`test_class_count_is_the_exact_cube_root`, with the protocol's example), the deviation is recorded in `DEVIATIONS.md`, the convergence records were replayed with the corrected code (scripts 22 and 32, whose check now leaves out only the sample sizes that the class count changes) and the continuation beyond the cap was run again (script 60), except for EVS/WVS: its rerun matched the earlier largest statistics at 2^17 and 2^18 and was stopped twice during 2^19 by the memory limit of the computer, so its continuation of 17 December is kept. Its results at 2^19 do not depend on the class count, and neither do its largest statistics at 2^17 and 2^18, which the Supplementary Material plots: they are set by the first-order indices of YC1 and by the δ of C4, a categorical input.
2. **Normal quantile of the WHR intervals.** The protocol writes s_c = (upper − lower) / (2 × 1.96); the code divides by 2 × 1.959964. The relative difference in s_c is 2 × 10^-5, too small to change any reported figure. Recorded as a clarification in `DEVIATIONS.md`.
3. **Huber fits that stop at the iteration limit.** The Huber M-estimator (X11) is solved by iteratively reweighted least squares with at most 50 iterations and a tolerance of 10^-8. A small share of the fits reaches the limit before meeting the tolerance, and the code does not report it, whereas the protocol asks for non-convergence to be reported. Run to convergence, these fits change no rank, count or indicator output and change the decomposition's continuous outputs of a few runs negligibly (report on the author's computer). They are now counted over every run of the experiment, with what completing them would change (`pipeline.huber_check`, `scripts/23_huber_check.py`), and reported in the Supplementary Material (section on the convergence of the sequential design), as the protocol asks. `DEVIATIONS.md` lists this addition apart from the deviations, among the reports that the protocol asks for.
4. **Choices made in the code and not recorded in `DEVIATIONS.md`.** They were fixed in the code deposited on 15 December 2026, before any confirmatory result, and have been added to the record of clarifications:
   - δ for continuous outputs uses Gaussian kernel densities of the sample binned on 256 equal bins spanning the range plus four bandwidths on each side, with Scott's rule, max(sd, range/100) n^(−1/5), for the whole sample and for each class (`sensitivity.GivenData`);
   - the Shapley effects of X12 take as value of a set S of factors the variance of the linear predictor explained by S, βᵀ Σ_{·S} Σ_{SS}⁻¹ Σ_{S·} β with the sample covariance Σ of the factors of the decomposed countries (exact for Gaussian factors, the linear projection otherwise);
   - the class-mean shifts of a vector output (Y5, YC2) are averaged over its components with equal weights;
   - the Huber M-estimator uses Huber's ψ with c = 1.345 and the normalised median absolute residual as scale, re-estimated at each step, as statsmodels' RLM does.

Not a finding, but a note for the reader of H2: its decision rests on bootstrap quantiles at 0.5%, which carry a Monte Carlo error that the separate bootstrap of `debug/hypotheses_check.py` measures; the report on the author's computer gives the margins.

## Checks and verdicts

| Step | Check | Script and tests | Verdict |
|---|---|---|---|
| 1 | Protocol traced to the code | table below | findings 1 and 2; four unrecorded clarifications (finding 4) |
| 2 | Second implementation of Eq. (1), the ranking and the decomposition, from the protocol and the raw files, sharing only the input encoding and the counter-based normal draws | `debug/second_model.py`; `test_second_model_agrees_with_the_pipeline` | on 2,000 points of the confirmatory matrix A every rank, count and indicator output is equal and the continuous outputs agree to rounding error; with the code's quantile (finding 2) the scores agree to machine precision |
| 3 | δ, OT and its parts, and the class-mean shifts, recomputed from the stored outputs of A and B | `debug/indices_check.py`; `test_given_data_matches_the_estimator`, `test_w2_matches_the_estimator`, `test_indices_recomputed_from_a_small_run` | all 600 indices and all shifts equal to rounding error |
| 3 | First- and total-order indices from SALib's own sampler and estimators on a new design of 2^12 base points, aggregated over components as in Gamboa et al. (2014) | `debug/indices_check.py` | agree with the confirmatory estimates within Monte Carlo error (z-scores consistent with a standard normal); indices that are zero by construction are zero in both |
| 3 | Class count at the sample sizes where 2N is a perfect cube | `debug/indices_check.py` (`class_count_effect`); `test_cube_root_floor` | finding 1 |
| 4 | DerSimonian–Laird estimate and Q-profile intervals of the calibration (95%, X2–X3) and of H3 (99%) | `debug/calibration_check.R` (metafor 5.0-1) | equal to machine precision once metafor's root finder is given the same tolerance |
| 4 | Design-based variances of the GFS wave 3 and ESS round 11 country means | `debug/calibration_check.R` (survey 4.5) | valid answers and means equal; the Rao–Wu bootstrap variances and the linearised variances agree within the bootstrap's Monte Carlo error |
| 5 | H1 and H2 recomputed from the GFS wave 3 microdata, with a separate Rao–Wu bootstrap; H4 with a fresh bootstrap of the base rows; H5 from the stored replicates | `debug/hypotheses_check.py`; `test_hypotheses_recomputed_on_synthetic_data` | point estimates equal; bounds of H1, H2 and H4 within Monte Carlo error; H5 equal; every verdict as reported |
| 5 | Second implementation of the companion experiment, 20 runs of each dataset (GFS wave 3, ESS, EVS/WVS) | `debug/companion_check.py`; `test_second_companion_agrees_with_the_pipeline` | country sets equal; scores and YC1 agree to rounding error; YC2–YC4 equal |
| 5 | Rank interval of every country, from the second model's scores, and the summaries of the outputs | `debug/ua_check.py`; `test_indices_recomputed_from_a_small_run` | equal; the bootstrap intervals of the probabilities within Monte Carlo error |
| 5 | Huber fits run to convergence | report on the author's computer | finding 3 |
| 6 | Lint (ruff 0.16.9, its default rules) | `ruff check whraudit scripts debug tests` | no finding points to an error: the zips pair sequences of equal length, the reassigned loop variables are deliberate, one unused variable and two unused imports are in reporting code and tests; the rest are style |
| 6 | Branch coverage of the test suite (pytest-cov) | `pytest --cov=whraudit --cov-branch` | 94–100% for the modules that compute results (experiment, sensitivity, calibration, companion, hypotheses, survey, microdata, whr, pipeline, report); their uncovered lines are error branches. `gallup.py` is covered only through its cached output, `history.py`, `cli.py` and `results.py` through tests that run the scripts in subprocesses, which coverage does not count |
| 6 | The table parsed from Gallup's Country Data Set Details, against the document's text read with another library | `debug/gallup_check.py` | 60 of 60 sampled rows carry the country, year and number of interviews on the cited page; the modes agree with the mode text in all 58 single-mode rows; the interviews by mode add up to the total in all 2,824 rows marked ok |
| 6 | Screening against the dummy | `test_screening_against_the_dummy` | a test was missing; added |

## Trace of the protocol to the code

| Protocol item | Code | Tests | Independent check |
|---|---|---|---|
| Eq. (1), scores m + ε + u − δ + q | `experiment.scores` | `test_the_model_runs_through_the_sensitivity_driver`, `test_published_outputs` | second model |
| X1 sampling realisation, ε_c ~ N(0, s_c²) | `experiment.scores`, `experiment.normals` (SplitMix64, Box–Muller), `whr.panel` (s_c from the whiskers) | `test_normals_are_standard_and_deterministic`, `test_sampling_draws_have_the_window_standard_errors` | second model; finding 2 |
| X2 calibration of τ, X3 position within its 95% interval | `calibration.design_error`, `experiment.scores` | `test_dersimonian_laird_and_q_profile_with_equal_variances`, `test_q_profile_bounds_are_zero_without_heterogeneity`, `test_q_profile_coverage_is_exact`, `test_gaps_add_the_two_variances` | R (metafor, survey); second model |
| X4 error structure, u = τ(√ρ g + √(1−ρ) z), ρ = 0.5 within mode groups or regions | `experiment.scores`, `experiment.windows` (mode groups of the window) | `test_the_model_runs_through_the_sensitivity_driver` | second model |
| X5 realisation of errors (z, g, mode effects, offsets outside the GFS) | `experiment.scores` (streams of `experiment.normals`) | `test_normals_are_standard_and_deterministic` | second model |
| X6 interview mode, effects of the panel model drawn from their sampling distribution | `calibration.mode_panel`, `mode_design`, `mode_effects`; `experiment.scores` | `test_mode_effects_recover_the_shares_effects`, `test_mode_panel_takes_the_window_of_each_edition` | second model (the draws and the adjustment; the panel regression is statsmodels' OLS) |
| X7 question offsets | `calibration.question_offsets`, `calibration.gfs_wave_means`; `experiment.scores` | `test_offsets_use_the_region_or_all_gfs_countries`, `test_wave_means_for_the_offsets` | second model; R (wave 3 means) |
| X8 pooling window, Gallup sample weights | `experiment.windows`, `gallup.window`, `gallup.country_years` | `test_windows` | second model; Gallup spot check |
| X9 anchor statistic, from the worse end | `experiment.decomp_config` | `test_anchor_orientation` | second model |
| X10 GDP data (IMF and the WHR team's value for Venezuela, or Venezuela left out of the decomposition) | `whr.venezuela_log_gdp`, `experiment.decomp_config` | `test_x10_and_x13_change_the_decomposed_set` | second model (IMF series recomputed) |
| X11 coefficients (published, OLS, Huber, the team's three re-estimates) | `experiment.decomposition_outputs`, `experiment.huber`, `whr.coefficients` | `test_huber_matches_statsmodels`, `test_transcribed_coefficients_reproduce_the_published_bars` | second model (statsmodels RLM); finding 3 |
| X12 importance notion (mean absolute contribution, Shapley effects, LMG) | `experiment.decomposition_outputs`, `experiment._shapley_weights` | `test_shapley_and_lmg_match_the_pilot`, `test_published_table20_shares` | second model; finding 4 |
| X13 imputed factor values | `whr.imputed_iso3`, `experiment.decomp_config` | `test_x10_and_x13_change_the_decomposed_set` | second model |
| X14 dummy | not used by the model | `test_seeds_get_no_given_data_index_and_intervals_cover` | index recheck (exact zeros) |
| Y1–Y5 (ranking) | `experiment.ranking_outputs` | `test_published_ranking`, `test_published_outputs` | second model |
| Y6–Y10 (decomposition) | `experiment.decomposition_outputs` | `test_published_decomposition`, `test_published_table20_shares`, `test_published_outputs` | second model |
| Uncertainty analysis (probabilities, intervals of outputs and of every country's rank) | `report.ua_table`, `report.rank_table`, `experiment.all_ranks` | `test_pipeline_end_to_end` | `debug/ua_check.py` |
| Design-based variances (Rao–Wu bootstrap of PSUs within strata) | `survey.psu_structure`, `survey.rao_wu`, `survey.replicates`, `calibration.country_replicates` | `test_psu_structure_rules`, `test_multipliers_sum_to_the_number_of_psus_in_each_stratum`, `test_bootstrap_variance_matches_the_linearised_variance`, `test_counts_drop_missing_answers_item_by_item` | R (survey) |
| Microdata readers (GFS, ESS, EVS/WVS) | `microdata.read` and the sources | `test_gfs_reader_keeps_the_wave_and_drops_missing_codes` and the other four reader tests | R reads the GFS and ESS files on its own and finds the same valid answers |
| Companion inputs C1–C7 and outputs YC1–YC4 | `companion.build`, `weightings`, `dominant_modes`, `transform`, `statistics`, `scores`, `run` | the nine tests of `test_companion.py` | second implementation of the companion |
| First-order (Saltelli 2010) and total-order (Jansen 1999) indices; aggregation over the components of Y5 and YC2 (Gamboa et al. 2014) | `sensitivity.sobol_indices`, `Design` | `test_sobol_indices_of_ishigami`, `test_variance_based_estimators_equal_salib`, `test_design_doubling_keeps_the_runs` | SALib's sampler and estimators on a new design |
| δ with probability mass functions for integer outputs, kernel densities otherwise | `sensitivity.GivenData` | `test_delta_of_a_categorical_input` | exact recomputation; finding 4 |
| OT index with exact W2, split into location, scale and shape | `sensitivity.w2sq`, `sensitivity.GivenData` | `test_w2sq_exact`, `test_given_data_ot_equals_the_direct_computation`, `test_ot_of_a_linear_gaussian_model` | exact recomputation |
| Classes: M equiprobable classes for continuous inputs, levels for categorical ones; M/2 and 2M as checks; no given-data index for the seeds | `sensitivity.classes_of`, `sensitivity.analyse`, `pipeline.partition_checks` | `test_seeds_get_no_given_data_index_and_intervals_cover`, `test_parallel_and_serial_given_data_agree`, `test_pipeline_end_to_end` | finding 1 |
| Percentile bootstrap intervals over the base sample (1,000 replicates) | `sensitivity.bootstrap_rows`, `report.index_table` | `test_seeds_get_no_given_data_index_and_intervals_cover` | standard errors used in the z-scores of step 3 |
| Screening by the dummy | `report.index_table` | `test_screening_against_the_dummy` (added) | — |
| Agreement of importance orders, top-down correlation | `report.agreement`, `hypotheses.top_down`, `hypotheses.savage` | `test_top_down_is_the_correlation_of_savage_scores` | separate top-down formula in `debug/hypotheses_check.py` |
| Sequential design and convergence criteria (Sarrazin et al. 2016) | `sensitivity.sequential`, `convergence`, `converged`, `CRITERIA` | `test_sequential_doubling_keeps_runs_and_stops`, `test_companion_convergence_table_reproduces_the_stopping_rule` | stopping decisions read against finding 1 |
| H1 (99% bounds of three correlations, 2,000 PSU replicates) | `hypotheses.h1`, `hypotheses.correlations` | `test_h1_decisions_follow_the_upper_bounds` | separate implementation |
| H2 (crossing adjacent pairs, one-sided 0.5% bounds) | `hypotheses.h2` | `test_h2_detects_crossing_and_dominance` | separate implementation |
| H3 (99% Q-profile lower bound of σ² against 2τ*²) | `hypotheses.h3` | `test_h3_h4_h5_decisions` | R (metafor) |
| H4 (P(Finland first), 2,000 replicates of the base rows) | `hypotheses.h4` | `test_h3_h4_h5_decisions` | fresh bootstrap |
| H5 (largest total-order index of X2–X8 minus that of X1, for Y1) | `hypotheses.h5` | `test_h3_h4_h5_decisions` | recomputed from the stored replicates |
| Descriptive table of anchors by edition | `anchors.anchors_by_edition` | `test_anchors_on_a_synthetic_panel`, `test_transcribed_coefficients_reproduce_the_published_bars` | not rechecked |
| Convergence records and the continuation beyond the cap | `history.history`, `scripts/22_convergence_history.py`, `scripts/60_beyond_the_cap.py` | `test_replay_and_continuation`, `test_compare_history_needs_the_same_sizes` | finding 1 |

## How to run the checks

On public data and synthetic microdata: `python3 -m pytest tests/test_debug.py`. Against the outputs of a run (on the computer that holds them):

```
python3 -I debug/second_model.py --calibration <out>/calibration/calibration.npz --matrix <points of A, .npy>
python3 -I debug/indices_check.py --out <out> --calibration <out>/calibration/calibration.npz --save <folder>
python3 -I debug/hypotheses_check.py --out <out> --gfs <GFS waves 1-3 csv> --save <file>
python3 -I debug/companion_check.py --dataset ESS --ess <folder of the ESS archives>
python3 -I debug/ua_check.py --out <out> --calibration <out>/calibration/calibration.npz
python3 -I debug/gallup_check.py --pdf data/raw/gallup/World_Poll_Dataset_Details_022026.pdf
Rscript debug/calibration_check.R <out> <GFS waves 1-3 csv> <ESS11e04_2.zip> data/external/countries.csv <folder>
```
