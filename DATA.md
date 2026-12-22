# Data registry

Status on 15 December 2026. Protocol version 1.0 was frozen on 9 December 2026 (doi:10.5281/zenodo.25015047) and registered on the GFS Registry on 14 December 2026 (doi:10.17605/OSF.IO/WJKER). The analysis code was deposited on Zenodo on 15 December 2026 (doi:10.5281/zenodo.25232437, files restricted), before any of the restricted files was opened. Files fetched by `scripts/00_fetch_public.py` are pinned by SHA-256 in `data/pins.sha256` (38 files, the World Bank classification added on 1 December). The hashes of the WHR 2026 file, its Statistical Appendix and the GFS waves 1-2 file equal those of the copies used in the pilot.

## Public sources fetched by script (data/raw/)

| Source | Files | Terms | Use |
|---|---|---|---|
| World Happiness Report, files.worldhappiness.report | Data for Figure 2.1 of editions 2020-2026, statistical appendices 2020-2026, reports 2020-2026 | free download, cite the report | reference ranking, three-year means since 2012, contributions 2020-2026, Table 2.1 coefficients of each edition |
| Gallup, Country Data Set Details (February 2026) | World_Poll_Dataset_Details_022026.pdf | Gallup methodology document, not redistributed | interview mode by country and year |
| Global Flourishing Study, waves 1-2 non-sensitive global file, osf.io/c8hbk | gfs_all_countries_wave2.csv, GFS_codebook_wave2.pdf | open, cite doi:10.17605/OSF.IO/3JTZ8 | pilot (seen), question offsets, exploratory pooled run of the companion experiment |
| Penn World Table 11.0 through FRED, 10.01 through ALFRED (vintage 2025-10-01) | ten CSV series (Venezuela, Yemen, Finland) | CC BY 4.0 (PWT) | origin of the $89 |
| IMF World Economic Outlook through the IMF DataMapper, accessed 30 November 2026 | PPPPC, NGDP_RPCH, LP for Venezuela (JSON) | free with attribution | Venezuela's GDP per head (input X10) |
| World Bank, historical income classifications (OGHIST.xlsx), fetched 1 December 2026 | column FY26 of the sheet Country Analytical History | CC BY 4.0 (World Bank data) | high-income subsets (input X2 and calibration). The file gains a column every July, so its pin holds for the version of 1 December 2026 |

Venezuela's IMF-based GDP per head in 2021 international dollars: 2021 level from PPPPC (5,453), carried forward with real growth and population: 6,281 (2022), 6,619 (2023), 7,181 (2024), 7,797 (2025). Geometric mean 2023-2025: 7,183 (log 8.879), against the WHR's $89 (log 4.49).

WHR regions are not in the 2022-2026 files. They come from the column Regional indicator of the 2020 and 2021 Figure 2.1 files, which match 131 of the 147 countries of 2026 by name and 13 more once names are harmonised (for instance Czech Republic and Czechia). Belize, Oman and Somalia, absent from both files, are assigned to Latin America and Caribbean, Middle East and North Africa, and Sub-Saharan Africa.

## Sources downloaded by hand (data/restricted/, not tracked)

| Source | Where | Access | Status |
|---|---|---|---|
| GFS wave 3, non-sensitive global (waves 1-3 in one file) | view-only link to the files of OSF project 8pq7e, sent by COS (G. Solmaz-Ratzlaff) on 15 December 2026 after accepting the registration; the link is private and not recorded here | GFS Registry preregistration, doi:10.17605/OSF.IO/WJKER | downloaded 15 December 2026 to Sam's computer only (`~/whr_restricted`, not in this repository), extracted by macOS, not opened (log below); analysed on Sam's machine only, private to the registration's contributors until public |
| European Social Survey: ESS9 integrated file (edition 3.3), ESS10 integrated file (edition 3.3), ESS10 self-completion integrated file (edition 3.2), ESS11 integrated file (edition 4.2), ESS11 Czechia self-completion data (country-specific file, edition 3, country documentation page) | ess.sikt.no (Data Portal) | free registration | downloaded 1 December 2026, archives not extracted (log below) |
| Joint EVS/WVS 2017-2022, version 5.0 | GESIS (ZA7505) or worldvaluessurvey.org | free registration | downloaded 1 December 2026, archive not extracted (log below) |
| WHR country-year panel behind Table 2.1 | WHR editors (info@worldhappiness.report) | on request | requested on 1 December 2026; not shared, since Gallup has not allowed the WHR team to share it for about three years; the team asked Gallup for an exception |
| WHR team's re-estimates of Table 2.1, column 1, and the rules of the published decomposition | e-mails from J. F. Helliwell for the WHR team, 2, 4 and 5 December 2026; workbook `Table21_Dystopia_replication_2026-12-03.xlsx` (received 5 December, SHA-256 c2cf9645ad5c7a8162d864d12475927c36be9fd18215533626e17581cbd3eee0), kept in `data/restricted/whr_team` (git-ignored, not published without the WHR team's agreement) | permission to use the results in any way | results in `data/external/whr_team_table21_col1.csv` and the 12 imputed countries in `data/external/whr_team_imputed_2026.csv` (both tracked), used as levels of X10, X11 and X13 |
| Gallup World Poll microdata | PG library only | institutional licence | not available: the PG library has no access (reply of 2 December 2026), and no other source is used, so the analyses that would need them are not part of the protocol |

Record here, at download: file name, version or edition, date, SHA-256, and who downloaded it. The editions above are the latest listed on 1 December 2026; if the portal serves a newer one, record the edition actually downloaded.

| File | Edition | Downloaded | By | SHA-256 |
|---|---|---|---|---|
| ess/ESS9e03_3.zip | ESS9 integrated file, 3.3 | 1 December 2026 | S. Lo Piano | 73eaaa1d7c5c212de84707a9e77eddc10482ea6db9ca6312da785032a6f4f465 |
| ess/ESS10e03_3.zip | ESS10 integrated file, 3.3 | 1 December 2026 | S. Lo Piano | fa1bb877e1b31cd1cd37cfdefc578a4786b4cfe2904be414f06166d6d05ae98c |
| ess/ESS10SCe03_2.zip | ESS10 self-completion integrated file, 3.2 | 1 December 2026 | S. Lo Piano | 5c66ba0e8b7d887d9307936a533e9a2e81bff5ec5376af24f7f1fc8e16330868 |
| ess/ESS11e04_2.zip | ESS11 integrated file, 4.2 | 1 December 2026 | S. Lo Piano | 6671735fef51d1a7eebd17b9f8b7b9a45f37804bb096d19dad25e3af384584f6 |
| ess/ESS11INTe04_1.zip | ESS11 data from the interviewer's questionnaire, 4.1 (not used) | 1 December 2026 | S. Lo Piano | 710ae580ff1d69d0a3a14718254126cbfd36765df91ac584c0f98affe71d765a |
| ess/ESS11SC_CZ_e03.zip | ESS11 Czechia, self-completion data, 3 | 1 December 2026 | S. Lo Piano | 6e38bbbf0ff9f8c9397dba0116844d01501119ee08614c003f2ccdb4a39d11d0 |
| ess/ESS11SCCF_CZ_e02.zip | ESS11 Czechia, self-completion contact forms, 2 (not used) | 1 December 2026 | S. Lo Piano | 6d7b04f4658135871bc0b38018127037529e2eca3980ceda5e7a5875a0888c2e |
| ess/ESS11csCZe01.sav | ESS11 Czechia, a 38 KB SPSS file, too small to be the main data (not used, not opened) | 1 December 2026 | S. Lo Piano | 203c2a3346c971b75497677c9b1256c2bfb0c32a1e4c8d1dff963d1cf719f239 |
| evs_wvs/F00012158-EVS_WVS_Joint_Csv_v5_0.zip | Joint EVS/WVS 2017-2022, 5.0 | 1 December 2026 | S. Lo Piano | 15d2adcf37d5e5adeb6c632feb53642dfa5f02157f33df3fd3f9c7e428f7e7a1 |
| 8pq7e-osfstorage-archive.zip (Sam's computer) | GFS waves 1-3 non-sensitive global, archive of the files of OSF project 8pq7e (CSV, SAV, DTA), 125,030,542 bytes | 15 December 2026 | S. Lo Piano | 7c01de66a607d34add239e438bf30ed6aa5f0874084b807df80f1f3782fe7028 |
| 8pq7e-osfstorage-archive/gfs_all_countries_Y1_Y2_Y3.csv (Sam's computer) | CSV in that archive, 169,152,496 bytes (used) | 15 December 2026 | S. Lo Piano | 925f4993516dcedfed789725135f8dbf04a819f47bcf1b0555b1766aeae13733 |
| 8pq7e-osfstorage-archive/gfs_all_countries_Y1_Y2_Y3.sav (Sam's computer) | SPSS version, 102,330,644 bytes (not used; extracted copy deleted on 15 December 2026, still in the archive) | 15 December 2026 | S. Lo Piano | d10c7dbccac4fe46f0d5a855f148e81b07aa8105ae9d308f0311fb381404018d |
| 8pq7e-osfstorage-archive/gfs_all_countries_Y1_Y2_Y3.dta (Sam's computer) | Stata version, 529,443,382 bytes (not used; extracted copy deleted on 15 December 2026, still in the archive) | 15 December 2026 | S. Lo Piano | 123ded659a053030e400ea9cada0f76cfe35d738bc448e44c664355be83adc91 |

On 1 December 2026 the archives above were checksummed and the names of their members were listed, without extracting them. Each archive of an integrated ESS file holds one CSV file and its codebook (HTML), each Czech archive a CSV file, the same data in SPSS format and notes to the data, and the EVS/WVS archive one CSV file. Neither the data nor the codebooks, which may contain frequency tables, are opened before the protocol is frozen.

On 15 December 2026 the GFS archive was downloaded to Sam's computer, where macOS extracted it into `8pq7e-osfstorage-archive/`. Its checksums were computed there through a read-only connection to that folder, without reading the data or copying them anywhere: the archive passes unzip's integrity test and the three extracted files are identical to its members. The data and the wave 3 documentation are opened only after the analysis code has been deposited on Zenodo.

On 15 December 2026 the five ESS archives used (rounds 9, 10 and 11, round 10's self-completion file and Czechia's self-completion file of round 11) and the EVS/WVS archive were copied, unopened, from the analysis workspace to `~/whr_audit_runs/data/` on Sam's computer, together with a snapshot of the code and the three public files it reads (the WHR 2026 data for Figure 2.1, Gallup's Country Data Set Details and the IMF series for Venezuela). There every file was checked against the SHA-256 above and against `data/pins.sha256`, and the copies are read-only to the analysis. Gallup's mode table derived there from the pinned PDF is byte-identical to the one derived in the analysis workspace (SHA-256 43ea8a302e5f0f5b5d1abb611f8e3cd28250264ae122e40cdeaf0e31e65549ef). The confirmatory analysis runs on Sam's computer, in the Claude Science virtual machine, which reads `~/whr_restricted` and `~/whr_audit_runs` without being able to change them.

The coefficients of each edition's regression table (column 1, the ladder equation) for 2020-2026 were transcribed on 15 December 2026 into `data/external/table21_editions.csv`, with the page of the pinned PDF they come from. WHR 2021 prints the regression as Table 11 of its Statistical Appendix. For 2020 and 2021, whose Figure 2.1 files also give the factor values, the published bars imply the same coefficients to the printed precision, and the 2026 ones equal the published column used throughout.

The ranges of ranks that WHR 2026 prints in brackets beside each rank of Figure 2.1 (pages 23-25 of the pinned PDF) were transcribed on 22 December 2026 into `data/external/whr2026_rank_ranges.csv`, for a descriptive comparison outside the protocol (DEVIATIONS.md). Their ranks, names and scores agree exactly with the data for Figure 2.1, which `whraudit.whr.rank_ranges` checks whenever it reads them.
