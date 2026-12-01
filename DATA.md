# Data registry

Status on 30 November 2026. Files fetched by `scripts/00_fetch_public.py` are pinned by SHA-256 in `data/pins.sha256` (37 files). The hashes of the WHR 2026 file, its Statistical Appendix and the GFS waves 1-2 file equal those of the copies used in the pilot.

## Public sources fetched by script (data/raw/)

| Source | Files | Terms | Use |
|---|---|---|---|
| World Happiness Report, files.worldhappiness.report | Data for Figure 2.1 of editions 2020-2026, statistical appendices 2020-2026, reports 2020-2026 | free download, cite the report | reference ranking, three-year means since 2012, contributions 2020-2026, Table 2.1 coefficients of each edition |
| Gallup, Country Data Set Details (February 2026) | World_Poll_Dataset_Details_022026.pdf | Gallup methodology document, not redistributed | interview mode by country and year |
| Global Flourishing Study, waves 1-2 non-sensitive global file, osf.io/c8hbk | gfs_all_countries_wave2.csv, GFS_codebook_wave2.pdf | open, cite doi:10.17605/OSF.IO/3JTZ8 | pilot (seen), question offsets, exploratory pooled run of the companion experiment |
| Penn World Table 11.0 through FRED, 10.01 through ALFRED (vintage 2025-10-01) | ten CSV series (Venezuela, Yemen, Finland) | CC BY 4.0 (PWT) | origin of the $89 |
| IMF World Economic Outlook through the IMF DataMapper, accessed 30 November 2026 | PPPPC, NGDP_RPCH, LP for Venezuela (JSON) | free with attribution | Venezuela's GDP per head (input X10) |

Venezuela's IMF-based GDP per head in 2021 international dollars: 2021 level from PPPPC (5,453), carried forward with real growth and population: 6,281 (2022), 6,619 (2023), 7,181 (2024), 7,797 (2025). Geometric mean 2023-2025: 7,183 (log 8.879), against the WHR's $89 (log 4.49).

## Sources downloaded by hand (data/restricted/, not tracked)

| Source | Where | Access | Status |
|---|---|---|---|
| GFS wave 3, non-sensitive global | link sent by COS after the GFS registration is accepted | GFS Registry preregistration | not accessed; analysed on Sam's machine only, private to the registration's contributors until public |
| European Social Survey: ESS9 integrated file (edition 3.3), ESS10 integrated file (edition 3.3), ESS10 self-completion integrated file (edition 3.2), ESS11 integrated file (edition 4.2), ESS11 Czechia self-completion data (country documentation page) | ess.sikt.no (Data Portal) | free registration | registered 1 December 2026, download started, not opened |
| Joint EVS/WVS 2017-2022 | GESIS (ZA7505) or worldvaluessurvey.org | free registration | not accessed |
| WHR country-year panel behind Table 2.1 | WHR editors (info@worldhappiness.report) | on request | requested on 1 December 2026, not received; awaited until 8 December 2026; if it arrives before the freeze it stays unopened until then |
| Gallup World Poll microdata | PG library, or a Gallup subscription | licence | asked the PG library on 1 December 2026; conditional analyses of protocol Section 5.3 |

Record here, at download: file name, version or edition, date, SHA-256, and who downloaded it. The editions above are the latest listed on 1 December 2026; if the portal serves a newer one, record the edition actually downloaded.

| File | Edition | Downloaded | By | SHA-256 |
|---|---|---|---|---|
|  |  |  |  |  |
