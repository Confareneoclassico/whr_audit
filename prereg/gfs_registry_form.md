# GFS Registry form: answers to paste

Answers for the single template of the Global Flourishing Study Registry (osf.io/registries/gfs, "Add a Registration"), field by field, in the order of the GFS Guide to Preregistration (Waves 1, 2 & 3). Paste the text under each heading. Fields that ask for a choice give the option to select. The registration is submitted after the protocol is frozen and published on Zenodo, so that its PDF can be attached and its DOI cited (see the end of this file).

## Where to click

Sign in to OSF (osf.io) with the PG e-mail, so that the university can appear among the affiliated institutions, open the Global Flourishing Study Registry (osf.io/registries/gfs) and click Add a Registration in the navigation bar. Choose the only template (waves 1, 2 and 3) and click Create draft. The form saves itself every few seconds, so the draft can be filled in before the freeze and completed after it. Paste the answers below field by field. The title cannot be edited once the registration is confirmed, and changing an attachment before registering can make the registration fail, so attach only the frozen PDF, in the section Other, after the Zenodo record is published. Then click Register, choose to make the registration public immediately (this creates its DOI) and submit. The registration stays pending until every administrator approves it or 48 hours pass. COS staff then review it and, if they accept it, send view-only links to the wave 3 data through the OSF account.

## Metadata

### Title

Uncertainty and sensitivity analysis of the World Happiness Report ranking and its six-factor decomposition

### Description

The World Happiness Report ranks countries by the three-year mean of the Cantril ladder in the Gallup World Poll and explains each score with six factors measured from a benchmark called Dystopia. Its published uncertainty covers sampling error only. We register an uncertainty and sensitivity analysis that treats the analyst's choices in measuring, aggregating and explaining life evaluations as uncertain inputs and apportions the uncertainty of the ranking and of the decomposition among them, in a single experiment on the 147 countries of the 2026 report and a companion experiment on survey microdata. The Global Flourishing Study enters in three ways. Wave 3 tests whether the ladder and life satisfaction order countries alike (H1) and whether the ordering of adjacent countries can be reversed by increasing transformations of the 0-10 scale (H2). It also calibrates the country-level non-sampling error of national means against the World Happiness Report (H3), which then enters the experiment on the 2026 ranking, and it provides the scoring alternatives of the companion experiment. The full protocol, with the experiments, the other data sources and the exploratory results obtained before registration on the open waves 1 and 2, is attached and deposited on Zenodo.

### Contributors

Samuele Lo Piano (Administrator). The guide recommends a second administrator, for instance a co-author.

### Category

Uncategorized.

### Affiliated institutions

Gdansk University of Technology, if it appears as OSF-affiliated when logged in with the institutional e-mail. Otherwise leave blank.

### License

CC-By Attribution 4.0 International.

### Subjects

Social and Behavioral Sciences > Economics; Physical Sciences and Mathematics > Statistics and Probability > Statistical Methodology; Social and Behavioral Sciences > Sociology > Quantitative, Qualitative, Comparative, and Historical Methodologies.

### Tags

Global Flourishing Study, World Happiness Report, life evaluation, Cantril ladder, life satisfaction, sensitivity analysis, uncertainty analysis, multiverse analysis, rankings.

## Study information

### Research question

RQ1. How uncertain are the country ranks of the World Happiness Report 2026, in particular at the top, once non-sampling sources are propagated together with sampling error? RQ2. Which sources (sampling, country-level design error, interview mode, question, pooling window) drive that uncertainty? RQ3. In the same respondents, how much do country rankings depend on the question asked (ladder, life satisfaction, happiness) and on how the ordinal answers are scored? RQ4. How large is the country-level non-sampling error of national means of life evaluation, estimated by comparing surveys that ask the same or similar questions? RQ5 (not using GFS data) concerns the six-factor decomposition of the report and is specified in the attached protocol.

### Hypotheses

All hypotheses are directional and decided at a family-wise level of 5% with a Bonferroni correction over the five hypotheses of the protocol (intervals at 99%). Every threshold is treated as an uncertain parameter taking each value of a grid with equal probability, and the verdict is reported at every value, with the share of the grid at which the hypothesis holds. H1, H2 and H3 use GFS wave 3. H1: country means of WB_TODAY (ladder) and of LIFE_SAT (life satisfaction), computed on the same wave 3 respondents with the cross-sectional annual weights, order the countries differently, with each of three rank correlations (Spearman's rho, Kendall's tau-b, and the top-down correlation of Iman and Conover, 1987) below the threshold r*, with r* in {0.80, 0.90, 0.95, 0.99}. A correlation at the threshold or above would mean that the two questions order the countries in essentially the same way. H2: the share of pairs of countries adjacent in the wave 3 ladder ranking whose weighted response distributions cross (neither first-order stochastically dominates the other), so that some increasing transformation of the 0-10 scale reverses the order of their means (Bond and Lang, 2019), exceeds the threshold q*, with q* in {0.50, 0.75, 0.90}. H3: the country-level non-sampling error of national ladder means exceeds the threshold t*, with t* in {0.05, 0.10, 0.15, 0.20} ladder points, estimated from the differences between GFS wave 3 and World Happiness Report 2026 means of the same question (DerSimonian-Laird between-country variance divided by two). H4 and H5 concern the experiment on the 2026 ranking, to which GFS wave 3 contributes the calibration of H3 and the life-satisfaction offsets: the probability that Finland ranks first is below the threshold p*, with p* in {0.80, 0.90, 0.95, 0.99} (H4), and for Finland's rank the total-order sensitivity index of sampling error is smaller than the largest total-order index among the non-sampling inputs (H5). Rationale and pilot values on the open waves 1 and 2 are in the attached protocol (Section 3 and Appendix A): Spearman correlations 0.58 and 0.77, crossing pairs 22 of 22 and 20 of 22, non-sampling error 0.36 and 0.40.

### Registered Report

Not applicable.

## Data description

### Comparative datasets

World Happiness Report 2026, data for Figure 2.1 (public, files.worldhappiness.report): three-year country means with confidence intervals and the six factor contributions. Used as the reference ranking, for H3 and for the main experiment. Already seen and analysed (exploratory, disclosed in the protocol). Gallup World Poll Country Data Set Details, February 2026 (public): interview mode by country and year, used to code mode. Already seen. Penn World Table 11.0 and 10.01 (public): GDP data used by the report, seen. IMF World Economic Outlook through the IMF DataMapper (public): Venezuela's GDP per head at PPP, real growth and population, seen. World Bank historical income classifications (public): income groups for fiscal year 2026, used to define high-income countries, seen. European Social Survey rounds 9 to 11, with the self-completion files of round 10 and of Czechia in round 11 (public after registration, ess.sikt.no): life satisfaction and happiness, used for a second calibration of the non-sampling error and in the companion experiment. Downloaded on 1 December 2026, with the archives checksummed but not extracted. Not yet seen. Joint European Values Study and World Values Survey 2017-2022 file, version 5.0 (public after registration): life satisfaction, used in the companion experiment. Downloaded on 1 December 2026, archive checksummed but not extracted. Not yet seen. World Happiness Report country-year panel behind its Table 2.1 (requested from the editors, not shared under Gallup's terms). Re-estimates of that table's column 1 with Venezuela's data treated in three ways, shared by the WHR team, seen. Gallup World Poll microdata: not available to the author (no access through the university library), not used.

### Prior wave 1 and 2 preregistrations

Select: I do not have any prior preregistrations.

### Non-compliance

Leave blank.

## Variables

### Scale/index aggregation

No scales or indices are built. Each of WB_TODAY (ladder, 0-10), LIFE_SAT (life satisfaction, 0-10) and HAPPY (happiness, 0-10) is used as a single item. Country-level scores are weighted statistics of the answers: the mean (primary), the median interpolated within its category, the share at 7 or above, one minus the share at 4 or below, and the mean of the answers after the increasing transformation f_c(x) = (exp(cx/10) - 1)/(exp(c) - 1) with c between -3 and 3 (identity at c = 0). Weighted distribution functions over the answers 0 to 9 are used for H2. COUNTRY defines the units of aggregation. MODE_ANNUAL (CAPI, CATI, CAWI) is used to define each country's dominant mode. None of these aggregations comes from the codebook. They are the alternatives whose effect on the rankings the study measures.

### Units of analysis

Respondents of the wave 3 annual survey in all GFS countries, aggregated to countries. A country and item enter only if they have at least 300 valid answers in the wave. In the open waves 1 and 2 the files hold 207,919 and 128,868 respondents in 23 country codes. For wave 3 we expect a sample of the order of 100,000 respondents, the exact number being that of the wave 3 file.

### Missing data

Codes -98 (saw, skipped), 98 (don't know), 99 (refused) and blanks are treated as missing, item by item, with no imputation. In waves 1 and 2 the share missing is 0.23% and 0.15% for WB_TODAY, 0.34% and 0.29% for LIFE_SAT and 0.21% and 0.16% for HAPPY, so the expected sample size is practically unchanged. Wave 3 missingness will be reported per item and country.

### Outliers

None. The items are bounded 0-10 scales, and no answer is removed.

### Sampling weights

The cross-sectional annual weights supplied by Gallup for wave 3 (primary). The companion experiment also uses no weights and weights trimmed at the 1st and 99th percentiles and rescaled. Design-based uncertainty uses STRATA and PSU (bootstrap of PSUs within strata, 2,000 replicates for the intervals used in decisions).

## Analyses

### Statistical models

H1: Spearman's rho, Kendall's tau-b and the top-down correlation (Iman and Conover, 1987) between the 23 (or as available) weighted country means of WB_TODAY and of LIFE_SAT in wave 3, each with a bootstrap interval from resampling PSUs within strata in each country (2,000 replicates). H2: countries are ordered by the weighted mean of WB_TODAY. For each adjacent pair (i, j), F_i and F_j are the weighted distribution functions over answers 0 to 9. The pair crosses if the lower bounds of both max_k[F_i(k) - F_j(k)] and max_k[F_j(k) - F_i(k)] are positive, each at the 0.5% level (0.05/10), from the same bootstrap. H2 is the share of crossing pairs. H3: for each country, d_c is the GFS wave 3 ladder mean minus the World Happiness Report 2026 mean, with variance equal to the GFS design-based variance plus the report's sampling variance (from its 95% whiskers). The between-country variance sigma^2 of d_c is estimated by DerSimonian-Laird with a Q-profile interval, and tau = sigma/sqrt(2) assumes independent design errors of equal size in the two surveys. Estimates are also reported for the high-income countries (World Bank classification, fiscal year 2026). Planned estimation analyses on wave 3 (protocol, companion experiment, Section 5.3): an uncertainty analysis of country rankings over the question (ladder, life satisfaction, happiness), the statistic, the transformation c, the weights and the mode (all modes or dominant mode only), and a sensitivity analysis that apportions the uncertainty of every output among these inputs with the same three families of indices for every output (first-order and total-order variance-based indices with the Saltelli and Jansen estimators, moment-independent delta indices, optimal-transport indices), compared across metrics and outputs. The design is a scrambled Sobol' sequence whose base sample starts at 2^10 points and is doubled until the convergence criteria of Sarrazin et al. (2016) are met for every output and index, up to 2^16, with a dummy input and bootstrap intervals. Outputs: Kendall's tau-b with the World Happiness Report ranking of the same countries, country ranks, whether the top country matches, and the number of pairwise reversals against the ladder-mean ranking. The life-satisfaction offsets for the main experiment (H4, H5) are the mean differences between LIFE_SAT and WB_TODAY country means over waves 1 to 3.

### Inference criteria

Bonferroni over the five hypotheses of the protocol, hence intervals at 99%. Each hypothesis is decided at every value of its threshold grid. H1 holds at r* if the upper bounds of the intervals of all three correlations are below r* (an intersection-union test, which needs no further correction). H2 holds at q* if the share of adjacent pairs that cross under the rule above exceeds q*. H3 holds at t* if the lower bound of the Q-profile interval of sigma^2 exceeds 2 t*^2. The verdicts are reported as threshold curves, the values of each grid at which the hypothesis holds, with the share of the grid that they make up. A single interval is compared with every value of a grid, so the grid adds no multiplicity. All tests are one-sided by construction. Every hypothesis is reported whatever its outcome.

### Exploratory (unplanned) tests

A run of the companion experiment pooling waves 1 to 3 with the wave as an input (exploratory because waves 1 and 2 were seen before registration), ordered-probit latent country means with country-specific variances, the smallest transformation parameter that reverses each adjacent pair, and regional patterns of the gaps between GFS and World Happiness Report means. Any result from these will be labelled exploratory.

## Other

### Additional information

Disclosure of prior access. The open GFS waves 1 and 2 (non-sensitive, global file gfs_all_countries_wave2.csv, osf.io/c8hbk) were downloaded on 30 November 2026. On them we computed weighted country means of WB_TODAY, LIFE_SAT and HAPPY, the shares of interview modes and the fieldwork years per country, the Spearman correlations between items, the crossing of adjacent distributions and the gaps to the World Happiness Report means. These results are disclosed in Appendix A of the attached protocol and archived with their code. Wave 3 has not been accessed. The study also uses public World Happiness Report and Penn World Table data already analysed, also disclosed in the protocol. Wave 3 data will be analysed on the administrator's machine and shared only with contributors named here until they are public. Protocol: version 1.0, frozen on 9 December 2026, https://doi.org/10.5281/zenodo.25015047. Code repository: Confareneoclassico/whr_audit, private until the paper is submitted. The analysis code is deposited on Zenodo before any confirmatory result, with its files restricted until submission.

### Additional documents

Upload the frozen protocol PDF (preregistration.pdf, version 1.0).

## Data request

Select: Waves 1, 2, and 3 non-sensitive (global). Sensitive data are not requested, so the ethical approval fields stay empty.

## Data request agreements

Each statement needs "I agree". Points to weigh before agreeing: the data are for the use of the contributors named in the registration only until they are public, they may be used only for the preregistered analyses, access to later waves requires reporting outputs (code, derived data, DOI of publications and preprints), preprints are expected, and the GFS dataset DOI (https://doi.org/10.17605/OSF.IO/3JTZ8) must be cited in every output.

## Order of submission

1. Freeze the protocol: Sam's review, co-authors if any, version 1.0, DOI reserved on a Zenodo draft and written into the PDF, Zenodo record published.
2. Create the GFS registration with the text above, attach the frozen PDF, cite the Zenodo DOI, choose to make it public immediately (a DOI is created at once) and register.
3. The registration takes effect when all administrators approve or after 48 hours, then COS staff review it and send view-only links to the data.
4. Add the OSF registration's DOI to the Zenodo record as a related identifier (a metadata edit, which keeps the DOI).
