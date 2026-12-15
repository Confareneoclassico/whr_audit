# Deviations from the protocol

Protocol version 1.0 was frozen on 9 December 2026 (doi:10.5281/zenodo.25015047, tag `prereg-v1.0`). Every departure from it is recorded here with its date, reason and the analyses it affects, before the affected results are computed wherever possible.

No deviation so far.

## Clarifications made while writing the code

Points on which the protocol is silent or, in one case, undefined, settled while writing the analysis code and before any confirmatory result was computed.

| Date | Point | Decision | Reason | Affects |
|---|---|---|---|---|
| 15 December 2026 | First notion of X12 (mean contribution share) | Shares of the mean absolute contribution of each factor over the decomposed countries | With the median or mean anchors of X9 the signed mean contribution is close to zero or of either sign, and with the mean anchor it is exactly zero for every factor, so shares of it are undefined. With the minimum anchor and positive coefficients the contributions are non-negative and the quantity is the registered one, the share of Table 20 of the WHR 2026 Statistical Appendix (reproduced by the code: 0.34 for GDP) | Y6, Y8, Y9 under the first notion of X12 |
| 15 December 2026 | Y4 | The number of countries of the published top ten that are not in the run's top ten, which equals the number that enter it | "Entering or leaving" counts each change once | Y4 |
| 15 December 2026 | Interview mode groups of X4 | Countries are grouped by the mode (face-to-face, telephone, web) with the most interviews over the years of the run's window (X8) | The groups are not defined in the protocol | X4 |
| 15 December 2026 | Mode coding of country-years with two modes and no subsample sizes in Gallup's Country Data Set Details (China 2009-2017, Lebanon 2013, Nicaragua 2024) | Interviews split equally between the modes listed | The document gives no split for these years | Mode shares of X6 and the mode-effect regression, groups of X4 |
| 15 December 2026 | Country-years with several surveys (Germany and the United Kingdom by quarter in 2011, three waves in China in 2012) | Interviews added up | One country-year in the protocol's coding | As above, and the Gallup sample sizes of X8 |
| 15 December 2026 | WHR team's value of Venezuela's GDP (X10) | ln(4,100) for the whole 2023-2025 window | The WHR team reported the corrected level for 2023 only (about $4,100) | Decomposition outputs when X10 is at this level |
