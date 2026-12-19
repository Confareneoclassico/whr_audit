# Debugging pass of 19 December 2026: the calibration of X2-X3 rechecked in R,
# with packages written apart from the project's code.
#
# 1. metafor: the DerSimonian-Laird estimate of the between-country variance
#    of the gaps d_c with variances v_c (gaps_*.csv of the calibration step),
#    and its Q-profile intervals at 95% (X2-X3) and 99% (H3), against
#    calibration.json and hypotheses.json.
# 2. survey: design-based variances of the GFS wave 3 and ESS round 11 country
#    means by linearisation (PSUs within strata, with the protocol's rules for
#    respondents without a PSU or a stratum and for strata with one PSU),
#    against the Rao-Wu bootstrap variances of the code
#    (gfs_wave3_means.csv, ess11_means.csv). The two estimate the same
#    with-replacement variance, so their ratio should scatter around 1 with
#    the bootstrap's Monte Carlo error.
#
#   Rscript debug/calibration_check.R <output folder> <GFS waves 1-3 csv> <ESS11e04_2.zip> <countries.csv> <result folder>
suppressPackageStartupMessages({library(metafor); library(survey); library(jsonlite); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]; gfs_file <- args[2]; ess_zip <- args[3]; countries <- args[4]; res <- args[5]
C <- file.path(out, "calibration")
dir.create(res, showWarnings = FALSE, recursive = TRUE)

cj <- fromJSON(file.path(C, "calibration.json"))$tau
h3 <- fromJSON(file.path(out, "hypotheses.json"))$H3
files <- c("GFS wave 3, all" = "gaps_GFS_wave_3_all.csv", "GFS wave 3, high income" = "gaps_GFS_wave_3_high_income.csv",
           "ESS round 11" = "gaps_ESS_round_11.csv")
meta <- rbindlist(lapply(names(files), function(lab) {
  fit <- rma(yi = d, vi = v, data = read.csv(file.path(C, files[[lab]])), method = "DL")
  q95 <- confint(fit, level = 95, control = list(tol = 1e-13))$random["tau^2", ]
  q99 <- confint(fit, level = 99, control = list(tol = 1e-13))$random["tau^2", ]
  py <- cj[cj$level_of_x2 == lab, ]
  data.table(level = lab, k = fit$k, Q_R = fit$QE, Q_py = py$Q, s2_R = fit$tau2, s2_py = py$sigma2,
             mu_R = as.numeric(fit$beta), mu_py = py$mu, se_R = fit$se, se_py = py$mu_se,
             lo95_R = q95[["ci.lb"]], lo95_py = py$sigma2_lo, hi95_R = q95[["ci.ub"]], hi95_py = py$sigma2_hi,
             lo99_R = q99[["ci.lb"]], hi99_R = q99[["ci.ub"]])
}))
meta$lo99_py <- c(h3$sigma2_lo, NA, NA); meta$hi99_py <- c(h3$sigma2_hi, NA, NA)
fwrite(meta, file.path(res, "metafor_check.csv"))
rel <- function(a, b) max(abs(a / b - 1), na.rm = TRUE)
cat("metafor, largest relative differences: Q", rel(meta$Q_R, meta$Q_py), "sigma2", rel(meta$s2_R, meta$s2_py),
    "mu", rel(meta$mu_R, meta$mu_py), "se", rel(meta$se_R, meta$se_py),
    "95% bounds", rel(c(meta$lo95_R, meta$hi95_R), c(meta$lo95_py, meta$hi95_py)),
    "99% bounds (H3)", rel(c(meta$lo99_R, meta$hi99_R), c(meta$lo99_py, meta$hi99_py)), "\n")

options(survey.lonely.psu = "certainty")
num <- function(x) suppressWarnings(as.numeric(trimws(x)))
design_for <- function(df) {
  s <- trimws(df$stratum); s[is.na(s) | s == ""] <- "<no stratum>"
  p <- trimws(df$psu); own <- is.na(p) | p == ""; p[own] <- paste0("<own ", which(own), ">")
  psu <- paste(s, p, sep = "|")
  npsu <- tapply(psu, s, function(x) length(unique(x)))
  single <- names(npsu)[npsu == 1]
  df$st <- ifelse(s %in% single, "<pooled>", s); df$pid <- psu
  svydesign(ids = ~pid, strata = ~st, weights = ~w, data = as.data.frame(df), nest = TRUE)
}
estimate <- function(dt, qs) {
  rbindlist(lapply(split(dt, by = "iso3"), function(df) {
    d <- design_for(df)
    rbindlist(lapply(qs, function(q) {
      m <- svymean(as.formula(paste0("~", q)), d, na.rm = TRUE)
      data.table(grp = df$iso3[1], question = q, n_R = sum(!is.na(df[[q]])), mean_R = coef(m)[[1]], var_R = vcov(m)[1, 1])
    }))
  }))
}
gfs <- fread(gfs_file, select = c("COUNTRY", "WB_TODAY_Y3", "LIFE_SAT_Y3", "HAPPY_Y3", "ANNUAL_WEIGHT_C3", "STRATA", "PSU"),
             colClasses = "character")
codes <- c("1"="ARG", "2"="AUS", "3"="BRA", "4"="EGY", "5"="DEU", "6"="IND", "7"="IDN", "8"="ISR", "9"="JPN", "10"="KEN",
           "11"="MEX", "12"="NGA", "13"="PHL", "14"="POL", "16"="ZAF", "17"="ESP", "18"="TZA", "19"="TUR", "20"="GBR",
           "22"="USA", "23"="SWE", "24"="HKG", "25"="CHN")
gfs$iso3 <- unname(codes[as.character(num(gfs$COUNTRY))]); gfs$w <- num(gfs$ANNUAL_WEIGHT_C3)
gfs <- gfs[!is.na(iso3) & !is.na(w) & w > 0]
for (q in c("ladder", "lifesat", "happy")) {
  x <- num(gfs[[c(ladder = "WB_TODAY_Y3", lifesat = "LIFE_SAT_Y3", happy = "HAPPY_Y3")[[q]]]]); x[!(x %in% 0:10)] <- NA
  set(gfs, j = q, value = x)
}
setnames(gfs, c("STRATA", "PSU"), c("stratum", "psu"))
G <- merge(estimate(gfs, c("ladder", "lifesat", "happy")), fread(file.path(C, "gfs_wave3_means.csv")),
           by.x = c("grp", "question"), by.y = c("iso3", "question"))
tmp <- tempfile(); dir.create(tmp)
unzip(ess_zip, files = "ESS11e04_2.csv", exdir = tmp)
ess <- fread(file.path(tmp, "ESS11e04_2.csv"), select = c("cntry", "stflife", "anweight", "stratum", "psu"), colClasses = "character")
unlink(tmp, recursive = TRUE)
cw <- fread(countries, na.strings = "")
ess$iso3 <- cw$iso3[match(trimws(ess$cntry), cw$iso2)]; ess$w <- num(ess$anweight)
ess <- ess[!is.na(iso3) & !is.na(w) & w > 0]
x <- num(ess$stflife); x[!(x %in% 0:10)] <- NA; ess$lifesat <- x
E <- merge(estimate(ess, "lifesat"), fread(file.path(C, "ess11_means.csv")), by.x = c("grp", "question"), by.y = c("iso3", "question"))
S <- rbind(G[, .(survey = "GFS wave 3", iso3 = grp, question, n_R, n_py = n, mean_R, mean_py = mean, var_R, var_py = var)],
           E[, .(survey = "ESS round 11", iso3 = grp, question, n_R, n_py = n, mean_R, mean_py = mean, var_R, var_py = var)])
S$ratio <- S$var_py / S$var_R
fwrite(S, file.path(res, "survey_check.csv"))
cat("survey:", nrow(S), "country means; valid answers equal:", all(S$n_R == S$n_py), "; largest |mean difference|:",
    signif(max(abs(S$mean_R - S$mean_py)), 3), "; bootstrap/linearised variance ratio: median", round(median(S$ratio), 4),
    "range", paste(round(range(S$ratio), 3), collapse = "-"), "; sd of log ratio", round(sd(log(S$ratio)), 4),
    "against", round(sqrt(2 / 1999), 4), "for 2,000 replicates\n")
