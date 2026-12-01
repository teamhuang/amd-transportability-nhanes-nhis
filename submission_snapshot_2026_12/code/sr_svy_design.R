# A1: Formal NHIS design-based inference (R survey package)
# New-fork analysis per admission_record rules: originals in sr_survey_inference.py retained.
# Design: NHIS 2016+2017 pooled, weights WTFA_SA/2, composite year-specific variance units,
#   nest=TRUE (NCHS pooling guidance for adjacent single years).
# Outputs: analysis/output/sr_svy_design.json + console log.
options(survey.lonely.psu = "adjust", digits = 6)
suppressPackageStartupMessages(library(survey))
suppressPackageStartupMessages(library(jsonlite))

IN_CSV  <- "H:/eyepaper_t4/analysis/output/nhis_external.csv"
OUT_JSON <- "H:/eyepaper_t4/analysis/output/sr_svy_design.json"
LOG_TXT <- "H:/eyepaper_t4/analysis/output/sr_svy_design_runlog.txt"
SEED <- 20261028

co <- c(const = -9.631670654242646, age = 0.09447397035972187,
        male = -0.46566838200751537, smoke_former = 0.3070134783615888,
        smoke_current = 0.11785379506291842, obesity = 0.16683794731138601,
        hypertension = -0.018509105840900424, diabetes = 0.08900638922680451,
        dyslipidemia = 0.2686274594590648)

d <- read.csv(IN_CSV)
d <- d[d$cc_pred == "True" | d$cc_pred == TRUE, ]
stopifnot(nrow(d) == 38683, sum(d$amd_self) == 1392)   # integrity gate vs published numbers

# frozen linear predictor
lp <- with(d, co[["const"]] + co[["age"]] * age + co[["male"]] * male +
             co[["smoke_former"]] * smoke_former + co[["smoke_current"]] * smoke_current +
             co[["obesity"]] * obesity + co[["hypertension"]] * hypertension +
             co[["diabetes"]] * diabetes + co[["dyslipidemia"]] * dyslipidemia)
pred <- plogis(lp)

# sanity gate: unweighted metrics must reproduce the published numbers
auc_unw <- as.numeric(pROC::auc(pROC::roc(d$amd_self, pred, quiet = TRUE)))
sl_unw  <- coef(glm(amd_self ~ lp, family = binomial(), data = data.frame(d, lp)))[["lp"]]
citl_unw <- coef(glm(amd_self ~ 1 + offset(lp), family = binomial(), data = data.frame(d, lp)))[["(Intercept)"]]
cat("GATE unweighted: AUROC", round(auc_unw, 4), "(published 0.7737) slope",
    round(sl_unw, 4), "(0.8723) CITL", round(citl_unw, 4), "(-0.2131)\n")
stopifnot(abs(auc_unw - 0.7737) < 0.0005, abs(sl_unw - 0.8723) < 0.001,
          abs(citl_unw - (-0.2131)) < 0.001)

# design
d$wt2   <- d$weight / 2
d$strat_c <- paste(d$survey_year, d$stratum, sep = "_")
d$psu_c   <- paste(d$survey_year, d$psu, sep = "_")
d$lp <- lp; d$pred <- pred; d$err2 <- (d$amd_self - pred)^2
# numeric codes (survey internals coerce strata; avoid NA-coercion warnings)
d$strat_n <- as.integer(factor(d$strat_c))
d$psu_n   <- as.integer(factor(d$psu_c))
des <- svydesign(ids = ~psu_n, strata = ~strat_n, weights = ~wt2, data = d, nest = TRUE)
nh <- data.frame(table(unique(d[, c("strat_c", "psu_c")])$strat_c))
cat("variance strata:", nrow(nh), "; PSUs per stratum min/median/max:",
    min(nh$Freq), median(nh$Freq), max(nh$Freq), "\n")

# --- design-based estimates with linearised SEs ---
svy_prev   <- svymean(~amd_self, des)
svy_brier  <- svymean(~err2, des)
svy_slope  <- svyglm(amd_self ~ lp, family = quasibinomial(), design = des)
svy_citl   <- svyglm(amd_self ~ 1 + offset(lp), family = quasibinomial(), design = des)

# --- weighted AUROC point estimate + delete-one-PSU jackknife (JKn) ---
wauc <- function(y, p, w) {
  o <- order(p, method = "radix"); y <- y[o]; p <- p[o]; w <- w[o]
  group <- cumsum(c(TRUE, diff(p) != 0))
  neg <- as.numeric(rowsum(w * (y == 0), group, reorder = FALSE))
  pos <- as.numeric(rowsum(w * (y == 1), group, reorder = FALSE))
  below <- c(0, head(cumsum(neg), -1))
  sum(pos * (below + 0.5 * neg)) / (sum(pos) * sum(neg))
}
set.seed(SEED)
rep <- as.svrepdesign(des, type = "JKn")
RW <- as.matrix(rep$repweights)   # pure delete-one factors (combined.weights == FALSE)
# Replicate estimates: w = RWcol * pweights  (verified: identical to survey's own
# svymean(..., return.replicates=TRUE)$replicates, max abs diff = 0)
jktheta <- function(stat) apply(RW, 2, function(rw) {
  w <- rw * d$wt2
  stat(w)
})
# Variance convention VERIFIED EXACTLY against survey:
#   V = sum(rscales * (theta_r - theta_full)^2), rscales applied linearly,
#   centred at the full-sample estimate (mse = FALSE).
#   = textbook stratified delete-one-PSU jackknife sum_h (n_h-1)/n_h sum_j (theta_hj - theta)^2
thetas_prev <- jktheta(function(w) sum(w * d$amd_self) / sum(w))
theta_prev_full <- sum(d$wt2 * d$amd_self) / sum(d$wt2)
rep_prev_check <- svymean(~amd_self, rep)
se_prev_check <- sqrt(sum(rep$rscales * (thetas_prev - theta_prev_full)^2))
stopifnot(abs(se_prev_check - as.numeric(SE(rep_prev_check))) < 1e-10)
cat("JK convention verified exactly against survey replicate svymean SE\n")

thetas_auc   <- jktheta(function(w) wauc(d$amd_self, pred, w))
thetas_brier <- jktheta(function(w) sum(w * d$err2) / sum(w))
auc_w_point <- wauc(d$amd_self, pred, d$wt2)
brier_full  <- unname(coef(svy_brier))
auc_se   <- sqrt(sum(rep$rscales * (thetas_auc - auc_w_point)^2))
brier_se <- sqrt(sum(rep$rscales * (thetas_brier - brier_full)^2))
df_jk <- rep$degf
cat("weighted AUROC (point):", round(auc_w_point, 4), " JK SE:", round(auc_se, 4), "\n")

# by-year design-based estimates
by_year <- lapply(c(2016, 2017), function(y) {
  desy <- subset(des, survey_year == y)
  dy <- d[d$survey_year == y, ]
  py <- svymean(~amd_self, desy)
  gy <- svyglm(amd_self ~ lp, family = quasibinomial(), design = desy)
  cy <- svyglm(amd_self ~ 1 + offset(lp), family = quasibinomial(), design = desy)
  list(year = y,
       n = nrow(dy), events = sum(dy$amd_self),
       weighted_prev = unname(coef(py)), weighted_prev_se = unname(SE(py)),
       weighted_slope = unname(coef(gy)[2]),
       weighted_slope_se = summary(gy)$coefficients["lp", "Std. Error"],
       weighted_citl = unname(coef(cy)[1]),
       weighted_citl_se = summary(cy)$coefficients["(Intercept)", "Std. Error"])
})

out <- list(
  gate_unweighted = list(auroc = auc_unw, slope = sl_unw, citl = citl_unw),
  design = list(n = nrow(d), events = sum(d$amd_self),
                variance_strata = nrow(nh),
                psu_per_stratum_min = min(nh$Freq),
                psu_per_stratum_median = median(nh$Freq),
                psu_per_stratum_max = max(nh$Freq),
                n_psu_total = sum(nh$Freq),
                weight = "WTFA_SA/2 (pooled 2016+2017 per NCHS guidance)",
                estimator = "svydesign(nest=TRUE) linearised; JKn delete-one-PSU jackknife for AUROC/Brier"),
  weighted_pooled = list(
    prevalence = unname(coef(svy_prev)), prevalence_se = unname(SE(svy_prev)),
    slope = unname(coef(svy_slope)[2]),
    slope_se = summary(svy_slope)$coefficients["lp", "Std. Error"],
    citl = unname(coef(svy_citl)[1]),
    citl_se = summary(svy_citl)$coefficients["(Intercept)", "Std. Error"],
    brier = unname(coef(svy_brier)), brier_se = unname(SE(svy_brier)),
    mean_pred = weighted.mean(pred, d$wt2),
    auroc_point = auc_w_point, auroc_jk_SE = auc_se,
    auroc_jk95 = auc_w_point + c(-1, 1) * qt(0.975, df_jk) * auc_se,
    brier_jk = unname(coef(svy_brier)), brier_jk_SE = brier_se),
  by_year = by_year)

# comparison vs prior approximate estimates (Supplementary Table S10/S11)
out$comparison_published <- list(
  prev_published = 0.0288, slope_published = 0.903, citl_published = -0.237,
  auroc_published = 0.787, brier_published = 0.0268)

write_json(out, OUT_JSON, auto_unbox = TRUE, digits = 8, pretty = TRUE)
sink(LOG_TXT); print(summary(svy_slope)); print(summary(svy_citl)); print(out); sink()
cat("DONE ->", OUT_JSON, "\n")
