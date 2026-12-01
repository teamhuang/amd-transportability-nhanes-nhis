options(survey.lonely.psu = "adjust", digits = 8)
suppressPackageStartupMessages(library(survey))
suppressPackageStartupMessages(library(jsonlite))

stopifnot(file.exists("analysis/output/nhanes_derivation.csv"))
IN_CSV <- file.path(getwd(), "analysis/output/nhanes_derivation.csv")
IN_EXT <- file.path(getwd(), "analysis/output/nhis_external.csv")
OUT_JSON <- file.path(getwd(), "analysis/output/sr_weighted_development.json")
SEED <- 20261028

d <- read.csv(IN_CSV)
d <- d[d$cc_pred == "True" | d$cc_pred == TRUE, ]
e <- read.csv(IN_EXT)
e <- e[e$cc_pred == "True" | e$cc_pred == TRUE, ]
stopifnot(nrow(d) == 5773, sum(d$amd_self) == 214,
          nrow(e) == 38683, sum(e$amd_self) == 1392)

d$strat_c <- paste(d$SDDSRVYR, d$SDMVSTRA, sep = "_")
d$psu_c <- paste(d$SDDSRVYR, d$SDMVPSU, sep = "_")
d$strat_n <- as.integer(factor(d$strat_c))
d$psu_n <- as.integer(factor(d$psu_c))
d$wt2 <- d$WTMEC2YR / 2
des_d <- svydesign(ids = ~psu_n, strata = ~strat_n, weights = ~wt2, data = d, nest = TRUE)

e$strat_c <- paste(e$survey_year, e$stratum, sep = "_")
e$psu_c <- paste(e$survey_year, e$psu, sep = "_")
e$strat_n <- as.integer(factor(e$strat_c))
e$psu_n <- as.integer(factor(e$psu_c))
e$wt2 <- e$weight / 2
e$err2_full <- NA_real_
e$err2_age <- NA_real_
des_e <- svydesign(ids = ~psu_n, strata = ~strat_n, weights = ~wt2, data = e, nest = TRUE)

wauc <- function(y, p, w) {
  o <- order(p, method = "radix"); y <- y[o]; p <- p[o]; w <- w[o]
  pos <- y == 1; neg <- y == 0; Wn <- sum(w[neg])
  if (Wn <= 0) return(NA_real_)
  below <- c(0, cumsum(w * neg)[-length(w)])
  sum(w * (below + 0.5 * w * neg) * pos) / (sum(w[pos]) * Wn)
}

jk_metric <- function(des, dat, stat) {
  set.seed(SEED)
  rep <- as.svrepdesign(des, type = "JKn")
  rw <- as.matrix(rep$repweights)
  vals <- apply(rw, 2, function(x) stat(x * dat$wt2))
  point <- stat(dat$wt2)
  se <- sqrt(sum(rep$rscales * (vals - point)^2))
  df <- rep$degf
  list(point = point, se = se,
       ci95 = point + c(-1, 1) * qt(0.975, df) * se,
       variance_strata = length(unique(dat$strat_c)),
       n_psu = nrow(unique(dat[, c("strat_c", "psu_c")])),
       df = df)
}

coef_rows <- function(fit, model) {
  ci <- confint(fit)
  data.frame(model = model, term = names(coef(fit)),
             estimate = as.numeric(coef(fit)),
             std_error = as.numeric(summary(fit)$coefficients[, "Std. Error"]),
             ci_low = as.numeric(ci[, 1]), ci_high = as.numeric(ci[, 2]),
             odds_ratio = exp(as.numeric(coef(fit))),
             or_ci_low = exp(as.numeric(ci[, 1])), or_ci_high = exp(as.numeric(ci[, 2])))
}

fit_full <- svyglm(amd_self ~ age + male + smoke_former + smoke_current + obesity +
                     hypertension + diabetes + dyslipidemia,
                   family = quasibinomial(), design = des_d)
fit_age <- svyglm(amd_self ~ age, family = quasibinomial(), design = des_d)
coefs <- rbind(coef_rows(fit_full, "full_weighted"), coef_rows(fit_age, "age_weighted"))

p_dev_full <- predict(fit_full, type = "response")
p_dev_age <- predict(fit_age, type = "response")
dev_full_auc <- jk_metric(des_d, d, function(w) wauc(d$amd_self, p_dev_full, w))
dev_age_auc <- jk_metric(des_d, d, function(w) wauc(d$amd_self, p_dev_age, w))
dev_full_prev <- svymean(~amd_self, des_d)
dev_full_meanpred <- weighted.mean(p_dev_full, d$wt2)

e$p_wfull <- predict(fit_full, newdata = e, type = "response")
e$p_wage <- predict(fit_age, newdata = e, type = "response")
e$lp_wfull <- qlogis(pmin(pmax(e$p_wfull, 1e-12), 1 - 1e-12))
e$lp_wage <- qlogis(pmin(pmax(e$p_wage, 1e-12), 1 - 1e-12))
e$err2_wfull <- (e$amd_self - e$p_wfull)^2
e$err2_wage <- (e$amd_self - e$p_wage)^2

co_full <- c(const = -9.631670653932783, age = 0.09447397035587851,
             male = -0.4656683820028108, smoke_former = 0.30701347835190984,
             smoke_current = 0.11785379505033894, obesity = 0.16683794729780227,
             hypertension = -0.01850910584118145, diabetes = 0.08900638921982737,
             dyslipidemia = 0.26862745945648786)
co_age <- c(const = -9.347764033479542, age = 0.09203612721900489)
e$lp_frozen_full <- with(e, co_full[["const"]] + co_full[["age"]] * age +
  co_full[["male"]] * male + co_full[["smoke_former"]] * smoke_former +
  co_full[["smoke_current"]] * smoke_current + co_full[["obesity"]] * obesity +
  co_full[["hypertension"]] * hypertension + co_full[["diabetes"]] * diabetes +
  co_full[["dyslipidemia"]] * dyslipidemia)
e$lp_frozen_age <- with(e, co_age[["const"]] + co_age[["age"]] * age)
e$p_frozen_full <- plogis(e$lp_frozen_full)
e$p_frozen_age <- plogis(e$lp_frozen_age)
e$err2_frozen_full <- (e$amd_self - e$p_frozen_full)^2
e$err2_frozen_age <- (e$amd_self - e$p_frozen_age)^2
des_e <- svydesign(ids = ~psu_n, strata = ~strat_n, weights = ~wt2, data = e, nest = TRUE)

external_metrics <- function(model) {
  required_cols <- c(paste0("lp_", model), paste0("p_", model), paste0("err2_", model))
  if (!all(required_cols %in% names(des_e$variables))) print(setdiff(required_cols, names(des_e$variables)))
  stopifnot(all(required_cols %in% names(des_e$variables)))
  lp <- e[[paste0("lp_", model)]]
  p <- e[[paste0("p_", model)]]
  err <- e[[paste0("err2_", model)]]
  slope <- svyglm(reformulate(paste0("lp_", model), response = "amd_self"), family = quasibinomial(), design = des_e)
  citl_formula <- as.formula(paste0("amd_self ~ 1 + offset(lp_", model, ")"))
  citl <- svyglm(citl_formula, family = quasibinomial(), design = des_e)
  slope_ci <- confint(slope)[2, ]
  citl_ci <- confint(citl)[1, ]
  prev <- svymean(~amd_self, des_e)
  meanpred <- svymean(reformulate(paste0("p_", model)), des_e)
  brier <- svymean(reformulate(paste0("err2_", model)), des_e)
  auc <- jk_metric(des_e, e, function(w) wauc(e$amd_self, p, w))
  list(auroc = auc,
       slope = list(estimate = unname(coef(slope)[2]),
                    se = summary(slope)$coefficients[2, "Std. Error"],
                    ci95 = unname(slope_ci), ci_method = "survey confint; design degrees of freedom"),
       citl = list(estimate = unname(coef(citl)[1]),
                   se = summary(citl)$coefficients[1, "Std. Error"],
                   ci95 = unname(citl_ci), ci_method = "survey confint; design degrees of freedom"),
       prevalence = list(estimate = unname(coef(prev)), se = unname(SE(prev))),
       mean_predicted = unname(coef(meanpred)),
       brier = list(estimate = unname(coef(brier)), se = unname(SE(brier))),
       e_over_o = unname(coef(meanpred)) / unname(coef(prev)))
}

out <- list(
  setup = list(seed = SEED, software = paste0("R ", R.version.string, "; survey ", packageVersion("survey")),
               derivation_design = "NHANES 2005-2008; WTMEC2YR/2; year-specific strata/PSU; nest=TRUE; Taylor linearisation; stratified delete-one-PSU JKn for AUROC",
               validation_design = "NHIS 2016-2017; WTFA_SA/2; year-specific strata/PSU; nest=TRUE",
               n_derivation = nrow(d), events_derivation = sum(d$amd_self),
               n_external = nrow(e), events_external = sum(e$amd_self),
               derivation_variance_strata = length(unique(d$strat_c)),
               derivation_n_psu = nrow(unique(d[, c("strat_c", "psu_c")]))),
  coefficients = coefs,
  development = list(full = list(weighted_auroc = dev_full_auc,
                                 weighted_prevalence = unname(coef(dev_full_prev)),
                                 weighted_prevalence_se = unname(SE(dev_full_prev)),
                                 mean_predicted = dev_full_meanpred),
                     age_only = list(weighted_auroc = dev_age_auc)),
  external_unweighted_from_weighted_derivation = list(
    full = list(auroc = wauc(e$amd_self, e$p_wfull, rep(1, nrow(e))),
                brier = mean(e$err2_wfull), mean_predicted = mean(e$p_wfull)),
    age_only = list(auroc = wauc(e$amd_self, e$p_wage, rep(1, nrow(e))),
                    brier = mean(e$err2_wage), mean_predicted = mean(e$p_wage))),
  external_weighted_development = list(full = external_metrics("wfull"), age_only = external_metrics("wage")),
  external_primary_frozen_weighted = list(full = external_metrics("frozen_full"), age_only = external_metrics("frozen_age")),
  interpretation = "Sensitivity only. The primary frozen model remains unweighted. Weighted development changes coefficients and absolute calibration but does not improve discrimination beyond the age benchmark.")

write_json(out, OUT_JSON, auto_unbox = TRUE, digits = 8, pretty = TRUE, na = "null")
cat("DONE ->", OUT_JSON, "\n")
print(out$coefficients)
print(out$external_weighted_development)
print(out$external_primary_frozen_weighted)
