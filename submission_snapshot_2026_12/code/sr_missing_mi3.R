# A2: Standard MICE (R mice) sensitivity — new fork; original custom-MI (sr_missing_mi2.py) retained.
# Same analysis set as published MI sensitivity: NHANES eligible (age>=40, valid outcome), n=7011.
# Imputation: outcome-inclusive (amd_self + survey cycle auxiliary), logistic for binary predictors,
#   polyreg for 3-category smoking (re-derived to the two dummies -> illegal states impossible),
#   NHIS untouched (transport on the same complete-case NHIS file as the primary analysis).
# Outputs: analysis/output/sr_missing_mi3.json (+ runlog)
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(mice))
suppressPackageStartupMessages(library(jsonlite))

IN_NH  <- "H:/eyepaper_t4/analysis/output/nhanes_derivation.csv"
IN_NHIS <- "H:/eyepaper_t4/analysis/output/nhis_external.csv"
OUT_JSON <- "H:/eyepaper_t4/analysis/output/sr_missing_mi3.json"
LOG_TXT  <- "H:/eyepaper_t4/analysis/output/sr_missing_mi3_runlog.txt"
SEED <- 20261028; M <- 50; MAXIT <- 20

nh <- read.csv(IN_NH)
stopifnot(nrow(nh) == 7011, sum(nh$amd_self) == 289)
nhis <- read.csv(IN_NHIS)
nhis <- nhis[nhis$cc_pred == "True" | nhis$cc_pred == TRUE, ]
stopifnot(nrow(nhis) == 38683, sum(nhis$amd_self) == 1392)

## complete-case gate: refit must reproduce published coefficients/metrics
cc <- nh[nh$cc_pred == "True" | nh$cc_pred == TRUE, ]
stopifnot(nrow(cc) == 5773, sum(cc$amd_self) == 214)
fit_cc <- glm(amd_self ~ age + male + smoke_former + smoke_current + obesity +
                hypertension + diabetes + dyslipidemia,
              family = binomial(), data = cc)
cf <- coef(fit_cc)
cat("GATE cc coefficients: age", round(cf[["age"]], 4), "(0.0945) male", round(cf[["male"]], 4),
    "(-0.4657)\n")
stopifnot(abs(cf[["age"]] - 0.09447397) < 1e-4)

## external metrics helper (unweighted primary estimand, frozen-form refit per imputation)
lp_nhis <- function(beta) {
  with(nhis, beta[["(Intercept)"]] + beta[["age"]] * age + beta[["male"]] * male +
         beta[["smoke_former"]] * smoke_former + beta[["smoke_current"]] * smoke_current +
         beta[["obesity"]] * obesity + beta[["hypertension"]] * hypertension +
         beta[["diabetes"]] * diabetes + beta[["dyslipidemia"]] * dyslipidemia)
}
metrics <- function(beta) {
  lp <- lp_nhis(beta); p <- plogis(lp); y <- nhis$amd_self
  auc <- as.numeric(pROC::auc(pROC::roc(y, p, quiet = TRUE)))
  sl  <- coef(glm(y ~ lp, family = binomial()))[["lp"]]
  ci  <- coef(glm(y ~ 1 + offset(lp), family = binomial()))[["(Intercept)"]]
  br  <- mean((y - p)^2)
  c(auc = auc, slope = sl, citl = ci, brier = br)
}
# complete-case transport gate
m_cc <- metrics(cf)
cat("GATE cc external: AUROC", round(m_cc[["auc"]], 4), "(0.7737) slope", round(m_cc[["slope"]], 4),
    "(0.8723) CITL", round(m_cc[["citl"]], 4), "(-0.2131)\n")
stopifnot(abs(m_cc[["auc"]] - 0.7737) < 5e-4, abs(m_cc[["slope"]] - 0.8723) < 1e-3)

## mice setup
dat <- data.frame(
  age = nh$age, male = factor(nh$male), smoke3 = factor(ifelse(!is.na(nh$smoke_former) & nh$smoke_former == 1, "former",
        ifelse(!is.na(nh$smoke_current) & nh$smoke_current == 1, "current",
        ifelse(nh$smoke_former == 0 & nh$smoke_current == 0, "never", NA))),
        levels = c("never", "former", "current")),
  obesity = factor(nh$obesity), hypertension = factor(nh$hypertension),
  diabetes = factor(nh$diabetes), dyslipidemia = factor(nh$dyslipidemia),
  amd_self = factor(nh$amd_self), cycle = factor(nh$SDDSRVYR))
meth <- c(age = "", male = "", smoke3 = "polyreg", obesity = "logreg",
          hypertension = "logreg", diabetes = "logreg", dyslipidemia = "logreg",
          amd_self = "", cycle = "")
pm <- matrix(0, 9, 9, dimnames = list(names(dat), names(dat)))
pm[rownames(pm) != "amd_self", ] <- 1   # every imputation model includes outcome + auxiliaries
diag(pm) <- 0
pm[, "male"] <- 0  # male complete but usable as predictor; keep column as predictor only
set.seed(SEED)
cat("running mice m=", M, " maxit=", MAXIT, " ...\n", sep = "")
imp <- mice(dat, method = meth, predictorMatrix = pm, m = M, maxit = MAXIT,
            printFlag = FALSE, seed = SEED)
cat("mice done. Imputed-value validity checks:\n")

## validity: imputed values always valid categories; illegal smoking states impossible
imp_long <- complete(imp, "all")
valid <- sapply(imp_long, function(d) {
  ok_levels <- all(d$obesity %in% c(0, 1)) && all(d$hypertension %in% c(0, 1)) &&
    all(d$dyslipidemia %in% c(0, 1)) && all(d$diabetes %in% c(0, 1)) &&
    all(as.character(d$smoke3) %in% c("never", "former", "current")) && !any(is.na(d[, 1:8]))
  ok_levels
})
cat("datasets with all-valid imputed values:", sum(valid), "/", M, "\n")
stopifnot(all(valid))

## per-imputation refit + transport
res <- lapply(seq_len(M), function(i) {
  d <- imp_long[[i]]
  di <- data.frame(age = d$age, male = as.numeric(d$male) - 1,
                   smoke_former = as.numeric(d$smoke3 == "former"),
                   smoke_current = as.numeric(d$smoke3 == "current"),
                   obesity = as.numeric(d$obesity) - 1,
                   hypertension = as.numeric(d$hypertension) - 1,
                   diabetes = as.numeric(d$diabetes) - 1,
                   dyslipidemia = as.numeric(d$dyslipidemia) - 1,
                   amd_self = as.numeric(d$amd_self) - 1)
  fi <- glm(amd_self ~ ., family = binomial(), data = di[, c("amd_self", "age", "male",
          "smoke_former", "smoke_current", "obesity", "hypertension", "diabetes", "dyslipidemia")])
  c(coef(fi), metrics(coef(fi)))
})
coefs <- t(sapply(res, function(z) z[1:9]))
mets  <- t(sapply(res, function(z) z[10:13]))

## Rubin pooling of coefficients (mice::pool over the m fits)
fits <- lapply(seq_len(M), function(i) {
  d <- imp_long[[i]]
  di <- data.frame(age = d$age, male = as.numeric(d$male) - 1,
                   smoke_former = as.numeric(d$smoke3 == "former"),
                   smoke_current = as.numeric(d$smoke3 == "current"),
                   obesity = as.numeric(d$obesity) - 1,
                   hypertension = as.numeric(d$hypertension) - 1,
                   diabetes = as.numeric(d$diabetes) - 1,
                   dyslipidemia = as.numeric(d$dyslipidemia) - 1,
                   amd_self = as.numeric(d$amd_self) - 1)
  glm(amd_self ~ age + male + smoke_former + smoke_current + obesity +
        hypertension + diabetes + dyslipidemia, family = binomial(), data = di)
})
pooled <- summary(pool(as.mira(fits)), conf.int = TRUE)

out <- list(
  gate_complete_case = list(coefficients = as.list(cf), external = as.list(m_cc)),
  setup = list(n_analysis = nrow(nh), events = sum(nh$amd_self), m = M, maxit = MAXIT,
               seed = SEED, software = "R mice 3.18.0 (logreg binary; polyreg 3-cat smoking)",
               outcome_inclusive = TRUE, auxiliary = "NHANES survey cycle",
               validity = paste0(sum(valid), "/", M, " datasets all-valid; 0 illegal smoking states by construction")),
  pooled_coefficients = pooled[, c("term", "estimate", "std.error", "df", "statistic", "p.value", "conf.low", "conf.high")],
  external_metrics_per_imputation = list(
    auc = list(mean = mean(mets[, "auc"]), min = min(mets[, "auc"]), max = max(mets[, "auc"])),
    slope = list(mean = mean(mets[, "slope"]), min = min(mets[, "slope"]), max = max(mets[, "slope"])),
    citl = list(mean = mean(mets[, "citl"]), min = min(mets[, "citl"]), max = max(mets[, "citl"])),
    brier = list(mean = mean(mets[, "brier"]), min = min(mets[, "brier"]), max = max(mets[, "brier"]))),
  comparison = list(
    published_custom_mi = list(auc = 0.7744, slope = 0.9018, citl = -0.2204, age_coef = 0.0932),
    published_complete_case = list(auc = 0.7737, slope = 0.8723, citl = -0.2131, age_coef = 0.0945)))

write_json(out, OUT_JSON, auto_unbox = TRUE, digits = 8, pretty = TRUE)
sink(LOG_TXT); print(summary(fits[[1]])); cat("\n"); print(pooled); cat("\n"); print(apply(mets, 2, summary)); sink()
cat("DONE ->", OUT_JSON, "\n")
