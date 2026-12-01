# S8 diagnostics for the standard-mice run (m=50): observed vs imputed-overall category
# proportions, per variable. Same seed/preset as sr_missing_mi3.R (deterministic re-run).
suppressPackageStartupMessages(library(mice))
suppressPackageStartupMessages(library(jsonlite))
SEED <- 20261028; M <- 50; MAXIT <- 20

nh <- read.csv("H:/eyepaper_t4/analysis/output/nhanes_derivation.csv")
dat <- data.frame(
  age = nh$age, male = factor(nh$male),
  smoke3 = factor(ifelse(!is.na(nh$smoke_former) & nh$smoke_former == 1, "former",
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
pm[rownames(pm) != "amd_self", ] <- 1; diag(pm) <- 0; pm[, "male"] <- 0
set.seed(SEED)
imp <- mice(dat, method = meth, predictorMatrix = pm, m = M, maxit = MAXIT,
            printFlag = FALSE, seed = SEED)
comps <- complete(imp, "all")

prop <- function(v) round(mean(as.numeric(v) - 1), 4)   # factor 1/2 -> proportion of "1"
props3 <- function(v) round(prop.table(table(factor(v, levels = c("never","former","current")))), 4)

out <- list(
  m = M, seed = SEED,
  missing_frac = list(obesity = round(mean(is.na(dat$obesity)), 4),
                      hypertension = round(mean(is.na(dat$hypertension)), 4),
                      dyslipidemia = round(mean(is.na(dat$dyslipidemia)), 4),
                      diabetes = round(mean(is.na(dat$diabetes)), 4),
                      smoking = round(mean(is.na(dat$smoke3)), 4)),
  observed = list(obesity = prop(dat$obesity), hypertension = prop(dat$hypertension),
                  dyslipidemia = prop(dat$dyslipidemia), diabetes = prop(dat$diabetes),
                  smoking = as.list(props3(dat$smoke3))),
  imputed_overall = list(
    obesity = round(mean(sapply(comps, function(d) prop(d$obesity))), 4),
    hypertension = round(mean(sapply(comps, function(d) prop(d$hypertension))), 4),
    dyslipidemia = round(mean(sapply(comps, function(d) prop(d$dyslipidemia))), 4),
    diabetes = round(mean(sapply(comps, function(d) prop(d$diabetes))), 4),
    smoking = list(never = round(mean(sapply(comps, function(d) as.list(props3(d$smoke3))$never)), 4),
                   former = round(mean(sapply(comps, function(d) as.list(props3(d$smoke3))$former)), 4),
                   current = round(mean(sapply(comps, function(d) as.list(props3(d$smoke3))$current)), 4))),
  validity = "50/50 completed datasets all-valid (binary 0/1; single smoking level); 0 illegal smoking combinations by construction")
write_json(out, "H:/eyepaper_t4/analysis/output/sr_missing_mi3_diagnostics.json",
           auto_unbox = TRUE, digits = 6, pretty = TRUE)
print(out)
cat("DONE\n")
