# R3: Age(-sex)-standardised reported-diagnosis prevalence: NHIS (2016-17) vs NHANES (2005-08)
# vs KNHANES (2010-12). Direct standardisation via survey postStratify to the pooled NHIS
# weighted age-band x sex distribution (18 cells: 40-44 ... 75-79, 80+ x M/F).
# Linearised SEs from the post-stratified designs. Gates: crude weighted prevalence must
# reproduce published values (NHIS 2.88%, NHANES 3.11%). 40-69 restriction sensitivity.
options(survey.lonely.psu = "adjust")
suppressPackageStartupMessages(library(survey))
suppressPackageStartupMessages(library(jsonlite))

OUT_JSON <- "H:/eyepaper_t4/analysis/output/sr_prev_standardization.json"

nhis <- read.csv("H:/eyepaper_t4/analysis/output/nhis_external.csv")
nhis <- nhis[nhis$cc_pred == "True" | nhis$cc_pred == TRUE, ]
nha  <- read.csv("H:/eyepaper_t4/analysis/output/nhanes_derivation.csv")
nha  <- nha[nha$cc_pred == "True" | nha$cc_pred == TRUE, ]
kn   <- read.csv("H:/eyepaper_t4/analysis_knhanes/output/knhanes_sr_2010_2012.csv")
kn   <- kn[!is.na(kn$amd_self), ]
stopifnot(nrow(nhis) == 38683, sum(nhis$amd_self) == 1392,
          nrow(nha) == 5773, sum(nha$amd_self) == 214,
          sum(kn$amd_self) == 42)

band <- function(a) cut(a, c(40, 45, 50, 55, 60, 65, 70, 75, 80, Inf),
                        labels = c("40-44","45-49","50-54","55-59","60-64","65-69","70-74","75-79","80+"),
                        right = FALSE)
# harmonise sex to 1=male / 0=female, build band/weight/design columns
nhis$sx <- nhis$male; nha$sx <- nha$male; kn$sx <- ifelse(kn$sex == 1, 1, 0)
prep <- function(df, w, strat, psu) {
  df$band_sex <- paste(band(df$age), df$sx, sep = "_")
  df$w  <- w
  df$st <- as.integer(factor(strat))
  df$pu <- as.integer(factor(psu))
  df
}
nhis <- prep(nhis, nhis$weight / 2, paste(nhis$survey_year, nhis$stratum), paste(nhis$survey_year, nhis$psu))
nha  <- prep(nha,  nha$WTMEC2YR / 2,  paste(nha$SDDSRVYR, nha$SDMVSTRA),  paste(nha$SDDSRVYR, nha$SDMVPSU))
kn   <- prep(kn,   kn$wt,             paste(kn$year, kn$kstrata),          paste(kn$year, kn$psu))

des <- function(df) svydesign(ids = ~pu, strata = ~st, weights = ~w, data = df, nest = TRUE)
d_nhis <- des(nhis); d_nha <- des(nha); d_kn <- des(kn)

# standard: pooled NHIS weighted age-band x sex distribution (18 cells)
stdtab <- xtabs(w ~ band_sex, data = nhis)
stopifnot(length(stdtab) == 18, all(stdtab > 0))

post <- function(df, std) {
  dfc <- df[!is.na(df$amd_self) & df$band_sex %in% names(std), ]
  dfc$band_sex <- factor(dfc$band_sex, levels = names(std))
  d2 <- des(dfc)
  postStratify(d2, ~band_sex, population = std)
}
d_nhis_p <- post(nhis, stdtab); d_nha_p <- post(nha, stdtab); d_kn_p <- post(kn, stdtab)

# gates
g_nhis <- as.numeric(coef(svymean(~amd_self, d_nhis)))
g_nha  <- as.numeric(coef(svymean(~amd_self, d_nha)))
stopifnot(abs(g_nhis - 0.0288) < 0.0005, abs(g_nha - 0.0311) < 0.0005)

res <- function(df, des_c, des_s, label) {
  c1 <- svymean(~amd_self, des_c); s1 <- svymean(~amd_self, des_s)
  list(cohort = label,
       crude_weighted = as.numeric(coef(c1)), crude_se = as.numeric(SE(c1)),
       standardised = as.numeric(coef(s1)), standardised_se = as.numeric(SE(s1)),
       unweighted_prev = mean(df$amd_self), n = nrow(df), events = sum(df$amd_self))
}

# 40-69 restriction sensitivity
restr <- function(df) {
  df <- df[df$age < 70, ]
  stdr <- xtabs(w ~ band_sex, data = df)
  d0 <- des(df); d2 <- post(df, stdr)
  list(crude_weighted = as.numeric(coef(svymean(~amd_self, d0))),
       standardised = as.numeric(coef(svymean(~amd_self, d2))))
}

out <- list(
  standard = list(description = "pooled NHIS weighted age-band x sex distribution (18 cells, 80+ merged)",
                  cells = as.list(stdtab)),
  estimates = list(
    NHIS_2016_17    = res(nhis, d_nhis, d_nhis_p, "NHIS 2016-2017 self-reported macular degeneration"),
    NHANES_2005_08  = res(nha,  d_nha,  d_nha_p,  "NHANES 2005-2008 self-reported AMD (complete cases)"),
    KNHANES_2010_12 = res(kn,   d_kn,   d_kn_p,   "KNHANES 2010-2012 doctor-diagnosed AMD (E_AMD_dg)")),
  restricted_40_69 = list(NHIS = restr(nhis), NHANES = restr(nha), KNHANES = restr(kn)),
  gate = list(nhis_crude_weighted = g_nhis, nhanes_crude_weighted = g_nha),
  note = paste("Direct standardisation to the pooled NHIS age-sex distribution; linearised SEs from",
               "post-stratified designs. Reported-diagnosis outcomes differ across surveys in wording,",
               "era and healthcare context; the contrast is descriptive and consistent with differences",
               "in outcome ascertainment, healthcare contact and population composition, which this",
               "cross-sectional design cannot separate."))
write_json(out, OUT_JSON, auto_unbox = TRUE, digits = 8, pretty = TRUE)
for (nm in names(out$estimates)) {
  e <- out$estimates[[nm]]
  cat(sprintf("%-16s crude_w %.4f (%.4f)  standardised %.4f (%.4f)  unweighted %.4f  n %d ev %d\n",
              nm, e$crude_weighted, e$crude_se, e$standardised, e$standardised_se, e$unweighted_prev, e$n, e$events))
}
for (nm in names(out$restricted_40_69)) {
  r <- out$restricted_40_69[[nm]]
  cat(sprintf("40-69 %-10s crude_w %.4f  standardised %.4f\n", nm, r$crude_weighted, r$standardised))
}
cat("DONE ->", OUT_JSON, "\n")
