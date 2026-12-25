## =============================================================================
## 04b_tables.R
## Final Table 1 (sample characteristics by sex) and Table 2 (survey-weighted
## prevalence of hypertension, diabetes, overweight/obesity and mean BMI by
## covariates, separately for men and women, 95% CIs; no p-values).
##
## Run AFTER 04_covariates_separate_models.R has saved
##   output/analysis_data_final.rds
## (only the data part of step 4 is needed; the brms models need not finish).
##
## Outputs (in the output folder):
##   table1_final.csv, table2_prevalence_by_sex.csv, step4b_output.txt
## =============================================================================

pkgs <- c("dplyr", "survey")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(survey) })
options(survey.lonely.psu = "adjust")

source("00_config.R")   # sets dir_data and dir_out
dir.create(dir_out, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step4b_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })

## ---- 1. Data ----------------------------------------------------------------
a <- readRDS(file.path(dir_out, "analysis_data_final.rds"))
cat("Analytic sample:", nrow(a), "\n"); print(table(a$sex))

yn <- function(x) factor(ifelse(x, "Yes", "No"), levels = c("No", "Yes"))
cap <- function(f) { f <- droplevels(factor(f)); levels(f) <- paste0(toupper(substring(levels(f), 1, 1)), substring(levels(f), 2)); f }

a <- a %>% mutate(
  hhsize_cat = cut(hhsize, c(0, 3, 5, 100), labels = c("1-3", "4-5", "6+")),
  head_sex   = factor(ifelse(head_female, "Female", "Male"), levels = c("Male", "Female")),
  month_cat  = droplevels(factor(month.abb[as.integer(as.character(month_f))], levels = month.abb)),
  ate30_f = yn(ate30), caff30_f = yn(caff30), tob30_f = yn(tob30), exer30_f = yn(exer30),
  tt = floor(test_time / 100) + (test_time %% 100) / 60,
  tt = ifelse(!is.na(tt) & tt >= 0 & tt < 24, tt, NA),
  test_cat = as.character(cut(tt, c(-Inf, 7, 8, 9, Inf), right = FALSE,
                              labels = c("Before 07:00", "07:00-07:59", "08:00-08:59", "09:00 or later"))),
  test_cat = droplevels(factor(ifelse(is.na(test_cat), "Not recorded", test_cat),
                    levels = c("Before 07:00", "07:00-07:59", "08:00-08:59", "09:00 or later", "Not recorded"))),
  bp_med_f = yn(bp_med), dm_med_f = yn(dm_med),
  bmi_asia = cut(bmi, c(0, 18.5, 23, 27.5, 100), right = FALSE,
                 labels = c("Underweight (<18.5)", "Normal (18.5-22.9)", "Overweight (23.0-27.4)", "Obese (>=27.5)")),
  bmi_who  = cut(bmi, c(0, 18.5, 25, 30, 100), right = FALSE,
                 labels = c("Underweight (<18.5)", "Normal (18.5-24.9)", "Overweight (25.0-29.9)", "Obese (>=30.0)")),
  bp_cat = factor(bp3, 0:2, c("Normal", "Pre-hypertension", "Hypertension")),
  gl_cat = factor(glyc3, 0:2, c("Normal", "Impaired fasting glucose", "Diabetes")),
  agegrp = droplevels(agegrp),
  educ = cap(educ), wealth = cap(wealth), marital = cap(marital), religion = cap(religion),
  position = cap(position), residence = cap(residence), division = cap(division),
  htn = as.numeric(bp3 == 2), dm = as.numeric(glyc3 == 2), ow = as.numeric(bmi >= 23))

des <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = a)
sexes <- c("men", "women")
ds <- list(men = subset(des, sex == "men"), women = subset(des, sex == "women"), all = des)
nsex <- table(a$sex)

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
safe <- function(expr) tryCatch(expr, error = function(e) NA_real_)
blank <- function(cols) setNames(as.list(rep("", length(cols))), cols)

## ---- 2. Table 1 -------------------------------------------------------------
t1_vars <- list(
  "Sociodemographic" = NULL,
  agegrp = "Age group (years)", educ = "Education", wealth = "Wealth quintile",
  marital = "Marital status", religion = "Religion (household)", position = "Position in household",
  head_sex = "Sex of household head", hhsize_cat = "Household size (members)",
  residence = "Place of residence", division = "Division",
  "Outcomes" = NULL,
  bmi_asia = "BMI category, WHO Asian cut-offs (kg/m2)",
  bp_cat = "Blood pressure status (JNC7)", bp_med_f = "Taking antihypertensive medication",
  gl_cat = "Glycaemic status (WHO, fasting)", dm_med_f = "Taking diabetes medication")
t1_cont <- list(age = c("Age (years)", 1), bmi = c("BMI (kg/m2)", 1), sbp = c("Systolic BP (mmHg)", 1),
                dbp = c("Diastolic BP (mmHg)", 1), glu = c("Fasting plasma glucose (mmol/L)", 2))

cols1 <- c("Characteristic", sprintf("Men (n = %s)", format(nsex[["men"]], big.mark = ",")),
           sprintf("Women (n = %s)", format(nsex[["women"]], big.mark = ",")),
           sprintf("Total (n = %s)", format(nrow(a), big.mark = ",")))
rows1 <- list()
add1 <- function(...) rows1[[length(rows1) + 1]] <<- setNames(list(...), cols1)

for (nm in names(t1_vars)) {
  lab <- t1_vars[[nm]]
  if (is.null(lab)) { add1(toupper(nm), "", "", ""); next }
  v <- nm; lv <- levels(a[[v]]); f <- as.formula(paste0("~", v))
  cells <- lapply(c("men", "women", "all"), function(s) {
    dd <- if (s == "all") a else a[a$sex == s, ]
    n  <- as.integer(table(factor(dd[[v]], levels = lv)))
    pr <- as.numeric(prop.table(svytable(f, ds[[s]]))[lv]) * 100
    sprintf("%s (%.1f)", format(n, big.mark = ","), pr)
  })
  add1(lab, "", "", "")
  for (i in seq_along(lv)) add1(paste0("   ", lv[i]), cells[[1]][i], cells[[2]][i], cells[[3]][i])
}
add1("CONTINUOUS MEASURES, mean (SD)", "", "", "")
for (v in names(t1_cont)) {
  lab <- t1_cont[[v]][1]; dg <- as.integer(t1_cont[[v]][2]); f <- as.formula(paste0("~", v))
  cells <- sapply(c("men", "women", "all"), function(s) {
    m <- as.numeric(coef(svymean(f, ds[[s]], na.rm = TRUE))); sdv <- sqrt(as.numeric(coef(svyvar(f, ds[[s]], na.rm = TRUE))))
    sprintf(paste0("%.", dg, "f (%.", dg, "f)"), m, sdv)
  })
  add1(lab, cells[1], cells[2], cells[3])
}
tab1 <- bind_rows(rows1)
notes1 <- c(
  "Notes: n = unweighted count; % = survey-weighted percentage (BDHS 2022 household weight hv005); means and SDs are weighted.",
  "No significance tests are shown: the sample is large and descriptive differences are not the inferential target; adjusted sex differences come from the Bayesian joint model.",
  "Hypertension: SBP >=140 or DBP >=90 mmHg (mean of 2nd and 3rd readings) or current antihypertensive medication; pre-hypertension: SBP 120-139 or DBP 80-89.",
  "Diabetes: fasting plasma glucose >=7.0 mmol/L or current diabetes medication; impaired fasting glucose: 6.1-6.9 mmol/L (WHO). Adults fasting <8 h at the test were excluded.",
  "Household religion was taken from interviewed women in the household; where no woman was interviewed it was assigned the majority religion of the PSU.",
  sprintf(paste("Fasting plasma glucose mean (SD) excludes %d adults (%d men, %d women) with no glucose reading;",
                "%d of them take diabetes medication and are classified as having diabetes."),
          sum(is.na(a$glu)), sum(is.na(a$glu) & a$sex == "men"), sum(is.na(a$glu) & a$sex == "women"),
          sum(is.na(a$glu) & a$dm_med)),
  "Glucose values are not adjusted for the decline in measured glucose over the fieldwork period (see Supplement).")
tab1_out <- bind_rows(tab1, bind_rows(lapply(notes1, function(z) setNames(as.list(c(z, rep("", 3))), cols1))))
write.csv(tab1_out, file.path(dir_out, "table1_final.csv"), row.names = FALSE, na = "")
cat("\n==== TABLE 1 ====\n"); print(as.data.frame(tab1), right = FALSE, row.names = FALSE)

## Not in Table 1 (kept lean): numbers for one Results sentence and the Methods
wpct <- function(v) sapply(ds, function(d) 100 * as.numeric(prop.table(svytable(as.formula(paste0("~", v)), d))))
cat("\nFor the Results text: BMI by WHO standard cut-offs, weighted % (columns men, women, total):\n")
w <- wpct("bmi_who"); rownames(w) <- levels(a$bmi_who); print(round(w, 1))
cat("\nFor the Methods (measurement conditions, weighted %, men / women / total):\n")
for (v in c("ate30_f", "caff30_f", "tob30_f", "exer30_f")) cat(sprintf("  %-9s yes: %s\n", v, paste(sprintf("%.1f", wpct(v)[2, ]), collapse = " / ")))
cat("  Glucose test time not recorded:", sum(a$test_cat == "Not recorded"), "adults\n")

## ---- 3. Table 2 -------------------------------------------------------------
t2_vars <- list(agegrp = "Age group (years)", educ = "Education", wealth = "Wealth quintile",
  marital = "Marital status", religion = "Religion (household)", position = "Position in household",
  head_sex = "Sex of household head", hhsize_cat = "Household size (members)",
  residence = "Place of residence", division = "Division", bmi_asia = "BMI category (WHO Asian cut-offs)")
outs <- c(htn = "Hypertension % (95% CI)", dm = "Diabetes % (95% CI)", ow = "Overweight/obesity % (95% CI)",
          bmi = "Mean BMI (95% CI)")
cols2 <- c("Characteristic", unlist(lapply(c("Men", "Women"), function(s) c(paste(s, "n"), paste(s, outs)))))

est <- function(d, y, n) {
  if (n < 25) return("n<25")
  if (y == "bmi") { r <- svymean(~bmi, d); ci <- confint(r)
    s <- sprintf("%.1f (%.1f-%.1f)", coef(r), ci[1], ci[2]) }
  else { r <- svyciprop(as.formula(paste0("~", y)), d, method = "logit"); ci <- attr(r, "ci")
    s <- sprintf("%.1f (%.1f-%.1f)", 100 * as.numeric(coef(r)), 100 * ci[1], 100 * ci[2]) }
  if (n < 50) paste0("[", s, "]") else s
}
rows2 <- list()
add2 <- function(vals) rows2[[length(rows2) + 1]] <<- setNames(as.list(vals), cols2)

tot <- c("Total")
for (s in sexes) tot <- c(tot, format(nsex[[s]], big.mark = ","), sapply(names(outs), function(y) est(ds[[s]], y, nsex[[s]])))
add2(tot)
for (v in names(t2_vars)) {
  hdr <- c(t2_vars[[v]])
  for (s in sexes) hdr <- c(hdr, "", rep("", length(outs)))
  add2(hdr)
  for (l in levels(a[[v]])) {
    r <- c(paste0("   ", l))
    for (s in sexes) {
      idx <- ds[[s]]$variables[[v]] == l
      n <- sum(idx, na.rm = TRUE)
      dl <- ds[[s]][which(idx), ]
      r <- c(r, format(n, big.mark = ","),
             sapply(names(outs), function(y) if (v == "bmi_asia" && y %in% c("ow", "bmi")) "-" else if (n == 0) "-" else est(dl, y, n)))
    }
    add2(r)
  }
}
tab2 <- bind_rows(rows2)
notes2 <- c(
  "Notes: n = unweighted count; percentages, means and 95% CIs are survey-weighted (household weight hv005) with design-based SEs (PSU clustering, division x residence strata). CIs for proportions use the logit method.",
  "Estimates based on 25-49 unweighted cases are shown in [brackets]; estimates based on <25 cases are suppressed (n<25), following DHS reporting conventions.",
  "Overweight/obesity: BMI >=23.0 kg/m2 (WHO Asian cut-off). Hypertension and diabetes include current medication use. '-' = not applicable (BMI category defines the outcome).",
  "These are unadjusted descriptive estimates; adjusted sex differences come from the joint model.")
tab2_out <- bind_rows(tab2, bind_rows(lapply(notes2, function(z) setNames(as.list(c(z, rep("", length(cols2) - 1))), cols2))))
write.csv(tab2_out, file.path(dir_out, "table2_prevalence_by_sex.csv"), row.names = FALSE, na = "")
cat("\n==== TABLE 2 ====\n"); print(as.data.frame(tab2), right = FALSE, row.names = FALSE)

## ---- 4. Quick checks ---------------------------------------------------------
cat("\n==== Checks ====\n")
cat("Religion assigned from PSU majority:", sum(a$religion_imputed), "\n")
cat("Glucose test time not recorded:", sum(a$test_cat == "Not recorded"), "\n")
cat("\nDone. Files written to:", dir_out, "\n")
sink()
