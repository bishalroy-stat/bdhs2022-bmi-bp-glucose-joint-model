## =====================================================================
## Step 3: final analysis dataset + survey-weighted Table 1 by sex
## BDHS 2022 PR file. Decisions fixed here:
##  - Glucose: sb267g/sb367g (mmol/L, plasma-equivalent) = official BDHS
##    2022 values (Tables 14.6.1-14.6.2). sb267/18 kept for sensitivity.
##  - Fasting: exclude if the test-appointment flag says < 8 h since food.
##  - Pregnant women excluded; pregnancy assumed "no" where not asked.
## Outputs -> the output folder
## =====================================================================

pkgs <- c("haven", "dplyr", "survey")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(haven); library(dplyr); library(survey)

source("00_config.R")   # sets dir_data and dir_out
dir.create(dir_out, showWarnings = FALSE)
sink(file.path(dir_out, "step3_output.txt"), split = TRUE)
options(width = 160)
options(error = function() { cat("\n*** SCRIPT STOPPED WITH AN ERROR: ", geterrmessage(), "\n"); while (sink.number() > 0) sink() })

pr <- read_dta(file.path(dir_data, "BDPR81FL.DTA"))
names(pr) <- tolower(names(pr))

num  <- function(x) as.numeric(zap_labels(x))
yes  <- function(x) { f <- tolower(as.character(as_factor(x))); ifelse(is.na(f), NA, f == "yes") }
ok   <- function(x, lo, hi) { x <- num(x); ifelse(!is.na(x) & x >= lo & x <= hi, x, NA) }
sexval <- function(m, w, female) ifelse(female, w, m)
granted <- function(x) tolower(as.character(as_factor(x))) %in% "granted"

## ---- 1. Person-level variables -------------------------------------------
d <- pr %>% mutate(
  female  = num(hv104) == 2,
  sex     = factor(ifelse(female, "women", "men"), levels = c("men", "women")),
  age     = ifelse(num(hv105) %in% 0:95, num(hv105), NA),
  defacto = yes(hv103), bp_hh = yes(shbpbg),
  psu = num(hv021), strata = num(hv022), wt = num(hv005) / 1e6,
  # BP (DHS final = mean of readings 2 and 3; verified in step 2)
  sbp = sexval(ok(mbp24, 60, 300), ok(wbp24, 60, 300), female),
  dbp = sexval(ok(mbp25, 30, 200), ok(wbp25, 30, 200), female),
  bp_med = sexval(yes(mbp19), yes(wbp19), female) %in% TRUE,
  # glucose
  glu  = sexval(ok(sb367g, 1, 35), ok(sb267g, 1, 35), female),          # primary
  glu_alt = sexval(ok(sb367, 20, 600), ok(sb267, 20, 600), female) / 18, # sensitivity
  dm_med = sexval(yes(sb340), yes(sb240), female) %in% TRUE,
  # appointment at which glucose was tested, and the < 8 h fasting flag there
  appt_w = ifelse(granted(sb260c), "c", ifelse(granted(sb260b), "b", ifelse(granted(sb260a), "a", NA))),
  appt_m = ifelse(granted(sb360c), "c", ifelse(granted(sb360b), "b", ifelse(granted(sb360a), "a", NA))),
  appt   = sexval(appt_m, appt_w, female),
  fl_w = case_when(appt_w == "a" ~ num(sb263a), appt_w == "b" ~ num(sb263b), appt_w == "c" ~ num(sb263c)),
  fl_m = case_when(appt_m == "a" ~ num(sb363a), appt_m == "b" ~ num(sb363b), appt_m == "c" ~ num(sb363c)),
  not_fasted = sexval(fl_m, fl_w, female) %in% 2,
  # anthropometry
  wt_kg = sexval(ok(hb2, 200, 2500), ok(ha2, 200, 2500), female) / 10,
  ht_cm = sexval(ok(hb3, 1000, 2200), ok(ha3, 1000, 2200), female) / 10,
  bmi = wt_kg / (ht_cm / 100)^2,
  preg_raw = ifelse(female, yes(ha54), FALSE),
  # covariates
  division  = as_factor(hv024, levels = "labels"),
  residence = as_factor(hv025, levels = "labels"),
  wealth    = as_factor(hv270, levels = "labels"),
  educ_raw  = as_factor(hv106, levels = "labels"),
  marital_raw = as_factor(hv115, levels = "labels")
)

cat("==== 1. Raw covariate categories (to check recodes) ====\n")
print(table(d$educ_raw, useNA = "ifany")); print(table(d$marital_raw, useNA = "ifany"))

## ---- 2. Pregnancy: where was it not asked? --------------------------------
w <- d %>% filter(age >= 18, defacto %in% TRUE, bp_hh %in% TRUE, female)
w$agegrp <- cut(w$age, c(17, 49, 120), labels = c("18-49", "50+"))
cat("\n==== 2. Pregnancy status among women in BP/glucose households, by age and marital status ====\n")
print(table(age = w$agegrp, pregnant = w$preg_raw, useNA = "ifany"))
print(table(marital = w$marital_raw, pregnant = w$preg_raw, useNA = "ifany"))
d$pregnant <- d$preg_raw %in% TRUE   # not asked -> treated as not pregnant (checked above)

## ---- 3. Recode covariates ---------------------------------------------------
d <- d %>% mutate(
  educ = factor(case_when(
    grepl("no education|preschool", educ_raw, ignore.case = TRUE) ~ "none",
    grepl("primary", educ_raw, ignore.case = TRUE) ~ "primary",
    grepl("secondary", educ_raw, ignore.case = TRUE) ~ "secondary",
    grepl("higher", educ_raw, ignore.case = TRUE) ~ "higher"),
    levels = c("none", "primary", "secondary", "higher")),
  marital = factor(case_when(
    grepl("never", marital_raw, ignore.case = TRUE) ~ "never married",
    grepl("^married$|^living together", marital_raw, ignore.case = TRUE) ~ "currently married",
    !is.na(marital_raw) ~ "formerly married"),
    levels = c("currently married", "never married", "formerly married")),
  agegrp = cut(age, c(17, 29, 39, 49, 59, 69, 120), labels = c("18-29", "30-39", "40-49", "50-59", "60-69", "70+")),
  # outcomes
  bp3 = case_when(bp_med ~ 2L, is.na(sbp) | is.na(dbp) ~ NA_integer_,
                  sbp >= 140 | dbp >= 90 ~ 2L, sbp >= 120 | dbp >= 80 ~ 1L, TRUE ~ 0L),
  glyc3 = case_when(dm_med ~ 2L, is.na(glu) ~ NA_integer_,
                    glu >= 7.0 ~ 2L, glu >= 6.1 ~ 1L, TRUE ~ 0L),
  glyc3_alt = case_when(dm_med ~ 2L, is.na(glu_alt) ~ NA_integer_,
                        glu_alt >= 7.0 ~ 2L, glu_alt >= 6.1 ~ 1L, TRUE ~ 0L),
  bmi_ok = !is.na(bmi) & bmi >= 12 & bmi <= 60
)

## ---- 4. Sample flow ----------------------------------------------------------
flow <- list()
s <- d %>% filter(age >= 18);                       flow[["1 Household members 18+"]] <- s
s <- s %>% filter(defacto %in% TRUE);               flow[["2 De facto"]] <- s
s <- s %>% filter(bp_hh %in% TRUE);                 flow[["3 Selected for BP/glucose"]] <- s
elig <- s
s <- s %>% filter(!pregnant);                       flow[["4 Not pregnant"]] <- s
s <- s %>% filter(!is.na(bp3));                     flow[["5 Valid BP status"]] <- s
s <- s %>% filter(!is.na(glyc3));                   flow[["6 Valid glycaemic status"]] <- s
s <- s %>% filter(dm_med | !not_fasted);            flow[["7 Fasted >= 8 h (or on DM medication)"]] <- s
s <- s %>% filter(bmi_ok);                          flow[["8 Valid BMI"]] <- s
s <- s %>% filter(!is.na(educ), !is.na(wealth), !is.na(marital), !is.na(residence), !is.na(division))
flow[["9 Complete covariates = ANALYTIC SAMPLE"]] <- s
a <- s
ft <- do.call(rbind, lapply(names(flow), function(k)
  data.frame(step = k, men = sum(flow[[k]]$sex == "men"), women = sum(flow[[k]]$sex == "women"))))
ft$total <- ft$men + ft$women
cat("\n==== 4. Sample flow ====\n"); print(ft, row.names = FALSE, right = FALSE)
write.csv(ft, file.path(dir_out, "step3_sample_flow.csv"), row.names = FALSE)

## ---- 5. Survey-weighted Table 1 by sex --------------------------------------
a <- a %>% mutate(
  bp_cat = factor(bp3, 0:2, c("normal", "pre-hypertension", "hypertension")),
  gl_cat = factor(glyc3, 0:2, c("normal", "IFG", "diabetes")),
  bmi_cat = cut(bmi, c(0, 18.5, 23, 27.5, 100), right = FALSE,
                labels = c("underweight <18.5", "normal 18.5-22.9", "overweight 23-27.4", "obese >=27.5")))
des <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = a)

catvars <- c("agegrp", "educ", "wealth", "marital", "residence", "division", "bmi_cat", "bp_cat", "gl_cat")
rows <- list()
for (v in catvars) {
  tb <- svytable(as.formula(paste0("~", v, "+sex")), des)
  pc <- prop.table(tb, 2)
  p <- tryCatch(svychisq(as.formula(paste0("~", v, "+sex")), des)$p.value, error = function(e) NA)
  lv <- levels(a[[v]])
  for (l in lv) {
    rows[[length(rows) + 1]] <- data.frame(variable = v, level = l,
      men_n = sum(a$sex == "men" & a[[v]] == l), men_pct = round(100 * pc[l, "men"], 1),
      women_n = sum(a$sex == "women" & a[[v]] == l), women_pct = round(100 * pc[l, "women"], 1),
      p_value = ifelse(l == lv[1], signif(p, 3), NA))
  }
}
for (v in c("age", "bmi", "sbp", "dbp", "glu")) {
  m  <- svyby(as.formula(paste0("~", v)), ~sex, des, svymean, na.rm = TRUE)
  tt <- tryCatch(svyttest(as.formula(paste0(v, "~sex")), des)$p.value, error = function(e) NA)
  rows[[length(rows) + 1]] <- data.frame(variable = v, level = "mean (SE)",
    men_n = sum(a$sex == "men"), men_pct = sprintf("%.2f (%.2f)", m[1, 2], SE(m)[1]),
    women_n = sum(a$sex == "women"), women_pct = sprintf("%.2f (%.2f)", m[2, 2], SE(m)[2]),
    p_value = signif(as.numeric(tt), 3))
}
tab1 <- do.call(rbind, lapply(rows, function(r) { r$men_pct <- as.character(r$men_pct); r$women_pct <- as.character(r$women_pct); r }))
cat("\n==== 5. Table 1: unweighted n, survey-weighted % (or mean, SE), design-based p ====\n")
print(tab1, row.names = FALSE, right = FALSE)
write.csv(tab1, file.path(dir_out, "table1_by_sex.csv"), row.names = FALSE)

## ---- 6. Glucose sensitivity: official vs mg/dl-based -------------------------
cat("\n==== 6. Weighted diabetes / IFG by glucose version ====\n")
print(svyby(~I(glyc3 == 2) + I(glyc3 == 1) + I(glyc3_alt == 2) + I(glyc3_alt == 1), ~sex, des, svymean))

## ---- 7. Weight structure for the multilevel weighting plan ------------------
cat("\n==== 7. Weights: hv005 by stratum (constant within PSU, checked in step 1) ====\n")
wsum <- a %>% group_by(strata) %>% summarise(psus = n_distinct(psu), adults = n(),
          w_min = min(wt), w_med = median(wt), w_max = max(wt), .groups = "drop")
print(as.data.frame(wsum), digits = 3)
cat("Kish design effect due to weighting:", round(1 + var(a$wt) / mean(a$wt)^2, 3), "\n")

## ---- 8. Save ------------------------------------------------------------------
keep <- c("hhid", "hvidx", "psu", "strata", "wt", "division", "residence", "wealth", "educ", "marital",
          "sex", "female", "age", "agegrp", "bmi", "sbp", "dbp", "bp_med", "bp3", "glu", "glu_alt",
          "dm_med", "glyc3", "glyc3_alt")
saveRDS(a[, keep], file.path(dir_out, "analysis_data.rds"))
# eligible adults with an inclusion flag (not used by the later scripts)
elig$included <- paste(elig$hhid, elig$hvidx) %in% paste(a$hhid, a$hvidx)
saveRDS(elig[, c("hhid", "hvidx", "psu", "strata", "wt", "sex", "age", "residence", "division", "wealth", "included")],
        file.path(dir_out, "eligible_adults.rds"))
cat("\nSaved analysis_data.rds (", nrow(a), "adults ) and eligible_adults.rds (", nrow(elig), ")\n")

## ---- 9. Is the Stan toolchain ready? (needed for step 4) -----------------------
cat("\n==== 9. Stan toolchain check ====\n")
if (!requireNamespace("cmdstanr", quietly = TRUE))
  install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
ok_tc <- tryCatch({ cmdstanr::check_cmdstan_toolchain(fix = TRUE); TRUE }, error = function(e) { cat("Toolchain problem:", conditionMessage(e), "\n"); FALSE })
cat("Toolchain OK:", ok_tc, "\n")
cs <- tryCatch(cmdstanr::cmdstan_version(), error = function(e) NA)
cat("CmdStan installed version:", as.character(cs), "\n")
sink()
cat("\nDone. Log: output/step3_output.txt (and table1_by_sex.csv)\n")
