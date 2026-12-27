## =============================================================================
## 12b_fortnight_by_sex.R  -  did fasting glucose fall over fieldwork in the same way for men and women?
## Run time: a few seconds. Reads analysis_data_step5.rds only; descriptive check, fits no Bayesian model.
## Same fortnights and sample as section 4 of 05a_measurement_qc.R (adults with a test date); unweighted.
## Output: step13_fortnight_by_sex_output.txt and fortnight_by_sex.csv (output folder).
## =============================================================================
suppressPackageStartupMessages(library(dplyr))
source("00_config.R")   # sets dir_data and dir_out
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step13_fortnight_by_sex_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() }, width = 200)
cat("Script version 2026-12-26a | started", format(Sys.time()), "\n")
a <- readRDS(file.path(dir_out, "analysis_data_step5.rds"))
if (!"sex" %in% names(a)) a$sex <- ifelse(a$female == 1, "women", "men")
need <- c("sex", "test_date", "glu", "glyc3", "bmi")
if (!all(need %in% names(a))) stop("missing in analysis_data_step5.rds: ", paste(setdiff(need, names(a)), collapse = ", "))
b <- a %>% filter(!is.na(test_date)) %>%
  mutate(sex = as.character(sex), fortnight = as.Date(cut(test_date, "2 weeks")),
         period = ifelse(test_date >= as.Date("2022-10-31"), "late (from 31 Oct)", "early"),
         dm = as.integer(glyc3 == 2), ifg = as.integer(glyc3 == 1), lglu = log(glu))
cat("Adults with a test date:", nrow(b), "| men:", sum(b$sex == "men"), "| women:", sum(b$sex == "women"),
    "| glucose missing (on diabetes medication):", sum(is.na(b$glu)), "\n")

summ <- function(d) summarise(d, n = n(),
  glu_q1 = quantile(glu, .25, na.rm = TRUE), glu_median = median(glu, na.rm = TRUE), glu_q3 = quantile(glu, .75, na.rm = TRUE),
  glu_mean = mean(glu, na.rm = TRUE), dm_pct = 100 * mean(dm), ifg_pct = 100 * mean(ifg), bmi_mean = mean(bmi),
  r_bmi_lglu = suppressWarnings(cor(bmi, lglu, use = "complete.obs", method = "spearman")), .groups = "drop")
rnd <- function(d) mutate(d, across(where(is.double), ~ round(.x, 2)))

## ---- 1. By fortnight and sex ------------------------------------------------
cat("\n==== 1. By fieldwork fortnight and sex (glucose in mmol/L; r = Spearman BMI vs log glucose) ====\n")
t1 <- b %>% group_by(fortnight, sex) %>% summ() %>% rnd()
print(as.data.frame(t1), row.names = FALSE)

## ---- 2. Side by side: women minus men per fortnight -------------------------
cat("\n==== 2. Women minus men, per fortnight ====\n")
k <- c("fortnight", "n", "glu_median", "dm_pct", "ifg_pct", "r_bmi_lglu")
w <- merge(t1[t1$sex == "men", k], t1[t1$sex == "women", k], by = "fortnight", suffixes = c("_men", "_women")) %>%
  mutate(d_glu_median = glu_median_women - glu_median_men, d_dm = dm_pct_women - dm_pct_men,
         d_ifg = ifg_pct_women - ifg_pct_men, d_r = r_bmi_lglu_women - r_bmi_lglu_men)
print(as.data.frame(rnd(w)), row.names = FALSE)

## ---- 3. Early vs late fieldwork, by sex ---------------------------------------
cat("\n==== 3. Early vs late fieldwork, by sex ====\n")
t3 <- b %>% group_by(period, sex) %>% summ() %>% rnd()
print(as.data.frame(t3), row.names = FALSE)
cat("\nLate / early ratio, by sex:\n")
for (s in c("men", "women")) {
  e <- t3[t3$period == "early" & t3$sex == s, ]; l <- t3[t3$period != "early" & t3$sex == s, ]
  cat(sprintf("  %-5s  median glucose %.2f -> %.2f | diabetes %.1f%% -> %.1f%% (ratio %.2f) | IFG %.1f%% -> %.1f%% (ratio %.2f) | r(BMI, log glu) %.3f -> %.3f\n",
      s, e$glu_median, l$glu_median, e$dm_pct, l$dm_pct, l$dm_pct / e$dm_pct, e$ifg_pct, l$ifg_pct, l$ifg_pct / e$ifg_pct, e$r_bmi_lglu, l$r_bmi_lglu))
}

## ---- 4. Does the fall differ by sex? (descriptive check, not part of the Bayesian analysis) ----
cat("\n==== 4. Fortnight x sex interaction (descriptive check; unweighted, no clustering) ====\n")
b$fn <- factor(b$fortnight)
lr <- function(f0, f1, fam, lab, dat) {
  m0 <- glm(f0, family = fam, data = dat); m1 <- glm(f1, family = fam, data = dat)
  t <- anova(m0, m1, test = if (fam$family == "gaussian") "F" else "Chisq")
  cat(sprintf("  %-28s p = %s\n", lab, format.pval(tail(t[[ncol(t)]], 1), digits = 2, eps = 0.001)))
}
bg <- b[!is.na(b$lglu), ]
lr(lglu ~ fn + sex, lglu ~ fn * sex, gaussian(), "log glucose", bg)
lr(dm ~ fn + sex, dm ~ fn * sex, binomial(), "diabetes", b)
lr(ifg ~ fn + sex, ifg ~ fn * sex, binomial(), "IFG", b)
cat("  (A small p means the fortnight pattern differs between men and women.)\n")

write.csv(t1, file.path(dir_out, "fortnight_by_sex.csv"), row.names = FALSE)
cat("\nWrote fortnight_by_sex.csv\nDone", format(Sys.time()), "\n")
sink()
