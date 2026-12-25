## =============================================================================
## 05a_measurement_qc.R
## Why is the PSU-level variance of glycaemic status so high (VPC 0.24 vs ~0.03
## for BMI and BP)? Checks whether it reflects the measurement process
## (biomarker specialist / team / HemoCue batch over time) rather than true
## area variation. Also builds analysis_data_step5.rds (adds specialist and
## team IDs) which the joint model script 05_joint_model.R needs.
##
## Run time: about 15-25 minutes (five small Gaussian brms models).
## Output: output/step5a_output.txt, output/analysis_data_step5.rds
## =============================================================================

pkgs <- c("haven", "dplyr", "brms", "posterior")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(haven); library(dplyr); library(brms); library(posterior) })

source("00_config.R")   # sets dir_data and dir_out
dir.create(dir_out, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step5a_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
options(width = 200)

## ---- 1. Merge specialist, team and test date --------------------------------
a  <- readRDS(file.path(dir_out, "analysis_data_final.rds"))
pr <- read_dta(file.path(dir_data, "BDPR81FL.DTA"),
               col_select = matches("^(hhid|hvidx|hv047|sb216|sb316|sb266[dmy]|sb366[dmy])$"))
names(pr) <- tolower(names(pr))
pr <- pr %>% mutate(across(-hhid, ~ as.numeric(zap_labels(.x))))
b <- a %>% mutate(hvidx = as.numeric(hvidx)) %>% left_join(pr, by = c("hhid", "hvidx")) %>%
  mutate(spec = ifelse(sex == "women", sb216, sb316),
         team = hv047,
         tday = ifelse(sex == "women", sb266d, sb366d),
         tmon = ifelse(sex == "women", sb266m, sb366m),
         tyr  = ifelse(sex == "women", sb266y, sb366y),
         test_date = suppressWarnings(as.Date(ISOdate(tyr, tmon, tday))),
         lglu = log(glu))
stopifnot(nrow(b) == nrow(a))
cat("==== 1. Linkage ====\n")
cat("Rows:", nrow(b), "| missing specialist:", sum(is.na(b$spec)), "| missing team:", sum(is.na(b$team)),
    "| missing test date:", sum(is.na(b$test_date)), "\n")
b$spec[is.na(b$spec)] <- -1
b$team[is.na(b$team)] <- -1
cat("Glucose reading missing:", sum(is.na(b$glu)), "adults (all on diabetes medication? ",
    all(b$dm_med[is.na(b$glu)]), ")\n")
cat("Distinct specialists:", n_distinct(b$spec), "| teams:", n_distinct(b$team), "\n")
cat("Test date range:", format(range(b$test_date, na.rm = TRUE)), "\n")

## ---- 2. Structure of specialists ---------------------------------------------
cat("\n==== 2. Specialist structure ====\n")
sp <- b %>% group_by(spec) %>% summarise(n = n(), n_psu = n_distinct(psu), n_team = n_distinct(team),
  n_div = n_distinct(division), pct_women = 100 * mean(sex == "women"),
  n_glu = sum(!is.na(glu)), glu_mean = mean(glu, na.rm = TRUE), glu_median = median(glu, na.rm = TRUE), dm_pct = 100 * mean(glyc3 == 2), ifg_pct = 100 * mean(glyc3 == 1),
  sbp_mean = mean(sbp), htn_pct = 100 * mean(bp3 == 2), bmi_mean = mean(bmi), .groups = "drop")
cat("Teams per specialist:\n"); print(table(sp$n_team))
cat("Divisions per specialist:\n"); print(table(sp$n_div))
cat("% women measured by each specialist (0 or 100 = sex-specific specialist):\n"); print(summary(sp$pct_women))
cat("Specialists per team:\n"); print(table(tapply(b$spec, b$team, n_distinct)))
cat("Specialists per PSU:\n"); print(table(tapply(b$spec, b$psu, n_distinct)))
hh2 <- b %>% group_by(hhid) %>% filter(n_distinct(sex) == 2) %>%
  summarise(same_spec = n_distinct(spec) == 1, same_day = n_distinct(test_date) == 1, .groups = "drop")
cat("Households with both a man and a woman:", nrow(hh2), "| same specialist:",
    round(100 * mean(hh2$same_spec), 1), "% | glucose tested same day:", round(100 * mean(hh2$same_day, na.rm = TRUE), 1), "%\n")
cat("\nSpecialist-level crude summaries, sorted by mean glucose:\n")
print(as.data.frame(sp %>% arrange(glu_mean)), digits = 3, row.names = FALSE)
cat("\nSpread of specialist means (specialists with n >= 100):\n")
sp100 <- sp %>% filter(n >= 100)
print(sapply(sp100[, c("glu_mean", "dm_pct", "ifg_pct", "sbp_mean", "htn_pct", "bmi_mean")],
             function(x) round(c(min = min(x, na.rm = TRUE), p25 = quantile(x, .25, names = FALSE, na.rm = TRUE), median = median(x, na.rm = TRUE),
                                 p75 = quantile(x, .75, names = FALSE, na.rm = TRUE), max = max(x, na.rm = TRUE)), 2)))

## ---- 3. Descriptive variance shares (adjusted R2, no inference) --------------
cat("\n==== 3. Adjusted R2 of outcome on grouping factors (descriptive) ====\n")
r2 <- function(f) round(summary(lm(f, data = b))$adj.r.squared, 3)
for (yv in c("lglu", "sbp", "z_lbmi")) {
  cat(sprintf("%-7s PSU %.3f | specialist %.3f | team %.3f | PSU+specialist %.3f | PSU+team %.3f\n", yv,
    r2(as.formula(paste(yv, "~ factor(psu)"))), r2(as.formula(paste(yv, "~ factor(spec)"))),
    r2(as.formula(paste(yv, "~ factor(team)"))), r2(as.formula(paste(yv, "~ factor(psu) + factor(spec)"))),
    r2(as.formula(paste(yv, "~ factor(psu) + factor(team)")))))
}
cat("(If PSU+specialist is clearly above PSU alone for glucose but not for BMI, specialists differ\n",
    " systematically WITHIN the same PSU, which points to measurement rather than area effects.)\n")

## ---- 4. Time pattern (HemoCue cuvette batch / drift) -------------------------
cat("\n==== 4. Glucose by fieldwork fortnight ====\n")
tp <- b %>% filter(!is.na(test_date)) %>%
  mutate(fortnight = as.Date(cut(test_date, "2 weeks"))) %>% group_by(fortnight) %>%
  summarise(n = n(), n_psu = n_distinct(psu), glu_mean = round(mean(glu, na.rm = TRUE), 2), dm_pct = round(100 * mean(glyc3 == 2), 1),
            ifg_pct = round(100 * mean(glyc3 == 1), 1), bmi_mean = round(mean(bmi), 2), .groups = "drop")
print(as.data.frame(tp), row.names = FALSE)

## ---- 5. PSU-mean correlations: raw and after removing specialist means -------
cat("\n==== 5. Correlation of PSU means (crude) ====\n")
b <- b %>% group_by(spec) %>% mutate(lglu_res = lglu - mean(lglu, na.rm = TRUE), sbp_res = sbp - mean(sbp)) %>% ungroup()
pm <- b %>% group_by(psu) %>% summarise(across(c(z_lbmi, sbp, lglu, lglu_res, sbp_res), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
print(round(cor(pm[, -1], use = "pairwise.complete.obs"), 3))

## ---- 6. Digit preference in glucose (mg/dl) -----------------------------------
cat("\n==== 6. Last digit of glucose in mg/dl (uniform ~10% each expected) ====\n")
mg <- round(b$glu_alt * 18)
print(round(100 * prop.table(table(mg %% 10)), 1))

## ---- 7. Bayesian variance decomposition (Gaussian, standardised outcomes) ----
cat("\n==== 7. Variance components: PSU vs specialist vs team ====\n")
b <- b %>% mutate(lglu_z = as.numeric(scale(lglu)), sbp_z = as.numeric(scale(sbp)),
                  spec = factor(spec), team = factor(team))
bg <- b %>% filter(!is.na(lglu_z))
cat("Glucose models use", nrow(bg), "adults with a glucose reading (the rest are on diabetes medication without a valid reading).\n")
cv <- "female + age_ns1 + age_ns2 + age_ns3 + age_ns4 + educ + wealth + marital + religion + position + head_female + hhsize_c + divres"
pri <- c(prior(normal(0, 1), class = "b"), prior(normal(0, 1), class = "sd"), prior(normal(0, 1), class = "sigma"),
         prior(normal(0, 2), class = "Intercept"))
vc <- function(f, label, dat = b) {
  t0 <- Sys.time()
  m <- brm(as.formula(f), data = dat, family = gaussian(), prior = pri, chains = 4, cores = 4, iter = 1000, warmup = 500,
           backend = "cmdstanr", seed = 2022, refresh = 0, silent = 2, control = list(adapt_delta = 0.9))
  d <- as_draws_df(m)
  sds <- grep("^sd_|^sigma$", names(d), value = TRUE)
  v <- sapply(sds, function(s) d[[s]]^2); tot <- rowSums(v)
  cat(sprintf("\n-- %s (%.1f min) | max Rhat %.3f | divergences %d\n", label, as.numeric(difftime(Sys.time(), t0, units = "mins")),
              max(rhat(m), na.rm = TRUE), sum(nuts_params(m)$Value[nuts_params(m)$Parameter == "divergent__"])))
  for (s in sds) {
    sh <- v[, s] / tot
    cat(sprintf("   %-22s SD %.3f | share of variance %.3f (95%% CrI %.3f-%.3f)\n", s, median(d[[s]]),
                median(sh), quantile(sh, .025), quantile(sh, .975)))
  }
  invisible(m)
}
g0 <- vc(paste("lglu_z ~", cv, "+ test_h + (1 | psu)"), "log glucose: PSU only", dat = bg)
g1 <- vc(paste("lglu_z ~", cv, "+ test_h + (1 | psu) + (1 | spec)"), "log glucose: PSU + specialist", dat = bg)
g2 <- vc(paste("lglu_z ~", cv, "+ test_h + (1 | psu) + (1 | spec) + (1 | team)"), "log glucose: PSU + specialist + team", dat = bg)
s0 <- vc(paste("sbp_z ~", cv, "+ month_f + ate30 + caff30 + tob30 + exer30 + (1 | psu)"), "SBP: PSU only")
s1 <- vc(paste("sbp_z ~", cv, "+ month_f + ate30 + caff30 + tob30 + exer30 + (1 | psu) + (1 | spec)"), "SBP: PSU + specialist")

## ---- 8. Save data for the joint model ------------------------------------------
b_out <- b %>% mutate(spec = as.character(spec), team = as.character(team)) %>%
  select(-any_of(c("sb216", "sb316", "sb266d", "sb266m", "sb266y", "sb366d", "sb366m", "sb366y", "tday", "tmon", "tyr")))
saveRDS(b_out, file.path(dir_out, "analysis_data_step5.rds"))
cat("\nSaved analysis_data_step5.rds with", nrow(b_out), "rows.\nDone. Log: output/step5a_output.txt\n")
sink()
