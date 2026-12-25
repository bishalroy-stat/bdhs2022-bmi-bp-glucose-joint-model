## =============================================================================
## 08_vif_check.R  -  multicollinearity check of the joint model's covariates
## Generalised VIF (Fox & Monette 1992): each multi-column term (age spline, female x age spline,
## factors, fortnight) counts as one term; GVIF^(1/(2*Df)) is comparable to sqrt(VIF) for 1-df terms.
## Rule of thumb: GVIF^(1/(2*Df)) > 2.24 (VIF > 5) worth a look, > 3.16 (VIF > 10) a problem.
## Needs no fitted model: safe to run in a SECOND R session while a model is running.
## Writes only output/step8_vif_output.txt. Run time: ~1 minute.
## =============================================================================
pkgs <- c("dplyr")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(splines) })
source("00_config.R")   # sets dir_data and dir_out
log_file <- file.path(dir_out, "step8_vif_output.txt")
sink(log_file, split = TRUE)   # own log only
cat("08_vif_check.R | started", format(Sys.time()), "\n")
RUN <- "full"; MODEL <- "main"

variants <- list(
  main       = list(indep = 0, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2),
  nodate     = list(indep = 0, use_spec = 0, date = 0, prior_b = 1,   prior_tau = 1,   lkj_eta = 2),
  spec       = list(indep = 0, use_spec = 1, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2),
  indep      = list(indep = 1, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2),
  prior_wide = list(indep = 0, use_spec = 0, date = 1, prior_b = 2.5, prior_tau = 2.5, lkj_eta = 1),
  # subsets: adults on no BP or diabetes medication; fieldwork after the glucose drift (from 31 Oct 2022)
  untreated  = list(indep = 0, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2,
                    subset = "!bp_med & !dm_med", date_df = 4),
  late       = list(indep = 0, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2,
                    subset = "tdays >= 126", date_df = 2),
  # BMI as a covariate: BMI enters the BP and glycaemic equations as a natural spline
  # (df 3) with sex-specific shape; the only individual-level residual correlation estimated is BP-glycaemic.
  bmicov     = list(indep = 0, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2, bmicov = 1),
  # Survey-weighted pseudo-posterior (Savitsky & Williams 2022): each adult's likelihood contribution is
  # raised to the household weight hv005 (scaled to sum to N); each PSU random-effect prior to hv005^alpha
  # (scaled to sum to J). hv005 is constant within PSU, so alpha splits the weight between levels.
  weighted   = list(indep = 0, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2,
                    weighted = 1, alpha = 0.5))
vs <- variants[[MODEL]]
if (is.null(vs$bmicov))   vs$bmicov   <- 0
if (is.null(vs$weighted)) vs$weighted <- 0

## ---- 1. Data ------------------------------------------------------------------
f_in <- file.path(dir_out, "analysis_data_step5.rds")
if (!file.exists(f_in)) stop("analysis_data_step5.rds not found: run 05a_measurement_qc.R first.")
a  <- readRDS(f_in)
tc <- readRDS(file.path(dir_out, "transform_constants.rds"))
a <- a %>% mutate(
  mnum = as.integer(as.character(month_f)),
  # June-July have <50 adults each: merged with August to avoid unstable sparse dummies
  month_g = factor(case_when(mnum <= 8 ~ "jun-aug", mnum == 9 ~ "sep", mnum == 10 ~ "oct",
                             mnum == 11 ~ "nov", TRUE ~ "dec"), levels = c("jun-aug", "sep", "oct", "nov", "dec")),
  tdays = as.numeric(test_date - as.Date("2022-06-27"))) %>%
  group_by(psu) %>% mutate(tdays = ifelse(is.na(tdays), median(tdays, na.rm = TRUE), tdays)) %>% ungroup() %>%
  mutate(tdays = ifelse(is.na(tdays), median(tdays, na.rm = TRUE), tdays))
dns <- ns(a$tdays, df = 4); colnames(dns) <- paste0("date_ns", 1:4)   # basis fixed on the full sample
a <- cbind(a, dns)
a$fortnight <- factor(pmax(floor(a$tdays / 14), 2))   # 14-day bins from 27 Jun 2022; first bins (n~520) merged
for (k in 1:4) a[[paste0("fage", k)]] <- a$female * (a[[paste0("age_ns", k)]] - mean(a[[paste0("age_ns", k)]]))
cat("\nFieldwork period by division (adults; early = before 31 Oct 2022) and diabetes % in each period:\n")
print(as.data.frame(a %>% mutate(period = ifelse(tdays < 126, "early", "late")) %>% group_by(division, period) %>%
  summarise(n = n(), dm_pct = round(100 * mean(glyc3 == 2), 1), ifg_pct = round(100 * mean(glyc3 == 1), 1),
            bmi = round(mean(bmi), 2), .groups = "drop")), row.names = FALSE)
if (RUN == "pilot") {
  set.seed(2022)
  keep <- sample(unique(a$psu), 100)
  a <- a %>% filter(psu %in% keep) %>% droplevels()
}
if (!is.null(vs$subset)) {
  a <- a %>% filter(eval(parse(text = vs$subset))) %>% droplevels()   # drop empty levels (e.g. early fortnights in "late")
  dns2 <- ns(a$tdays, df = vs$date_df)               # date spline re-based on the subset's date range
  for (k in 1:4) a[[paste0("date_ns", k)]] <- if (k <= vs$date_df) dns2[, k] else 0
  cat("Subset", MODEL, ":", vs$subset, "->", nrow(a), "adults\n")
}
cform <- ~ female + age_ns1 + age_ns2 + age_ns3 + age_ns4 + educ + wealth + marital + religion + position +
  head_female + hhsize_c + divres
# Fieldwork-date adjustment = fieldwork-fortnight fixed effects (revised 2026-12-20). The df-4 spline
# could not follow the abrupt glucose drop around 31 Oct and left diabetes under-predicted by ~1.7x
# after that date in the predictive checks; fortnight indicators follow a step change.
if (vs$date == 1) cform <- update(cform, ~ . + fortnight)
# Sex-specific age curves: age gradients of BP and glucose differ by sex (menopause), and the first
# pilot under-predicted HTN & diabetes co-occurrence in women when age effects were forced equal.
# Interactions use age splines centred on the full-sample mean, so the "female" coefficient is the
# adjusted sex difference at the average age profile (not at age 18).
cform <- update(cform, ~ . + fage1 + fage2 + fage3 + fage4)
X  <- model.matrix(cform, a)[, -1, drop = FALSE]
X  <- X[, apply(X, 2, function(z) length(unique(z)) > 1), drop = FALSE]   # drops empty strata dummies in pilot
# with the date spline in all equations, calendar month is redundant in the BP equation
bform <- if (vs$date == 1) ~ ate30 + caff30 + tob30 + exer30 else ~ month_g + ate30 + caff30 + tob30 + exer30
Xb <- model.matrix(bform, a)[, -1, drop = FALSE]
Xb <- Xb[, apply(Xb, 2, function(z) length(unique(z)) > 1), drop = FALSE]
Xg <- matrix(a$test_h, ncol = 1, dimnames = list(NULL, "test_h"))
if (vs$bmicov == 1) {
  # BMI covariate: natural spline of standardised log-BMI (df 3) plus female x centred spline (sex-specific
  # shape). The same columns enter the BP and the glycaemic equations (separate coefficients).
  bmi_basis <- ns(a$z_lbmi, df = 3)
  Bm <- unclass(bmi_basis)[, 1:3]; colnames(Bm) <- paste0("bmi_ns", 1:3)
  Fb <- a$female * sweep(Bm, 2, colMeans(Bm)); colnames(Fb) <- paste0("female_bmi_ns", 1:3)
  Xb <- cbind(Xb, Bm, Fb); Xg <- cbind(Xg, Bm, Fb)
}
ctr <- function(M) sweep(M, 2, colMeans(M))
ncore <- parallel::detectCores(logical = TRUE)
thr <- max(1, floor(ncore / 4))
sdat <- list(
  N = nrow(a), J = n_distinct(a$psu), S = n_distinct(a$spec), K = ncol(X), Kb = ncol(Xb), Kg = ncol(Xg),
  X = unname(ctr(X)), Xb = unname(ctr(Xb)), Xg = unname(ctr(Xg)),
  y1 = a$z_lbmi, y2 = as.integer(a$bp3) + 1L, y3 = as.integer(a$glyc3) + 1L,
  sex = ifelse(a$female == 1, 2L, 1L),
  psu = as.integer(factor(a$psu)), spec = as.integer(factor(a$spec)),
  G = if (vs$date == 1) nlevels(droplevels(a$fortnight)) else 1L,
  fn = if (vs$date == 1) as.integer(droplevels(a$fortnight)) else rep(1L, nrow(a)),
  indep = vs$indep, use_spec = vs$use_spec, compute_ll = 0L, bmicov = vs$bmicov,
  w_obs = if (vs$weighted == 1) a$wt / mean(a$wt) else rep(1, nrow(a)),
  w_psu = if (vs$weighted == 1) {
    wj <- tapply(a$wt, as.integer(factor(a$psu)), function(z) z[1])^vs$alpha; as.vector(wj / mean(wj))
  } else rep(1, n_distinct(a$psu)),
  prior_b = vs$prior_b, prior_tau = vs$prior_tau, lkj_eta = vs$lkj_eta,
  z_ow = (log(23) - tc$lbmi_mean) / tc$lbmi_sd,
  grainsize = max(50L, as.integer(nrow(a) / (thr * 8))))

## ---- GVIF ----------------------------------------------------------------------
gvif <- function(M, assign, labels) {
  R <- cor(M); dR <- det(R)
  out <- lapply(unique(assign), function(t) {
    i <- which(assign == t)
    g <- det(R[i, i, drop = FALSE]) * det(R[-i, -i, drop = FALSE]) / dR
    data.frame(term = labels[t], df = length(i), GVIF = g, GVIF_adj = g^(1 / (2 * length(i))))
  })
  o <- bind_rows(out); o$flag <- ifelse(o$GVIF_adj > 3.16, "PROBLEM", ifelse(o$GVIF_adj > 2.24, "check", ""))
  o
}
run_gvif <- function(form, title) {
  mm <- model.matrix(form, a)
  asg <- attr(mm, "assign")[-1]; mm <- mm[, -1, drop = FALSE]
  keep <- apply(mm, 2, function(z) length(unique(z)) > 1); mm <- mm[, keep, drop = FALSE]; asg <- asg[keep]
  cat("\n====", title, "| columns:", ncol(mm), "| condition number of scaled X:",
      round(kappa(scale(mm), exact = TRUE), 1), "====\n")
  g <- gvif(mm, asg, attr(terms(form), "term.labels"))
  g$GVIF <- round(g$GVIF, 2); g$GVIF_adj <- round(g$GVIF_adj, 2)
  print(g, row.names = FALSE)
  invisible(g)
}
base <- ~ female + age_ns1 + age_ns2 + age_ns3 + age_ns4 + educ + wealth + marital + religion + position +
  head_female + hhsize_c + divres + fortnight
# 1. As in the model. Age splines and the female x age splines are entered as grouped terms.
a$age_spline <- as.matrix(a[, paste0("age_ns", 1:4)]); a$female_x_age <- as.matrix(a[, paste0("fage", 1:4)])
g1 <- run_gvif(~ female + age_spline + female_x_age + educ + wealth + marital + religion + position +
                 head_female + hhsize_c + divres + fortnight, "Common covariates (all three equations), as fitted")
# 2. Without the female x age interaction (interactions inflate VIFs by construction)
g2 <- run_gvif(~ female + age_spline + educ + wealth + marital + religion + position +
                 head_female + hhsize_c + divres + fortnight, "Common covariates without female x age")
# 3. BP equation: common + measurement conditions
g3 <- run_gvif(~ female + age_spline + female_x_age + educ + wealth + marital + religion + position +
                 head_female + hhsize_c + divres + fortnight + ate30 + caff30 + tob30 + exer30, "BP equation")
# 4. Glycaemic equation: common + test time
g4 <- run_gvif(~ female + age_spline + female_x_age + educ + wealth + marital + religion + position +
                 head_female + hhsize_c + divres + fortnight + test_h, "Glycaemic equation")
# 5. Key sensitivity for the adjusted sex difference: drop position in household
g5 <- run_gvif(~ female + age_spline + female_x_age + educ + wealth + marital + religion +
                 head_female + hhsize_c + divres + fortnight, "Without position in household")

cat("\n==== Sex x position in household / female head (n) ====\n")
print(table(sex = ifelse(a$female == 1, "women", "men"), position = a$position))
print(table(sex = ifelse(a$female == 1, "women", "men"), female_head = a$head_female))
cat("\n==== Fortnight x division (n): fieldwork order by region ====\n")
print(table(a$fortnight, a$division))
cat("Cramer's V, fortnight vs division x residence:", {
  tb <- table(a$fortnight, a$divres); chi <- suppressWarnings(chisq.test(tb, correct = FALSE)$statistic)
  round(sqrt(chi / (sum(tb) * (min(dim(tb)) - 1))), 3) }, "\n")
cat("\nDone. Log: output/step8_vif_output.txt\n")
sink()
