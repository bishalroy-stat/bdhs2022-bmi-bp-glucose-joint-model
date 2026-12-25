## =============================================================================
## 09_standardised_prevalence.R  -  covariate-standardised prevalence by sex from the MAIN joint model.
## Run after run_main.R (needs output/fit_joint_main.rds). Run time: about 5-15 minutes.
## Every adult in the pooled sample is predicted once as a man and once as a woman, with all other covariates
## (age, education, wealth, fortnight, ...) and PSU effects at their observed values; the sex columns that change
## are female and fage1-4 (female x centred age splines), as in Figure 2c. Averaging over adults gives the
## standardised prevalence for men and women, and their difference (women minus men), with 95% CrIs.
## Outcomes: hypertension (BP status = 2), diabetes (glycaemic status = 2) and BMI >= 23 kg/m2.
## Output: step9_standardised_prevalence_output.txt and standardised_prevalence_main.csv.
## =============================================================================
pkgs <- c("dplyr", "posterior")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(posterior); library(cmdstanr); library(splines) })
source("00_config.R")   # sets dir_data and dir_out
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step9_standardised_prevalence_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
cat("Script version 2026-12-22a | started", format(Sys.time()), "\n")
RUN <- "full"

## ---- 1. Rebuild the main model data exactly as in 05_joint_model.R ----------
MODEL <- "main"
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
## ---- 2. Posterior draws of the main model ----------------------------------------
stopifnot(vs$bmicov == 0, vs$weighted == 0, is.null(vs$subset))
fm <- readRDS(file.path(dir_out, "fit_joint_main.rds"))
K <- sdat$K; J <- sdat$J; N <- sdat$N
stopifnot(length(grep("^bx\\[", fm$metadata()$variables)) == K * 3)
dr <- as_draws_matrix(fm$draws(c("a1", "bx", "gb", "gg", "c2", "c3a", "gap3", "sigma1", "tau", "Lpsu", "zpsu")))
cat("Draws used:", nrow(dr), "(all post-warmup draws)\n")

## ---- 3. Counterfactual design matrices: everyone as a man (f = 0) and as a woman (f = 1) --------
mX <- colMeans(X); cf <- which(colnames(X) == "female"); cfa <- match(paste0("fage", 1:4), colnames(X))
stopifnot(length(cf) == 1, !anyNA(cfa))
agec <- sapply(1:4, function(k) a[[paste0("age_ns", k)]] - mean(a[[paste0("age_ns", k)]]))
Xcf <- lapply(0:1, function(f) {
  M <- sdat$X
  M[, cf] <- f - mX[cf]
  for (k in 1:4) M[, cfa[k]] <- f * agec[, k] - mX[cfa[k]]
  M
})
# check: setting each adult's own sex reproduces the model's design matrix exactly
Mo <- sdat$X; Mo[, cf] <- a$female - mX[cf]; for (k in 1:4) Mo[, cfa[k]] <- a$female * agec[, k] - mX[cfa[k]]
stopifnot(max(abs(Mo - sdat$X)) < 1e-8); rm(Mo)
Kb <- sdat$Kb; Kg <- sdat$Kg

## ---- 4. Standardised prevalence for each draw -------------------------------------------------
# Latent probit variances are 1, so P(hypertension) = Phi(mu2 - c2[2]) and P(diabetes) = Phi(mu3 - c3a - gap3[fortnight]).
# BMI >= 23: P(z_lbmi > z_ow) = 1 - Phi((z_ow - mu1) / sigma1[sex]), with the residual SD of the counterfactual sex.
res <- matrix(NA_real_, nrow(dr), 6, dimnames = list(NULL, c("htn_men", "htn_women", "dm_men", "dm_women", "ow_men", "ow_women")))
t0 <- Sys.time()
for (d in seq_len(nrow(dr))) {
  v <- setNames(as.numeric(dr[d, ]), colnames(dr))
  B <- matrix(v[sprintf("bx[%d,%d]", rep(1:K, 3), rep(1:3, each = K))], K, 3)
  Lp <- matrix(v[sprintf("Lpsu[%d,%d]", rep(1:3, 3), rep(1:3, each = 3))], 3, 3)
  u <- t(diag(v[c("tau[1]", "tau[2]", "tau[3]")]) %*% Lp %*% matrix(v[sprintf("zpsu[%d,%d]", rep(1:3, J), rep(1:J, each = 3))], 3, J))
  e2 <- if (Kb > 0) as.vector(sdat$Xb %*% v[sprintf("gb[%d]", seq_len(Kb))]) else 0
  e3 <- if (Kg > 0) as.vector(sdat$Xg %*% v[sprintf("gg[%d]", seq_len(Kg))]) else 0
  c3hi <- v["c3a"] + v[sprintf("gap3[%d]", sdat$fn)]
  for (f in 0:1) {
    L <- Xcf[[f + 1]] %*% B
    m1 <- v["a1"] + L[, 1] + u[sdat$psu, 1]
    m2 <- L[, 2] + e2 + u[sdat$psu, 2]
    m3 <- L[, 3] + e3 + u[sdat$psu, 3]
    s <- if (f == 0) "men" else "women"
    res[d, paste0("htn_", s)] <- mean(pnorm(m2 - v["c2[2]"]))
    res[d, paste0("dm_", s)]  <- mean(pnorm(m3 - c3hi))
    res[d, paste0("ow_", s)]  <- mean(1 - pnorm((sdat$z_ow - m1) / v[sprintf("sigma1[%d]", f + 1)]))
  }
  if (d %% 500 == 0) cat(sprintf("  %d of %d draws (%.1f min)\n", d, nrow(dr), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
res <- 100 * res
fi <- sprintf("bx[%d,1]", cf)
cat("\nPr(women > men), adjusted BMI difference (latent scale):", format(mean(dr[, fi] > 0), nsmall = 3), "\n")

## ---- 5. Summary ----------------------------------------------------------------------------
f3 <- function(x) sprintf("%.1f (%.1f, %.1f)", median(x), quantile(x, .025), quantile(x, .975))
lab <- c(htn = "Hypertension", dm = "Diabetes", ow = "BMI >= 23 kg/m2")
out <- bind_rows(lapply(names(lab), function(k) {
  m <- res[, paste0(k, "_men")]; w <- res[, paste0(k, "_women")]; dd <- w - m
  data.frame(outcome = lab[[k]], men = f3(m), women = f3(w), diff_women_minus_men = f3(dd),
             pr_women_gt_men = sprintf("%.3f", mean(dd > 0)))
}))
cat("\nCovariate-standardised prevalence (%), median (95% CrI), main joint model:\n")
print(out, row.names = FALSE, right = FALSE)
write.csv(out, file.path(dir_out, "standardised_prevalence_main.csv"), row.names = FALSE)
cat("\nWrote standardised_prevalence_main.csv\nDone", format(Sys.time()), "\n")
sink()
