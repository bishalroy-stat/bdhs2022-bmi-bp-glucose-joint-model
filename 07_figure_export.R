## =============================================================================
## 07_figure_export.R  -  exports the small summaries that Figures 2 and S3 need from the saved fits.
## Run AFTER run_bmicov.R has finished (needs output/fit_joint_main.rds and fit_joint_bmicov.rds).
## Run time: about 10-20 minutes. Writes 4 csv files:
##   fig1_draws_main.csv     all posterior draws of the residual correlations (main model)
##   fig1_bmi_curves.csv     standardised P(hypertension), P(diabetes) across BMI, men vs women (bmicov model)
##   fig1_bmi_hist.csv       BMI distribution by sex in 0.5 kg/m2 bins (counts only)
##   fig_s_traces_main.csv   per-chain draws of 9 key parameters (supplementary trace plot)
## =============================================================================
pkgs <- c("dplyr", "posterior")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(posterior); library(cmdstanr); library(splines) })
source("00_config.R")   # sets dir_data and dir_out
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step7_figure1_export_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
cat("Script version 2026-12-22b (1,000-draw curves, all draws exported) | started", format(Sys.time()), "\n")
RUN <- "full"

## ---- B. bmicov model: rebuild its data exactly as in 05_joint_model.R ----------
MODEL <- "bmicov"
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
## ---- A. Main model: posterior draws of the correlations (X from the data rebuilt above; same columns as main) ----------------------
fm <- readRDS(file.path(dir_out, "fit_joint_main.rds"))
dv <- c("R_men[1,2]", "R_men[1,3]", "R_men[2,3]", "R_women[1,2]", "R_women[1,3]", "R_women[2,3]",
        "pc23[1]", "pc23[2]", "Omega_psu[1,2]", "Omega_psu[1,3]", "Omega_psu[2,3]")
dm <- as.data.frame(as_draws_df(fm$draws(dv)))[, dv]
# all post-warmup draws are kept, so figure numbers match the results table exactly
write.csv(round(dm, 5), file.path(dir_out, "fig1_draws_main.csv"), row.names = FALSE)
cat("Wrote fig1_draws_main.csv:", nrow(dm), "draws\n")
# Per-chain draws for the supplementary trace plots: six sex-specific correlations + three adjusted sex differences
fi <- which(colnames(X) == "female")
tv <- c(dv[1:6], sprintf("bx[%d,%d]", fi, 1:3))
tr <- as_draws_df(fm$draws(tv))
tr <- data.frame(chain = tr$.chain, iteration = tr$.iteration, as.data.frame(tr)[, tv], check.names = FALSE)
names(tr)[names(tr) %in% sprintf("bx[%d,%d]", fi, 1:3)] <- c("female_BMI", "female_BP", "female_glyc")
write.csv(round(tr, 5), file.path(dir_out, "fig_s_traces_main.csv"), row.names = FALSE)
cat("Wrote fig_s_traces_main.csv:", nrow(tr), "draws from", length(unique(tr$chain)), "chains\n")
print(summarise_draws(fm$draws(tv), "rhat", "ess_bulk", "ess_tail"), n = 20)
rm(fm); invisible(gc())



fb <- readRDS(file.path(dir_out, "fit_joint_bmicov.rds"))
stopifnot(length(grep("^bx\\[", fb$metadata()$variables)) == sdat$K * 3)
K <- sdat$K; J <- sdat$J; N <- sdat$N
dr <- as_draws_matrix(fb$draws(c("bx", "gb", "gg", "c2", "c3a", "gap3", "tau", "Lpsu", "zpsu")))
set.seed(7); ids <- sample(nrow(dr), 1000)   # 1,000 draws for publication-quality bands (~7 min)
# BMI grid and the centred spline columns that replace the observed BMI columns of Xb / Xg
grid <- seq(16, 34, by = 0.5)
zg <- (log(grid) - tc$lbmi_mean) / tc$lbmi_sd
Bg <- predict(bmi_basis, zg)
mB <- colMeans(Bm); mF <- colMeans(Fb)
kb <- ncol(Xb) - 6; kg <- ncol(Xg) - 6
Xb0 <- sdat$Xb; Xg0 <- sdat$Xg
# Standardised (counterfactual) curves: every adult in the pooled sample is predicted once as a man and once
# as a woman, with BMI set to each grid value and all other covariates (age, education, wealth, position in
# household, fortnight, ...) and PSU effects held at their observed values. The sex columns that change are
# female, fage1-4 (female x centred age splines) and the female x BMI spline columns, with the same centring
# as in the model, so the gap between the curves is the adjusted sex difference, not a difference in the
# covariate mix of men and women.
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
res <- list()
t0 <- Sys.time()
for (d in seq_along(ids)) {
  v <- setNames(as.numeric(dr[ids[d], ]), colnames(dr))
  B <- matrix(v[sprintf("bx[%d,%d]", rep(1:K, 3), rep(1:3, each = K))], K, 3)
  Lp <- matrix(v[sprintf("Lpsu[%d,%d]", rep(1:3, 3), rep(1:3, each = 3))], 3, 3)
  u <- t(diag(v[c("tau[1]", "tau[2]", "tau[3]")]) %*% Lp %*% matrix(v[sprintf("zpsu[%d,%d]", rep(1:3, J), rep(1:J, each = 3))], 3, J))
  gb <- v[sprintf("gb[%d]", seq_len(sdat$Kb))]; gg <- v[sprintf("gg[%d]", seq_len(sdat$Kg))]
  c3hi <- v["c3a"] + v[sprintf("gap3[%d]", sdat$fn)]
  o <- list()
  for (f in 0:1) {
    # linear predictor without the BMI columns, everyone set to sex f
    m2 <- as.vector(Xcf[[f + 1]] %*% B[, 2] + sdat$Xb[, 1:kb, drop = FALSE] %*% gb[1:kb]) + u[sdat$psu, 2]
    m3 <- as.vector(Xcf[[f + 1]] %*% B[, 3] + sdat$Xg[, 1:kg, drop = FALSE] %*% gg[1:kg]) + u[sdat$psu, 3]
    for (k in seq_along(grid)) {
      bc <- Bg[k, ] - mB                       # centred BMI spline columns
      fc <- f * (Bg[k, ] - mB) - mF            # centred female x BMI spline columns
      ph <- pnorm(m2 + sum(bc * gb[kb + 1:3]) + sum(fc * gb[kb + 4:6]) - v["c2[2]"])
      pd <- pnorm(m3 + sum(bc * gg[kg + 1:3]) + sum(fc * gg[kg + 4:6]) - c3hi)
      o[[paste(f, k)]] <- c(f = f, k = k, htn = mean(ph), dm = mean(pd))
    }
  }
  o <- do.call(rbind, o)
  res[[d]] <- data.frame(draw = d, bmi = grid,
    htn_men = o[o[, "f"] == 0, "htn"], htn_women = o[o[, "f"] == 1, "htn"],
    dm_men = o[o[, "f"] == 0, "dm"], dm_women = o[o[, "f"] == 1, "dm"])
  if (d %% 100 == 0) cat(sprintf("  %d of %d draws (%.1f min)\n", d, length(ids), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
rs <- bind_rows(res)
qs <- function(x) c(med = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)))
rs <- rs %>% mutate(htn_diff = htn_women - htn_men, dm_diff = dm_women - dm_men)
out <- bind_rows(lapply(c("htn_men", "htn_women", "dm_men", "dm_women", "htn_diff", "dm_diff"), function(o) {
  s <- rs %>% group_by(bmi) %>% summarise(med = median(.data[[o]]), lo = quantile(.data[[o]], .025),
                                          hi = quantile(.data[[o]], .975), .groups = "drop")
  data.frame(outcome = sub("_.*", "", o), sex = sub(".*_", "", o), s)
}))
write.csv(out, file.path(dir_out, "fig1_bmi_curves.csv"), row.names = FALSE)
cat("Wrote fig1_bmi_curves.csv\n"); print(out %>% filter(bmi %in% c(18, 23, 27.5, 32)), digits = 3)

## ---- C. BMI distribution by sex (counts in 0.5 kg/m2 bins) ---------------------
br <- seq(10, 60, by = 0.5)
h <- bind_rows(lapply(c(0, 1), function(f) data.frame(sex = ifelse(f == 1, "women", "men"),
  bmi_lo = head(br, -1), n = as.vector(table(cut(a$bmi[a$female == f], br, right = FALSE))))))
write.csv(h, file.path(dir_out, "fig1_bmi_hist.csv"), row.names = FALSE)
cat("Wrote fig1_bmi_hist.csv\nDone. Files: fig1_draws_main.csv, fig1_bmi_curves.csv, fig1_bmi_hist.csv, fig_s_traces_main.csv and this log\n")
sink()
