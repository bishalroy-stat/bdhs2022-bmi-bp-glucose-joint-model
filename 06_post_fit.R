## =============================================================================
## 06_post_fit.R  -  after a FULL run of 05_joint_model.R for one MODEL:
##   (1) PSIS-LOO (pointwise log-likelihood computed in R from 1,000 thinned draws),
##       compared with every other model that already has a loo file;
##   (2) targeted posterior predictive diagnostics: observed vs predicted
##       co-occurrence (HTN & diabetes; BMI>=23 & diabetes) by sex x age group,
##       treatment status and fieldwork period, to locate the misfit flagged in
##       the main PPC.
## Needs: output/fit_joint_<MODEL>.rds (from 05).
## Run time: about 15-30 minutes. Output: output/step6_postfit_<MODEL>_output.txt
## =============================================================================

if (!exists("MODEL")) MODEL <- "main"    # set by the wrapper scripts
RUN   <- "full"

pkgs <- c("dplyr", "posterior", "loo", "pbivnorm")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(posterior); library(cmdstanr); library(splines)
  library(loo); library(pbivnorm) })

source("00_config.R")   # sets dir_data and dir_out
log_name <- sprintf("step6_postfit_%s_output.txt", MODEL)
while (sink.number() > 0) sink()
sink(file.path(dir_out, log_name), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
options(width = 200)
cat("Script version 2026-12-23a: fortnight-specific glycaemic cut-points; LOO thinned to about 1,000 draws\n")
cat("Post-fit checks for model:", MODEL, "| started", format(Sys.time()), "\n")

## ---- 0. Rebuild the model data exactly as in 05_joint_model.R ------------------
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
                    weighted = 1, alpha = 0.5),
  # Glucose sensitivity: glycaemic status from the mg/dl reading (sb267/sb367 divided by 18 = glyc3_alt, built in
  # 03_final_data_table1.R) instead of the official mmol/L value (sb267g/sb367g, which is the mg/dl value x 1.11).
  # Same WHO cut-offs (IFG 6.1-6.9, diabetes >=7.0 mmol/L) and the same medication rule; everything else = main.
  glu_mgdl   = list(indep = 0, use_spec = 0, date = 1, prior_b = 1,   prior_tau = 1,   lkj_eta = 2, glu_alt = 1))
vs <- variants[[MODEL]]
if (is.null(vs$bmicov))   vs$bmicov   <- 0
if (is.null(vs$weighted)) vs$weighted <- 0
if (is.null(vs$glu_alt))  vs$glu_alt  <- 0

## ---- 1. Data ------------------------------------------------------------------
f_in <- file.path(dir_out, "analysis_data_step5.rds")
if (!file.exists(f_in)) stop("analysis_data_step5.rds not found: run 05a_measurement_qc.R first.")
a  <- readRDS(f_in)
tc <- readRDS(file.path(dir_out, "transform_constants.rds"))
if (vs$glu_alt == 1) {
  if (!"glyc3_alt" %in% names(a)) stop("glyc3_alt not in analysis_data_step5.rds: rerun 03_final_data_table1.R and 05a_measurement_qc.R.")
  n_na <- sum(is.na(a$glyc3_alt))
  cat("\nGlucose sensitivity (glu_mgdl): glycaemic status from the mg/dl reading / 18.\n")
  cat("Cross-table, rows = main definition (mmol/L), columns = mg/dl definition (0 normal, 1 IFG, 2 diabetes):\n")
  print(table(main = a$glyc3, mgdl = a$glyc3_alt, useNA = "ifany"))
  if (n_na > 0.01 * nrow(a)) stop(n_na, " adults have no mg/dl-based status (>1%): check sb267/sb367.")
  if (n_na > 0) cat(n_na, "adults have no mg/dl-based status; they keep the main status so the sample is unchanged.\n")
  a$glyc3 <- ifelse(is.na(a$glyc3_alt), a$glyc3, a$glyc3_alt)
}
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
if (vs$glu_alt == 1) {   # fortnight-specific cut-point spacing (gap3) needs adults in every category in every fortnight
  ft <- table(fortnight = a$fortnight, glyc = factor(a$glyc3, 0:2, c("normal", "IFG", "diabetes")))
  cat("\nAdults by fortnight and glycaemic status (mg/dl definition):\n"); print(ft)
  cat("Smallest cell:", min(ft), "| diabetes % by fortnight:", round(100 * prop.table(ft, 1)[, 3], 1), "\n")
  if (min(ft) < 10) stop("A fortnight has fewer than 10 adults in one glycaemic category: gap3 would be weakly identified.")
  if (min(ft) < 30) cat("WARNING: a fortnight has fewer than 30 adults in one category; its gap3 leans on the prior.\n")
}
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

fit <- readRDS(file.path(dir_out, paste0("fit_joint_", MODEL, ".rds")))
stopifnot(length(grep("^bx\\[", fit$metadata()$variables)) == sdat$K * 3)

## ---- Linear predictors and correlations for one posterior draw (mirrors the Stan model) ----
K <- sdat$K; J <- sdat$J; S <- sdat$S; sx <- sdat$sex
nm_bx <- sprintf("bx[%d,%d]", rep(1:K, 3), rep(1:3, each = K))
nm_z  <- sprintf("zpsu[%d,%d]", rep(1:3, J), rep(1:J, each = 3))
nm_L  <- sprintf("Lpsu[%d,%d]", rep(1:3, 3), rep(1:3, each = 3))
nm_zs <- sprintf("zspec[%d,%d]", rep(1:2, S), rep(1:S, each = 2))
nm_gb <- sprintf("gb[%d]", seq_len(sdat$Kb))
nm_gg <- sprintf("gg[%d]", seq_len(sdat$Kg))
dm <- fit$draws(c("a1", "bx", "gb", "gg", "c2", "c3a", "gap3", "sigma1", "tau", "Lpsu", "zpsu", "tau_s", "zspec",
                  "R_men", "R_women"), format = "draws_matrix")
nch <- fit$num_chains(); chain_of_row <- rep(seq_len(nch), each = nrow(dm) / nch)
lin <- function(v) {
  B <- matrix(v[nm_bx], K, 3)
  Lp <- if (vs$indep == 1) diag(3) else matrix(v[nm_L], 3, 3)
  u <- t(diag(v[c("tau[1]", "tau[2]", "tau[3]")]) %*% Lp %*% matrix(v[nm_z], 3, J))
  mu1 <- as.vector(v["a1"] + sdat$X %*% B[, 1]) + u[sdat$psu, 1]
  mu2 <- as.vector(sdat$X %*% B[, 2] + sdat$Xb %*% v[nm_gb]) + u[sdat$psu, 2]
  mu3 <- as.vector(sdat$X %*% B[, 3] + sdat$Xg %*% v[nm_gg]) + u[sdat$psu, 3]
  if (vs$use_spec == 1) {
    w <- t(diag(v[c("tau_s[1]", "tau_s[2]")]) %*% matrix(v[nm_zs], 2, S))
    mu2 <- mu2 + w[sdat$spec, 1]; mu3 <- mu3 + w[sdat$spec, 2]
  }
  cr <- function(i, j) if (vs$indep == 1 || (vs$bmicov == 1 && i == 1)) rep(0, sdat$N) else
    ifelse(sx == 1, v[sprintf("R_men[%d,%d]", i, j)], v[sprintf("R_women[%d,%d]", i, j)])
  c3lo <- rep(v["c3a"], sdat$N); c3hi <- v["c3a"] + v[sprintf("gap3[%d]", sdat$fn)]   # per-adult cut-points
  list(mu1 = mu1, mu2 = mu2, mu3 = mu3, sg = v[c("sigma1[1]", "sigma1[2]")][sx], c3lo = c3lo, c3hi = c3hi,
       r12 = cr(1, 2), r13 = cr(1, 3), r23 = cr(2, 3))
}
Phi2 <- function(h, k, r) pbivnorm(h, k, r)
## log P(BP cell, glyc cell | BMI): same reflection scheme as the Stan function cell_logp
cell_logp <- function(k2, k3, m2, m3, s2, s3, r, c2, c3lo, c3hi) {
  mid2 <- k2 == 2; mid3 <- k3 == 2
  hi2 <- ifelse(k2 == 1, (c2[1] - m2) / s2, ifelse(k2 == 3, (m2 - c2[2]) / s2, (c2[2] - m2) / s2))
  hi3 <- ifelse(k3 == 1, (c3lo - m3) / s3, ifelse(k3 == 3, (m3 - c3hi) / s3, (c3hi - m3) / s3))
  lo2 <- ifelse(mid2, (c2[1] - m2) / s2, hi2); lo3 <- ifelse(mid3, (c3lo - m3) / s3, hi3)
  rr <- ifelse(k2 == 3, -1, 1) * ifelse(k3 == 3, -1, 1) * r
  p <- Phi2(hi2, hi3, rr)
  if (any(mid2)) p[mid2] <- p[mid2] - Phi2(lo2[mid2], hi3[mid2], rr[mid2])
  if (any(mid3)) p[mid3] <- p[mid3] - Phi2(hi2[mid3], lo3[mid3], rr[mid3])
  b <- mid2 & mid3
  if (any(b)) p[b] <- p[b] + Phi2(lo2[b], lo3[b], rr[b])
  log(pmax(p, 1e-300))
}

## ---- 1. PSIS-LOO (log-likelihood computed in R from about 1,000 thinned draws) -----------
cat("\n==== 1. PSIS-LOO ====\n")
t0 <- Sys.time()
keep <- seq(1, nrow(dm), by = max(1, floor(nrow(dm) / 1000)))   # about 1,000 draws (by = 4 for the usual 4,000)
ll <- matrix(NA_real_, length(keep), sdat$N)
for (d in seq_along(keep)) {
  v <- setNames(as.numeric(dm[keep[d], ]), colnames(dm)); L <- lin(v)
  e <- (sdat$y1 - L$mu1) / L$sg
  s2 <- sqrt(1 - L$r12^2); s3 <- sqrt(1 - L$r13^2); rp <- (L$r23 - L$r12 * L$r13) / (s2 * s3)
  ll[d, ] <- dnorm(sdat$y1, L$mu1, L$sg, log = TRUE) +
    cell_logp(sdat$y2, sdat$y3, L$mu2 + L$r12 * e, L$mu3 + L$r13 * e, s2, s3, rp,
              v[c("c2[1]", "c2[2]")], L$c3lo, L$c3hi)
}
lo <- loo(ll, r_eff = relative_eff(exp(ll), chain_id = chain_of_row[keep]), cores = 4)
print(lo)
saveRDS(lo, file.path(dir_out, paste0("loo_", MODEL, ".rds")))
cat(sprintf("(LOO took %.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
lf <- list.files(dir_out, pattern = "^loo_.*\\.rds$", full.names = TRUE)
if (length(lf) > 1) {
  los <- lapply(lf, readRDS); names(los) <- sub("^loo_(.*)\\.rds$", "\\1", basename(lf))
  los <- los[!names(los) %in% c("weighted", "glu_mgdl")]   # weighted pseudo-posterior / other glycaemic outcome: not comparable by LOO
  same <- los[sapply(los, function(x) nrow(x$pointwise)) == sdat$N]   # only models fitted to the same adults
  if (length(same) > 1) { cat("\nLOO comparison (same sample, elpd_diff relative to best):\n"); print(loo_compare(same)) }
}
rm(ll); invisible(gc())

## ---- 2. Targeted posterior predictive diagnostics ---------------------------------
cat("\n==== 2. Co-occurrence: observed vs predicted by subgroup ====\n")
set.seed(2022); ids <- sample(nrow(dm), 400)
y1 <- sdat$y1; ow <- y1 >= sdat$z_ow
obs <- list(htn_dm = sdat$y2 == 3 & sdat$y3 == 3, ow_dm = ow & sdat$y3 == 3, htn = sdat$y2 == 3, dm = sdat$y3 == 3)
P <- lapply(obs, function(z) matrix(NA_real_, sdat$N, length(ids)))
for (d in seq_along(ids)) {
  v <- setNames(as.numeric(dm[ids[d], ]), colnames(dm)); L <- lin(v)
  e <- (y1 - L$mu1) / L$sg; s2 <- sqrt(1 - L$r12^2); s3 <- sqrt(1 - L$r13^2)
  rp <- (L$r23 - L$r12 * L$r13) / (s2 * s3)
  h2 <- (L$mu2 + L$r12 * e - v["c2[2]"]) / s2; h3 <- (L$mu3 + L$r13 * e - L$c3hi) / s3
  P$htn_dm[, d] <- Phi2(h2, h3, rp)                                   # P(HTN & DM | observed BMI)
  P$htn[, d] <- pnorm(h2); P$dm[, d] <- pnorm(h3)                     # marginals given BMI
  P$ow_dm[, d] <- Phi2((L$mu1 - sdat$z_ow) / L$sg, L$mu3 - L$c3hi, L$r13)   # P(BMI>=23 & DM), jointly
}
grp <- list(
  age = cut(a$age, c(17, 39, 59, 120), labels = c("18-39", "40-59", "60+")),
  treated = factor(ifelse(a$bp_med | a$dm_med, "on BP/DM medication", "no medication")),
  period = factor(ifelse(a$tdays >= 126, "from 31 Oct", "before 31 Oct")),
  fortnight = factor(format(as.Date("2022-06-27") + 14 * as.integer(as.character(a$fortnight)), "%d %b")),
  all = factor(rep("all", nrow(a))))
set.seed(1)
rows <- list()
for (g in names(grp)) for (s in 1:2) for (lv in levels(grp[[g]])) {
  idx <- which(sx == s & grp[[g]] == lv)
  if (length(idx) < 30) next
  for (o in names(obs)) {
    ob <- mean(obs[[o]][idx])
    pm <- colMeans(P[[o]][idx, , drop = FALSE])
    rp_ <- apply(P[[o]][idx, , drop = FALSE], 2, function(p) mean(rbinom(length(p), 1, p)))
    rows[[length(rows) + 1]] <- data.frame(sex = c("men", "women")[s], grouping = g, level = lv, n = length(idx),
      outcome = o, observed = round(ob, 3), predicted = round(median(pm), 3),
      pred_95 = sprintf("%.3f-%.3f", quantile(rp_, .025), quantile(rp_, .975)),
      obs_over_pred = round(ob / median(pm), 2), ppp = round(mean(rp_ >= ob), 3))
  }
}
tab <- bind_rows(rows)
for (o in names(obs)) { cat("\n--", o, "--\n"); print(tab %>% filter(outcome == o) %>% select(-outcome), row.names = FALSE) }
cat("\nNotes: htn_dm, htn and dm are predicted given each adult's observed BMI; ow_dm is predicted jointly.\n",
    "The 'treated' split conditions on part of the outcome definition (medication), so misfit there is expected;\n",
    "it shows where the extra co-occurrence comes from, not a coding error.\n",
    "ppp < 0.025 or > 0.975 flags misfit in that subgroup.\n")
write.csv(tab, file.path(dir_out, paste0("ppc_subgroups_", MODEL, ".csv")), row.names = FALSE)
cat("\nFinished", format(Sys.time()), "\nDone. Log: output/", log_name, "\n", sep = "")
sink()
