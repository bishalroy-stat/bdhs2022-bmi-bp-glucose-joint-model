## =============================================================================
## 05_joint_model.R  -  Bayesian multilevel joint model (custom Stan, cmdstanr)
##
## Outcomes: standardised log-BMI (Gaussian), BP status and glycaemic status
## (3-level ordinal probit). Sex-specific individual residual correlation
## matrices, PSU random effects with a 3x3 correlation matrix; all equations
## adjusted for fieldwork-fortnight fixed effects (glucose test date).
##
## Needs: output/analysis_data_step5.rds (made by 05a_measurement_qc.R)
##
## HOW TO RUN
##   Step A: RUN <- "pilot"  (random 100 PSUs, short chains; ~15-30 min)
##           -> log: output/step5_pilot_main_output.txt
##              (checks the code works and projects the full run time)
##   Step B: RUN <- "full"   (all 13,126 adults; likely several hours, run overnight)
##           -> log: output/step5_full_main_output.txt
## =============================================================================

if (!exists("RUN"))   RUN   <- "full"    # "pilot" or "full" (run wrappers set this)
if (!exists("MODEL")) MODEL <- "main"    # "main" (primary). Step 6: "indep", "nodate", "prior_wide", "untreated", "late",
                                         # "bmicov", "weighted" (also "spec")

pkgs <- c("dplyr", "posterior")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(posterior); library(cmdstanr); library(splines) })

source("00_config.R")   # sets dir_data and dir_out
dir.create(dir_out, showWarnings = FALSE)
log_name <- sprintf("step5_%s_%s_output.txt", RUN, MODEL)
while (sink.number() > 0) sink()
sink(file.path(dir_out, log_name), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
options(width = 200)
cat("Script version 2026-12-23a: fortnight-specific glycaemic cut-points; adds bmicov, weighted and glu_mgdl variants; optional ITER\n")
cat("Run:", RUN, "| model:", MODEL, "| started", format(Sys.time()), "\n")

# Decision after 05a (2026-12-20): specialist/team variance ~0, but a strong fieldwork-date
# trend in glucose (DM 34% in late July -> 9% in November, BMI flat). Main model therefore
# adjusts all three equations for fieldwork-fortnight fixed effects (measurement-time term)
# and drops the specialist random effect.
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
cat(sprintf("N = %d (men %d, women %d) | PSUs %d | specialists %d | K = %d common + %d BP + %d glyc covariates\n",
            sdat$N, sum(sdat$sex == 1), sum(sdat$sex == 2), sdat$J, sdat$S, sdat$K, sdat$Kb, sdat$Kg))
cat("Logical cores:", ncore, "| threads per chain:", thr, "\n")
if (vs$weighted == 1) {
  stopifnot(all(tapply(a$wt, a$psu, function(z) length(unique(z))) == 1))   # hv005 constant within PSU
  cat(sprintf("Weighted pseudo-posterior: alpha = %.2f | unit weights range %.2f-%.2f (Kish deff %.2f) | PSU weights %.2f-%.2f\n",
              vs$alpha, min(sdat$w_obs), max(sdat$w_obs), 1 + var(sdat$w_obs), min(sdat$w_psu), max(sdat$w_psu)))
}
if (vs$bmicov == 1) cat("BMI-as-covariate model: BMI spline (df 3) x sex in the BP and glycaemic equations\n")

## ---- 2. Stan model --------------------------------------------------------------
stan_code <- r"---(
// Trivariate multilevel joint model: standardised log-BMI (Gaussian),
// BP status and glycaemic status (3-level ordinal probit).
// Latent (BMI, BP*, GLYC*) ~ MVN(mu, Sigma_sex), probit latent variances = 1.
// Sex-specific individual-level correlation matrices; PSU random effects
// with an unstructured 3x3 correlation; crossed biomarker-specialist random
// effects on the BP and glycaemic equations (measurement process).
// Likelihood: f(BMI) * P(BP cell, GLYC cell | BMI), the bivariate normal
// rectangle computed with Owen's T. Fieldwork fortnight enters the location of all
// equations (fixed effects) and the spacing of the two glycaemic cut-points.
functions {
  real Phi2(real h, real k, real r) {
    real hh = abs(h) < 1e-8 ? 1e-8 : h;
    real kk = abs(k) < 1e-8 ? 1e-8 : k;
    real s = sqrt(1 - square(r));
    real bb = (hh * kk < 0) ? 0.5 : 0.0;
    return 0.5 * (Phi(hh) + Phi(kk)) - owens_t(hh, (kk - r * hh) / (hh * s))
           - owens_t(kk, (hh - r * kk) / (kk * s)) - bb;
  }
  // log P(Y2 in category k2, Y3 in category k3); Y ~ BVN((m2, m3), (s2, s3), r)
  real cell_logp(int k2, int k3, real m2, real m3, real s2, real s3, real r,
               vector c2, vector c3, int indep) {
    real lo2 = 0; real hi2 = 0; real lo3 = 0; real hi3 = 0;
    real g2 = 1; real g3 = 1; int mid2 = 0; int mid3 = 0;
    real p;
    if (k2 == 1) hi2 = (c2[1] - m2) / s2;
    else if (k2 == 3) { hi2 = (m2 - c2[2]) / s2; g2 = -1; }
    else { lo2 = (c2[1] - m2) / s2; hi2 = (c2[2] - m2) / s2; mid2 = 1; }
    if (k3 == 1) hi3 = (c3[1] - m3) / s3;
    else if (k3 == 3) { hi3 = (m3 - c3[2]) / s3; g3 = -1; }
    else { lo3 = (c3[1] - m3) / s3; hi3 = (c3[2] - m3) / s3; mid3 = 1; }
    if (indep == 1) {
      real p2 = mid2 ? Phi(hi2) - Phi(lo2) : Phi(hi2);
      real p3 = mid3 ? Phi(hi3) - Phi(lo3) : Phi(hi3);
      return log(fmax(p2, 1e-300)) + log(fmax(p3, 1e-300));
    }
    real rr = g2 * g3 * r;
    if (mid2 == 0 && mid3 == 0) p = Phi2(hi2, hi3, rr);
    else if (mid2 == 1 && mid3 == 0) p = Phi2(hi2, hi3, rr) - Phi2(lo2, hi3, rr);
    else if (mid2 == 0 && mid3 == 1) p = Phi2(hi2, hi3, rr) - Phi2(hi2, lo3, rr);
    else p = Phi2(hi2, hi3, rr) - Phi2(lo2, hi3, rr) - Phi2(hi2, lo3, rr) + Phi2(lo2, lo3, rr);
    return log(fmax(p, 1e-300));
  }
  // [r12, r13, s2, s3, partial r23|1] from a correlation Cholesky factor
  vector corr_terms(matrix L, int indep, int bmicov) {
    vector[5] o;
    if (indep == 1) return [0, 0, 1, 1, 0]';
    matrix[3, 3] R = multiply_lower_tri_self_transpose(L);
    if (bmicov == 1) return [0, 0, 1, 1, R[2, 3]]';   // BMI is a covariate: only BP-glyc correlation used
    o[1] = R[1, 2]; o[2] = R[1, 3];
    o[3] = sqrt(1 - square(R[1, 2])); o[4] = sqrt(1 - square(R[1, 3]));
    o[5] = (R[2, 3] - R[1, 2] * R[1, 3]) / (o[3] * o[4]);
    return o;
  }
  real partial_sum(array[] int slice, int start, int end, vector y1, array[] int y2, array[] int y3,
                   vector mu1, vector mu2, vector mu3, array[] int sex, vector sigma1,
                   matrix ct, vector c2, real c3a, vector gap3, array[] int fn, int indep, vector w) {
    real lp = 0;
    for (n in start:end) {
      int g = sex[n];
      real e = (y1[n] - mu1[n]) / sigma1[g];
      vector[2] c3n = [c3a, c3a + gap3[fn[n]]]';
      lp += w[n] * cell_logp(y2[n], y3[n], mu2[n] + ct[1, g] * e, mu3[n] + ct[2, g] * e,
                    ct[3, g], ct[4, g], ct[5, g], c2, c3n, indep);
    }
    return lp;
  }
  vector stats_from_acc(row_vector a) {
    vector[13] s;
    real n = a[1];
    real m1 = a[2] / n; real m2 = a[4] / n; real m3 = a[6] / n;
    real v1 = a[3] / n - square(m1); real v2 = a[5] / n - square(m2); real v3 = a[7] / n - square(m3);
    s[1] = m1; s[2] = sqrt(v1);
    s[3] = a[11] / n; s[4] = a[12] / n; s[5] = a[13] / n; s[6] = a[14] / n; s[7] = a[15] / n;
    s[8] = a[16] / n; s[9] = a[17] / n; s[10] = a[18] / n;
    s[11] = (a[8] / n - m2 * m3) / sqrt(v2 * v3);
    s[12] = (a[9] / n - m1 * m2) / sqrt(v1 * v2);
    s[13] = (a[10] / n - m1 * m3) / sqrt(v1 * v3);
    return s;
  }
}
data {
  int<lower=1> N; int<lower=1> J; int<lower=1> S;
  int<lower=1> K; int<lower=0> Kb; int<lower=0> Kg;
  matrix[N, K] X; matrix[N, Kb] Xb; matrix[N, Kg] Xg;   // all columns centred
  vector[N] y1;
  array[N] int<lower=1, upper=3> y2;
  array[N] int<lower=1, upper=3> y3;
  array[N] int<lower=1, upper=2> sex;                  // 1 = men, 2 = women
  array[N] int<lower=1, upper=J> psu;
  array[N] int<lower=1, upper=S> spec;
  int<lower=1> G;                                      // fieldwork fortnights (1 = no date term)
  array[N] int<lower=1, upper=G> fn;
  int<lower=0, upper=1> indep;       // 1 = no residual correlation anywhere (separate-models benchmark)
  int<lower=0, upper=1> use_spec;    // 1 = specialist random effects on BP and glycaemic equations
  int<lower=0, upper=1> compute_ll;  // 1 = pointwise log-likelihood for LOO
  real<lower=0> prior_b; real<lower=0> prior_tau; real<lower=0> lkj_eta;
  int<lower=0, upper=1> bmicov;      // 1 = BMI is a covariate (BMI residual not linked to BP / glycaemic)
  vector<lower=0>[N] w_obs;          // pseudo-likelihood weights of adults (all 1 = unweighted)
  vector<lower=0>[J] w_psu;          // weights of the PSU random-effect priors (all 1 = unweighted)
  real z_ow;                         // BMI 23 kg/m2 on the standardised log-BMI scale
  int<lower=1> grainsize;
}
transformed data {
  matrix[N, K] Q = qr_thin_Q(X) * sqrt(N - 1.0);
  matrix[K, K] Rq_inv = inverse(qr_thin_R(X) / sqrt(N - 1.0));
  array[N] int ii = linspaced_int_array(N, 1, N);
  matrix[3, 3] I3 = identity_matrix(3);
}
parameters {
  real a1;
  matrix[K, 3] thx;                  // QR-scale coefficients (BMI, BP, GLYC)
  vector[Kb] gb; vector[Kg] gg;
  ordered[2] c2;
  real c3a; vector<lower=0>[G] gap3;  // glycaemic cut-points: IFG threshold c3a; diabetes threshold
                                      // c3a + gap3[fortnight] (drift changed IFG far more than diabetes)
  vector<lower=0>[2] sigma1;         // residual SD of standardised log-BMI, men / women
  array[2] cholesky_factor_corr[3] Lsex;
  vector<lower=0>[3] tau; cholesky_factor_corr[3] Lpsu; matrix[3, J] zpsu;
  vector<lower=0>[2] tau_s; matrix[2, S] zspec;
}
transformed parameters {
  matrix[K, 3] bx = Rq_inv * thx;    // coefficients on the original (centred) covariates
}
model {
  matrix[J, 3] u = (diag_pre_multiply(tau, indep == 1 ? I3 : Lpsu) * zpsu)';
  matrix[S, 2] v = (diag_pre_multiply(tau_s, identity_matrix(2)) * zspec)' * use_spec;
  matrix[N, 3] lin = Q * thx;
  vector[N] mu1 = a1 + col(lin, 1) + u[psu, 1];
  vector[N] mu2 = col(lin, 2) + u[psu, 2] + v[spec, 1];
  vector[N] mu3 = col(lin, 3) + u[psu, 3] + v[spec, 2];
  matrix[5, 2] ct;
  if (Kb > 0) mu2 += Xb * gb;
  if (Kg > 0) mu3 += Xg * gg;
  for (g in 1:2) ct[, g] = corr_terms(Lsex[g], indep, bmicov);
  // priors
  a1 ~ normal(0, 2);
  for (j in 1:3) bx[, j] ~ normal(0, prior_b);   // linear map of thx: constant Jacobian
  gb ~ normal(0, prior_b); gg ~ normal(0, prior_b);
  c2 ~ normal(0, 3); c3a ~ normal(0, 3); gap3 ~ normal(1, 2);
  sigma1 ~ normal(0, 1);
  for (g in 1:2) Lsex[g] ~ lkj_corr_cholesky(lkj_eta);
  tau ~ normal(0, prior_tau); Lpsu ~ lkj_corr_cholesky(lkj_eta); 
  if (max(w_psu) == min(w_psu)) to_vector(zpsu) ~ std_normal();
  else target += -0.5 * dot_product(columns_dot_self(zpsu), w_psu);   // weighted RE prior
  tau_s ~ normal(0, prior_tau); to_vector(zspec) ~ std_normal();
  // likelihood
  if (max(w_obs) == min(w_obs)) y1 ~ normal(mu1, sigma1[sex]);
  else target += dot_product(w_obs, -0.5 * square((y1 - mu1) ./ sigma1[sex]) - log(sigma1[sex]));
  target += reduce_sum(partial_sum, ii, grainsize, y1, y2, y3, mu1, mu2, mu3, sex, sigma1, ct, c2, c3a, gap3, fn, indep, w_obs);
}
generated quantities {
  matrix[3, 3] R_men = multiply_lower_tri_self_transpose(Lsex[1]);
  matrix[3, 3] R_women = multiply_lower_tri_self_transpose(Lsex[2]);
  matrix[3, 3] Omega_psu = multiply_lower_tri_self_transpose(Lpsu);
  vector[3] d_rho = [R_men[1, 2] - R_women[1, 2], R_men[1, 3] - R_women[1, 3], R_men[2, 3] - R_women[2, 3]]';
  vector[2] pc23;                    // BP-glycaemic correlation conditional on BMI, men / women
  real d_pc23;
  vector[6] vpc;                     // PSU: BMI men, BMI women, BP, GLYC; specialist: BP, GLYC
  array[2] vector[13] ppc;           // posterior predictive summary statistics by sex
  vector[compute_ll == 1 ? N : 0] log_lik;
  {
    matrix[5, 2] ct;
    for (g in 1:2) { ct[, g] = corr_terms(Lsex[g], 0, 0); pc23[g] = ct[5, g]; }
    d_pc23 = pc23[1] - pc23[2];
    real ts1 = use_spec * square(tau_s[1]); real ts2 = use_spec * square(tau_s[2]);
    vpc[1] = square(tau[1]) / (square(tau[1]) + square(sigma1[1]));
    vpc[2] = square(tau[1]) / (square(tau[1]) + square(sigma1[2]));
    vpc[3] = square(tau[2]) / (square(tau[2]) + ts1 + 1);
    vpc[4] = square(tau[3]) / (square(tau[3]) + ts2 + 1);
    vpc[5] = ts1 / (square(tau[2]) + ts1 + 1);
    vpc[6] = ts2 / (square(tau[3]) + ts2 + 1);

    matrix[J, 3] u = (diag_pre_multiply(tau, indep == 1 ? I3 : Lpsu) * zpsu)';
    matrix[S, 2] v = (diag_pre_multiply(tau_s, identity_matrix(2)) * zspec)' * use_spec;
    matrix[N, 3] lin = Q * thx;
    vector[N] mu1 = a1 + col(lin, 1) + u[psu, 1];
    vector[N] mu2 = col(lin, 2) + u[psu, 2] + v[spec, 1];
    vector[N] mu3 = col(lin, 3) + u[psu, 3] + v[spec, 2];
    if (Kb > 0) mu2 += Xb * gb;
    if (Kg > 0) mu3 += Xg * gg;
    matrix[5, 2] cm;
    array[2] matrix[3, 3] Lc;
    for (g in 1:2) {
      cm[, g] = corr_terms(Lsex[g], indep, bmicov);
      Lc[g] = indep == 1 ? I3 : Lsex[g];
      if (bmicov == 1 && indep == 0) {     // simulate with only the BP-glycaemic correlation
        matrix[3, 3] Rb = I3; Rb[2, 3] = cm[5, g]; Rb[3, 2] = cm[5, g];
        Lc[g] = cholesky_decompose(Rb);
      }
    }
    matrix[2, 18] acc = rep_matrix(0, 2, 18);
    for (n in 1:N) {
      int g = sex[n];
      vector[3] z = Lc[g] * to_vector(normal_rng(rep_vector(0, 3), rep_vector(1, 3)));
      real y1r = mu1[n] + sigma1[g] * z[1];
      real l2 = mu2[n] + z[2];
      real l3 = mu3[n] + z[3];
      int k2 = l2 < c2[1] ? 1 : (l2 < c2[2] ? 2 : 3);
      vector[2] c3n = [c3a, c3a + gap3[fn[n]]]';
      int k3 = l3 < c3n[1] ? 1 : (l3 < c3n[2] ? 2 : 3);
      int ow = y1r >= z_ow;
      acc[g] = acc[g] + [1, y1r, square(y1r), k2, k2 * k2, k3, k3 * k3, k2 * k3, y1r * k2, y1r * k3,
                         k2 == 3, k2 >= 2, k3 == 3, k3 >= 2, ow, (k2 == 3) * (k3 == 3), ow * (k2 == 3), ow * (k3 == 3)];
      if (compute_ll == 1) {
        real e = (y1[n] - mu1[n]) / sigma1[g];
        log_lik[n] = normal_lpdf(y1[n] | mu1[n], sigma1[g])
                     + cell_logp(y2[n], y3[n], mu2[n] + cm[1, g] * e, mu3[n] + cm[2, g] * e,
                               cm[3, g], cm[4, g], cm[5, g], c2, c3n, indep);
      }
    }
    for (g in 1:2) ppc[g] = stats_from_acc(acc[g]);
  }
}
)---"
stan_file <- write_stan_file(stan_code, dir = dir_out, basename = "joint_model")
mod <- cmdstan_model(stan_file, cpp_options = list(stan_threads = TRUE))

## ---- 3. Sampling ----------------------------------------------------------------
it <- if (RUN == "pilot") c(500, 300) else if (exists("ITER")) ITER else c(1000, 1000)   # ITER: optional c(warmup, sampling) set by a run file
cat("Iterations per chain (warmup, sampling):", it, "\n")
csv_dir <- file.path(dir_out, "stan_csv"); dir.create(csv_dir, showWarnings = FALSE)
# Correlation matrices start at identity: random starts near +/-1 made one chain stall in warmup
# during testing on simulated data. Other values start near zero with a small random jitter.
inits <- function() list(a1 = 0, thx = matrix(rnorm(sdat$K * 3, 0, 0.05), sdat$K, 3),
                         c2 = c(0, 1), c3a = 0, gap3 = array(1.2, dim = sdat$G), sigma1 = c(0.9, 0.9),
                         tau = c(0.15, 0.15, 0.3), tau_s = c(0.2, 0.2),
                         Lsex = list(diag(3), diag(3)), Lpsu = diag(3),
                         zpsu = matrix(rnorm(3 * sdat$J, 0, 0.1), 3, sdat$J),
                         zspec = matrix(rnorm(2 * sdat$S, 0, 0.1), 2, sdat$S))
t0 <- Sys.time()
# Starting values: the non-correlation parameters come from a Pathfinder approximation of the
# posterior (puts chains in the bulk; pilot 1 had a chain stuck at simple starting values). The
# correlation Cholesky factors start at identity: Pathfinder's Cholesky draws lose precision when
# written to the init file and were rejected, which made one chain fail in pilots 2 and 3.
pf <- tryCatch(mod$pathfinder(data = sdat, seed = 2022, init = inits, num_paths = 4, single_path_draws = 200,
                              draws = 400, num_threads = thr, refresh = 0, psis_resample = FALSE),
               error = function(e) { cat("Pathfinder failed:", conditionMessage(e), "\n"); NULL })
pf_inits <- function(nch, seed) {
  if (is.null(pf)) return(lapply(1:nch, function(i) inits()))
  pv <- as_draws_rvars(pf$draws(c("a1", "thx", "gb", "gg", "c2", "c3a", "gap3", "sigma1", "tau", "zpsu", "tau_s", "zspec")))
  set.seed(seed)
  lapply(sample(ndraws(pv), nch), function(i) {
    l <- lapply(names(pv), function(v) {
      x <- draws_of(pv[[v]]); d <- dim(x)[-1]
      val <- x[(seq_len(prod(d)) - 1) * dim(x)[1] + i]   # draw i, all cells (column-major)
      if (v %in% c("a1", "c3a")) return(as.numeric(val))
      array(val, dim = d)                                 # keeps length-1 vectors as arrays
    })
    names(l) <- names(pv)
    c(l, list(Lsex = list(diag(3), diag(3)), Lpsu = diag(3)))
  })
}
cat(sprintf("Pathfinder: %s (%.1f min)\n", ifelse(is.null(pf), "failed, simple inits used", "used for inits"),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
run_chains <- function(nch, seed, tag) mod$sample(data = sdat, chains = nch, parallel_chains = nch, threads_per_chain = thr,
  iter_warmup = it[1], iter_sampling = it[2], adapt_delta = 0.9, max_treedepth = 10, seed = seed, refresh = 50,
  init = pf_inits(nch, seed), output_dir = csv_dir, output_basename = paste0("joint_", MODEL, "_", RUN, tag))
fit <- run_chains(4, 2022, "")
rc <- fit$return_codes()
cat("Chain return codes (0 = finished OK):", rc, "\n")
if (any(rc != 0)) {
  for (k in which(rc != 0)) { cat("---- Console output of failed chain", k, "(last lines) ----\n"); cat(tail(fit$output(k), 15), sep = "\n") }
  cat("Re-running", sum(rc != 0), "failed chain(s) with new starting values...\n")
  fit2 <- run_chains(sum(rc != 0), 2023, "_rerun")
  cat("Re-run return codes:", fit2$return_codes(), "\n")
  files <- c(fit$output_files()[rc == 0], fit2$output_files()[fit2$return_codes() == 0])
  fit <- as_cmdstan_fit(files)
}
nfin <- length(fit$output_files())
if (nfin < 4) cat("WARNING: only", nfin, "chains finished; do not use these results for the paper.\n")
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("\nTotal time incl. Pathfinder: %.1f min\n", mins))
if (RUN == "full") fit$save_object(file.path(dir_out, paste0("fit_joint_", MODEL, ".rds")))

## ---- 4. Convergence diagnostics -----------------------------------------------------
cat("\n==== Convergence ====\n")
dg <- fit$diagnostic_summary(quiet = TRUE)
cat("Divergent transitions per chain:", dg$num_divergent, "\n")
cat("Max treedepth hits per chain:  ", dg$num_max_treedepth, "\n")
cat("E-BFMI per chain:              ", round(dg$ebfmi, 2), "\n")
allv <- c("a1", "thx", "gb", "gg", "c2", "c3a", "gap3", "sigma1", "Lsex", "tau", "Lpsu", "zpsu", "tau_s", "zspec")
cs <- fit$summary(variables = allv, "rhat", "ess_bulk", "ess_tail")
cs <- cs[is.finite(cs$rhat), ]
cat(sprintf("All %d sampled parameters: max R-hat %.3f | min bulk ESS %.0f | min tail ESS %.0f\n",
            nrow(cs), max(cs$rhat), min(cs$ess_bulk), min(cs$ess_tail)))
cat("Worst 8 parameters by R-hat:\n"); print(as.data.frame(cs %>% arrange(desc(rhat)) %>% head(8)), digits = 3)
cat("\nPer-chain check (a chain stuck at its start shows a very small step size or means unlike the others):\n")
sdg <- fit$sampler_diagnostics(format = "draws_array")
pcm <- fit$draws(c("lp__", "R_men[1,2]", "R_women[1,2]", "R_women[2,3]", "tau[3]", "sigma1[1]"), format = "draws_array")
chk <- cbind(apply(pcm, c(2, 3), mean),
             stepsize = apply(sdg[, , "stepsize__"], 2, mean), mean_leapfrog = apply(sdg[, , "n_leapfrog__"], 2, mean),
             sd_lp = apply(pcm[, , "lp__"], 2, sd))
print(round(chk, 3))

## ---- 5. Key results -------------------------------------------------------------------
cat("\n==== Key results ====\n")
dr <- fit$draws(c("bx", "gb", "gg", "c2", "c3a", "gap3", "sigma1", "tau", "tau_s", "R_men", "R_women", "Omega_psu",
                  "d_rho", "pc23", "d_pc23", "vpc", "ppc"), format = "draws_matrix")
q <- function(x, d = 3) sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), median(x), quantile(x, .025), quantile(x, .975))
pr <- function(x) sprintf("%.3f", mean(x > 0))
pairs <- list(c(1, 2, "BMI - BP"), c(1, 3, "BMI - glycaemic"), c(2, 3, "BP - glycaemic"))
res <- list()
for (k in seq_along(pairs)) {
  i <- pairs[[k]][1]; j <- pairs[[k]][2]
  m <- dr[, sprintf("R_men[%s,%s]", i, j)]; w <- dr[, sprintf("R_women[%s,%s]", i, j)]
  o <- dr[, sprintf("Omega_psu[%s,%s]", i, j)]
  res[[k]] <- data.frame(pair = pairs[[k]][3], men = q(m), women = q(w), diff_men_minus_women = q(m - w),
                         P_diff_gt_0 = pr(m - w), psu_level = q(o))
}
res[[4]] <- data.frame(pair = "BP - glycaemic | BMI (partial)", men = q(dr[, "pc23[1]"]), women = q(dr[, "pc23[2]"]),
                       diff_men_minus_women = q(dr[, "d_pc23"]), P_diff_gt_0 = pr(dr[, "d_pc23"]), psu_level = "")
corr_tab <- bind_rows(res)
if (vs$bmicov == 1) {
  # BMI is a covariate here: the individual-level BMI-BP and BMI-glycaemic correlations are not identified
  # (prior only) and the "partial" row is meaningless. BP-glycaemic is conditional on observed BMI.
  corr_tab[c(1, 2, 4), c("men", "women", "diff_men_minus_women", "P_diff_gt_0")] <- "not estimated (BMI is a covariate)"
  corr_tab$pair[3] <- "BP - glycaemic | BMI (covariate)"
}
cat("Residual correlations, median (95% CrI):\n"); print(corr_tab, right = FALSE, row.names = FALSE)

fi <- which(colnames(X) == "female")
bf <- sapply(1:3, function(j) dr[, sprintf("bx[%d,%d]", fi, j)])
cat("\nAdjusted sex difference (women vs men, at the average age profile):\n")
cat("  BMI (SD of log-BMI):", q(bf[, 1]), "| as % difference in BMI:",
    q(100 * (exp(bf[, 1] * tc$lbmi_sd) - 1), 1), "\n")
cat("  BP status (probit):  ", q(bf[, 2]), "| P(>0) =", pr(bf[, 2]), "\n")
cat("  Glycaemic (probit):  ", q(bf[, 3]), "| P(>0) =", pr(bf[, 3]), "\n")
cat("  (Separate models, step 4: BMI 0.281, BP 0.076, glycaemic -0.038)\n")

vn <- c("PSU VPC, BMI men", "PSU VPC, BMI women", "PSU VPC, BP", "PSU VPC, glycaemic",
        "Specialist VPC, BP", "Specialist VPC, glycaemic")
cat("\nVariance partition (latent scale):\n")
for (k in 1:6) cat(sprintf("  %-26s %s\n", vn[k], q(dr[, sprintf("vpc[%d]", k)])))
cat("  Residual SD log-BMI (z) men / women:", q(dr[, "sigma1[1]"]), "/", q(dr[, "sigma1[2]"]), "\n")

if (vs$bmicov == 1) {
  # Latent-scale contrast BMI 27.5 vs 21 kg/m2 by sex (probit units), from the spline coefficients
  zz <- (log(c(21, 27.5)) - tc$lbmi_mean) / tc$lbmi_sd
  Bp <- predict(bmi_basis, zz); Bc <- sweep(Bp, 2, colMeans(unclass(bmi_basis)[, 1:3]))
  kb <- ncol(Xb) - 6; kg <- ncol(Xg) - 6
  cat("\nBMI association (latent probit units, BMI 27.5 vs 21 kg/m2):\n")
  for (eq in c("BP", "glycaemic")) {
    nm <- if (eq == "BP") sprintf("gb[%d]", kb + 1:6) else sprintf("gg[%d]", kg + 1:6)
    B <- dr[, nm]
    men <- B[, 1:3] %*% (Bp[2, ] - Bp[1, ]); fem <- men + B[, 4:6] %*% (Bc[2, ] - Bc[1, ])
    cat(sprintf("  %-10s men %s | women %s | women - men %s\n", eq, q(men), q(fem), q(fem - men)))
  }
}
if (vs$weighted == 1) cat("\nNOTE: weighted pseudo-posterior. Point estimates are design-consistent; the credible intervals are\n",
  "not adjusted (Williams & Savitsky 2021) and are likely too narrow, so compare point estimates with the main model.\n")
cn <- c(colnames(X), colnames(Xb), colnames(Xg))
coef_tab <- bind_rows(lapply(1:3, function(j) data.frame(outcome = c("BMI", "BP", "glycaemic")[j], term = colnames(X),
  estimate = sapply(seq_len(ncol(X)), function(k) q(dr[, sprintf("bx[%d,%d]", k, j)])))),
  data.frame(outcome = "BP", term = colnames(Xb), estimate = sapply(seq_len(ncol(Xb)), function(k) q(dr[, sprintf("gb[%d]", k)]))),
  data.frame(outcome = "glycaemic", term = colnames(Xg), estimate = sapply(seq_len(ncol(Xg)), function(k) q(dr[, sprintf("gg[%d]", k)]))))

## ---- 6. Posterior predictive checks -------------------------------------------------
cat("\n==== Posterior predictive checks (by sex) ====\n")
stat_names <- c("mean z-logBMI", "SD z-logBMI", "P(hypertension)", "P(pre-HTN or HTN)", "P(diabetes)",
                "P(IFG or diabetes)", "P(BMI>=23)", "P(HTN & diabetes)", "P(BMI>=23 & HTN)", "P(BMI>=23 & diabetes)",
                "corr(BP, glyc) codes", "corr(BMI, BP)", "corr(BMI, glyc)")
obs_stats <- function(y1, y2, y3, zow) {
  ow <- y1 >= zow
  c(mean(y1), sqrt(mean(y1^2) - mean(y1)^2), mean(y2 == 3), mean(y2 >= 2), mean(y3 == 3), mean(y3 >= 2), mean(ow),
    mean(y2 == 3 & y3 == 3), mean(ow & y2 == 3), mean(ow & y3 == 3),
    cor(y2, y3), cor(y1, y2), cor(y1, y3))
}
ppc_tab <- list()
for (g in 1:2) {
  idx <- sdat$sex == g
  ob <- obs_stats(sdat$y1[idx], sdat$y2[idx], sdat$y3[idx], sdat$z_ow)
  for (k in 1:13) {
    rep <- dr[, sprintf("ppc[%d,%d]", g, k)]
    ppc_tab[[length(ppc_tab) + 1]] <- data.frame(sex = c("men", "women")[g], statistic = stat_names[k],
      observed = round(ob[k], 3), predicted = q(rep), ppp = round(mean(rep >= ob[k]), 3))
  }
}
ppc_tab <- bind_rows(ppc_tab)
print(ppc_tab, right = FALSE, row.names = FALSE)
cat("(ppp near 0 or 1, e.g. <0.025 or >0.975, flags misfit for that statistic.)\n")

## ---- 7. Save tables and timing -------------------------------------------------------
tag <- paste0(MODEL, "_", RUN)
write.csv(corr_tab, file.path(dir_out, paste0("joint_correlations_", tag, ".csv")), row.names = FALSE)
write.csv(coef_tab, file.path(dir_out, paste0("joint_coefficients_", tag, ".csv")), row.names = FALSE)
write.csv(ppc_tab,  file.path(dir_out, paste0("joint_ppc_", tag, ".csv")), row.names = FALSE)
cat("\nPer-chain time (s):\n"); tryCatch(print(fit$time()$chains), error = function(e) cat("(not available)\n"))
if (RUN == "pilot") {
  proj <- mins * (13126 / sdat$N) * (2000 / sum(it))
  cat(sprintf("\nPROJECTED full-run time (4 chains in parallel, 1000+1000 iterations): about %.1f hours\n", proj / 60))
  cat("(Rough: assumes time scales linearly with N and iterations. Pilot R-hat/ESS are not meaningful with short chains.)\n")
}
cat("\nFinished", format(Sys.time()), "\nDone. Log: output/", log_name, "\n", sep = "")
sink()
