## =====================================================================
## Step 4: final covariates + three SEPARATE Bayesian multilevel models
## (Stan via brms/cmdstanr). These are the "no correlation" comparison
## models for the joint model in step 5.
##   BMI   : Gaussian on standardised log(BMI)
##   BP    : ordinal probit (normal / pre-HTN / HTN incl. medication)
##   Glyc  : ordinal probit (normal / IFG / DM incl. medication)
## All with PSU random intercepts; unweighted (weights = sensitivity later).
## Runtime: roughly 20-60 minutes in total. Outputs -> output/
## =====================================================================
pkgs <- c("haven", "dplyr", "splines", "brms", "posterior")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(haven); library(dplyr); library(splines); library(brms); library(posterior)
options(brms.backend = "cmdstanr", mc.cores = 4)

source("00_config.R")   # sets dir_data and dir_out
sink(file.path(dir_out, "step4_output.txt"), split = TRUE)
options(width = 160)
options(error = function() { cat("\n*** SCRIPT STOPPED WITH AN ERROR: ", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
num <- function(x) as.numeric(zap_labels(x))
yes <- function(x) tolower(as.character(as_factor(x))) %in% "yes"

a  <- readRDS(file.path(dir_out, "analysis_data.rds"))
pr <- read_dta(file.path(dir_data, "BDPR81FL.DTA")); names(pr) <- tolower(names(pr))
ir <- read_dta(file.path(dir_data, "BDIR81FL.DTA"), col_select = c("v001", "v002", "v130"))
names(ir) <- tolower(names(ir))
hr <- read_dta(file.path(dir_data, "BDHR81FL.DTA")); names(hr) <- tolower(names(hr))

## ---- 1. Cooking fuel / stove: find the DHS-8 variable --------------------
cat("==== 1. HR variables about cooking, stove or fuel ====\n")
hl <- sapply(hr, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else l })
print(data.frame(var = names(hl), label = hl)[grepl("cook|stove|fuel", hl, ignore.case = TRUE), ], row.names = FALSE)

## ---- 2. Build extra covariates ------------------------------------------
# household religion = religion of interviewed woman/women in the household (IR v130)
rel <- ir %>% mutate(v130f = as.character(as_factor(v130))) %>%
  group_by(v001, v002) %>% summarise(religion_raw = first(v130f), .groups = "drop")
x <- pr %>% transmute(hhid, hvidx, hv001 = num(hv001), hv002 = num(hv002),
  hhsize = num(hv009), rel_head = as.character(as_factor(hv101)), head_female = num(hv219) %in% 2,
  month = num(hv807m),
  ate30  = ifelse(num(hv104) == 2, yes(wbp3), yes(mbp3)),
  caff30 = ifelse(num(hv104) == 2, yes(wbp4), yes(mbp4)),
  tob30  = ifelse(num(hv104) == 2, yes(wbp5), yes(mbp5)),
  exer30 = ifelse(num(hv104) == 2, yes(wbp6), yes(mbp6)),
  test_time = ifelse(num(hv104) == 2, num(sb266t), num(sb366t))) %>%
  left_join(rel, by = c("hv001" = "v001", "hv002" = "v002"))
a <- a %>% left_join(x, by = c("hhid", "hvidx"))
cat("\n==== 2. Religion source coverage (household has an interviewed woman) ====\n")
print(table(a$religion_raw, a$sex, useNA = "ifany"))
cat("\nMonth of biomarker visit:\n"); print(table(a$month, a$sex, useNA = "ifany"))

a <- a %>% mutate(
  rel_known = ifelse(is.na(religion_raw), NA, ifelse(grepl("islam|muslim", religion_raw, ignore.case = TRUE), "muslim", "other")),
  position = factor(case_when(rel_head == "head" ~ "head", rel_head == "wife or husband" ~ "spouse of head", TRUE ~ "other member"),
                    levels = c("head", "spouse of head", "other member")),
  hhsize_c = pmin(hhsize, 10) - 5,
  month_f = factor(month),
  test_h = (floor(test_time / 100) + (test_time %% 100) / 60) - 8,     # hours after 08:00
  test_h = ifelse(is.na(test_h) | test_h < -3 | test_h > 12, 0, test_h),
  female = as.integer(sex == "women"),
  divres = interaction(division, residence, drop = TRUE),
  z_lbmi = (log(bmi) - mean(log(bmi))) / sd(log(bmi)),
  bp_o = factor(bp3, 0:2, ordered = TRUE), gl_o = factor(glyc3, 0:2, ordered = TRUE))
# Fill unknown household religion with the majority religion of the same PSU
# (religion is highly clustered geographically); flag filled cases for a sensitivity analysis.
psu_major <- a %>% filter(!is.na(rel_known)) %>% count(psu, rel_known) %>%
  group_by(psu) %>% slice_max(n, n = 1, with_ties = FALSE) %>% select(psu, psu_rel = rel_known)
a <- a %>% left_join(psu_major, by = "psu") %>%
  mutate(religion_imputed = is.na(rel_known),
         religion = factor(coalesce(rel_known, psu_rel, "muslim"), levels = c("muslim", "other")))
cat("\nReligion filled from PSU majority:", sum(a$religion_imputed), "adults (",
    paste(names(table(a$sex[a$religion_imputed])), table(a$sex[a$religion_imputed]), collapse = ", "), ")\n")
ns_age <- ns(a$age, df = 4); colnames(ns_age) <- paste0("age_ns", 1:4)
a <- cbind(a, ns_age)
attr_age_knots <- attributes(ns_age)[c("knots", "Boundary.knots")]
saveRDS(list(knots = attr_age_knots, lbmi_mean = mean(log(a$bmi)), lbmi_sd = sd(log(a$bmi))),
        file.path(dir_out, "transform_constants.rds"))
cat("\nReligion recode:\n"); print(table(a$religion, a$sex))
cat("Position in household:\n"); print(table(a$position, a$sex))
mvars <- c("z_lbmi", "bp_o", "gl_o", "female", paste0("age_ns", 1:4), "educ", "wealth", "marital", "religion", "position",
           "head_female", "hhsize_c", "divres", "psu", "month_f", "ate30", "caff30", "tob30", "exer30", "test_h")
cat("\nMissing values in model variables (must all be 0, else brms drops rows):\n"); print(colSums(is.na(a[, mvars])))
if (any(is.na(a$month_f))) a$month_f[is.na(a$month_f)] <- names(which.max(table(a$month_f)))
if (any(is.na(a$hhsize_c))) a$hhsize_c[is.na(a$hhsize_c)] <- 0
cat("Complete rows for modelling:", sum(complete.cases(a[, mvars])), "of", nrow(a), "\n")
stopifnot(sum(complete.cases(a[, mvars])) == nrow(a))
saveRDS(a, file.path(dir_out, "analysis_data_final.rds"))

## ---- 3. Model formulas -----------------------------------------------------
common <- "female + age_ns1 + age_ns2 + age_ns3 + age_ns4 + educ + wealth + marital + religion + position + head_female + hhsize_c + divres + (1 | psu)"
f_bmi <- bf(as.formula(paste("z_lbmi ~", common)))
f_bp  <- bf(as.formula(paste("bp_o ~", common, "+ month_f + ate30 + caff30 + tob30 + exer30")))
f_gl  <- bf(as.formula(paste("gl_o ~", common, "+ test_h")))
pri_g <- c(prior(normal(0, 1), class = "b"), prior(normal(0, 1), class = "sd"), prior(normal(0, 1), class = "sigma"),
           prior(normal(0, 2), class = "Intercept"))
pri_o <- c(prior(normal(0, 1), class = "b"), prior(normal(0, 1), class = "sd"), prior(normal(0, 2), class = "Intercept"))

fitm <- function(f, fam, pri, name) {
  t0 <- Sys.time()
  m <- brm(f, data = a, family = fam, prior = pri, chains = 4, cores = 4, iter = 2000, warmup = 1000,
           seed = 2022, control = list(adapt_delta = 0.9), refresh = 250,
           file = file.path(dir_out, paste0("fit_sep_", name)), file_refit = "on_change")
  cat("\nObservations used:", nobs(m), "\n")
  cat("\n\n#################### ", name, " (", round(difftime(Sys.time(), t0, units = "mins"), 1), "min ) ####################\n")
  print(summary(m), digits = 3)
  np <- nuts_params(m)
  d  <- summarise_draws(as_draws_df(m), "rhat", "ess_bulk", "ess_tail")
  cat("\nDiagnostics: max R-hat =", round(max(d$rhat, na.rm = TRUE), 4),
      "| min bulk ESS =", round(min(d$ess_bulk, na.rm = TRUE)), "| min tail ESS =", round(min(d$ess_tail, na.rm = TRUE)),
      "| divergences =", sum(np$Value[np$Parameter == "divergent__"]), "\n")
  sdp <- as_draws_df(m)$sd_psu__Intercept
  vpc <- if (fam$family == "gaussian") sdp^2 / (sdp^2 + as_draws_df(m)$sigma^2) else sdp^2 / (sdp^2 + 1)
  cat("PSU-level VPC (latent scale): median", round(median(vpc), 3), " 95% CrI", round(quantile(vpc, c(.025, .975)), 3), "\n")
  m
}
m_bmi <- fitm(f_bmi, gaussian(), pri_g, "bmi")
m_bp  <- fitm(f_bp,  cumulative("probit"), pri_o, "bp")
m_gl  <- fitm(f_gl,  cumulative("probit"), pri_o, "glyc")

## ---- 4. Sex effect (RQ1, conditional scale) and crude PSU-level correlation ----
cat("\n==== 4. Female vs male coefficient in each separate model ====\n")
for (nm in c("m_bmi", "m_bp", "m_gl")) { b <- as_draws_df(get(nm))$b_female
  cat(nm, ": median", round(median(b), 3), " 95% CrI", round(quantile(b, c(.025, .975)), 3), "\n") }
cat("(BMI coefficient is in SD units of log-BMI; BP and glyc are probit units.)\n")
re <- function(m) ranef(m)$psu[, "Estimate", "Intercept"]
cat("\nCorrelation of posterior-mean PSU effects across separate models (descriptive only):\n")
print(round(cor(cbind(bmi = re(m_bmi), bp = re(m_bp), glyc = re(m_gl))), 3))
sink()
cat("\nDone. Log: output/step4_output.txt\n")
