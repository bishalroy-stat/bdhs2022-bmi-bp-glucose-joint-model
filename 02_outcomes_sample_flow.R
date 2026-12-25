## =====================================================================
## Step 2: code outcomes (BMI, BP status, glycaemic status), apply
## exclusions, and report the analytic sample by sex. BDHS 2022 PR + HR.
## All results go to the output folder.
## =====================================================================

pkgs <- c("haven", "dplyr")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(haven); library(dplyr)

source("00_config.R")   # sets dir_data and dir_out
dir.create(dir_out, showWarnings = FALSE)
sink(file.path(dir_out, "step2_output.txt"), split = TRUE)
options(width = 160)
options(error = function() { cat("\n*** SCRIPT STOPPED WITH AN ERROR: ", geterrmessage(), "\n"); while (sink.number() > 0) sink() })

pr <- read_dta(file.path(dir_data, "BDPR81FL.DTA"))
names(pr) <- tolower(names(pr))

num  <- function(x) as.numeric(zap_labels(x))
yes  <- function(x) { f <- tolower(as.character(as_factor(x))); ifelse(is.na(f), NA, f == "yes") }
ok   <- function(x, lo, hi) { x <- num(x); ifelse(!is.na(x) & x >= lo & x <= hi, x, NA) }
sexval <- function(m, w, female) ifelse(female, w, m)   # men's value or women's value
# (named sexval, not pick: dplyr has its own pick() and intercepts it inside mutate)

need <- c("hv021","hv022","hv005","hv024","hv025","hv270","hv106","hv115","hv103","hv104","hv105","shbpbg","ha54",
  "wbp13","wbp14","wbp22","wbp23","wbp24","wbp25","wbp16","wbp19","mbp13","mbp14","mbp22","mbp23","mbp24","mbp25","mbp16","mbp19",
  "sb236","sb240","sb267","sb267g","sb336","sb340","sb367","sb367g","ha2","ha3","ha40","hb2","hb3","hb40","hhid","hvidx")
cat("Required variables missing from PR:", paste(setdiff(need, names(pr)), collapse = ", "), "(blank = none)\n\n")

## ---- A. Labels of every sb2xx / sb3xx variable (to find fasting status) --
cat("==== A. All sb2xx/sb3xx/wbp/mbp variable labels (fasting search) ====\n")
v <- grep("^(sb[23][0-9]{2}|wbp|mbp)", names(pr), value = TRUE)
lab <- sapply(v, function(z) { a <- attr(pr[[z]], "label"); if (is.null(a)) "" else a })
print(data.frame(var = v, label = unname(lab)), row.names = FALSE, right = FALSE)

## ---- B. Build person-level variables --------------------------------------
d <- pr %>%
  mutate(
    female  = num(hv104) == 2,
    sex     = ifelse(female, "women", "men"),
    age     = ifelse(num(hv105) %in% 0:95, num(hv105), NA),
    defacto = yes(hv103),
    bp_hh   = yes(shbpbg),
    psu = num(hv021), strata = num(hv022), wt = num(hv005) / 1e6,
    division = as_factor(hv024), residence = as_factor(hv025),
    wealth = as_factor(hv270), educ = as_factor(hv106), marital = as_factor(hv115),
    pregnant = ifelse(female, yes(ha54), FALSE),
    # blood pressure: DHS final value and our own mean of readings 2 and 3
    sbp_fin = sexval(ok(mbp24, 60, 300), ok(wbp24, 60, 300), female),
    dbp_fin = sexval(ok(mbp25, 30, 200), ok(wbp25, 30, 200), female),
    sbp23 = sexval((ok(mbp13, 60, 300) + ok(mbp22, 60, 300)) / 2, (ok(wbp13, 60, 300) + ok(wbp22, 60, 300)) / 2, female),
    dbp23 = sexval((ok(mbp14, 30, 200) + ok(mbp23, 30, 200)) / 2, (ok(wbp14, 30, 200) + ok(wbp23, 30, 200)) / 2, female),
    bp_med = sexval(yes(mbp19), yes(wbp19), female) %in% TRUE,
    bp_dx  = sexval(yes(mbp16), yes(wbp16), female) %in% TRUE,
    # glucose: both stored versions
    glu_mgdl = sexval(ok(sb367, 20, 600), ok(sb267, 20, 600), female),
    glu_mmol = sexval(ok(sb367g, 1, 35), ok(sb267g, 1, 35), female),
    dm_med = sexval(yes(sb340), yes(sb240), female) %in% TRUE,
    dm_dx  = sexval(yes(sb336), yes(sb236), female) %in% TRUE,
    # anthropometry
    wt_kg = sexval(ok(hb2, 200, 2500), ok(ha2, 200, 2500), female) / 10,
    ht_cm = sexval(ok(hb3, 1000, 2200), ok(ha3, 1000, 2200), female) / 10,
    bmi_dhs = sexval(ok(hb40, 1000, 7000), ok(ha40, 1000, 7000), female) / 100,
    bmi = wt_kg / (ht_cm / 100)^2
  )

## ---- C. Checks on the raw measures ----------------------------------------
b <- d %>% filter(age >= 18, bp_hh %in% TRUE)
cat("\n==== C1. Glucose: mmol/l vs mg/dl ratio (18 = same scale; 1.11*18 = 20 = whole-blood -> plasma) ====\n")
r <- b$glu_mmol * 18 / b$glu_mgdl
print(summary(r))
cat("\n==== C2. BP: DHS final value minus own mean of readings 2-3 ====\n")
print(summary(b$sbp_fin - b$sbp23)); print(summary(b$dbp_fin - b$dbp23))
cat("\n==== C3. BMI: own calculation minus DHS ha40/hb40 ====\n")
print(summary(b$bmi - b$bmi_dhs))
cat("\n==== C4. Glucose test time (hhmm), by sex: should be morning if fasting ====\n")
tt <- sexval(num(b$sb366t), num(b$sb266t), b$female)
print(tapply(tt, b$sex, quantile, probs = c(0, .05, .25, .5, .75, .95, 1), na.rm = TRUE))
cat("Share tested after 11:00:", round(mean(tt > 1100, na.rm = TRUE), 3), "\n")
cat("\n==== C5. Medication by diagnosis (skip pattern check) ====\n")
print(table(sex = b$sex, bp_dx = b$bp_dx, bp_med = b$bp_med))
print(table(sex = b$sex, dm_dx = b$dm_dx, dm_med = b$dm_med))

## ---- C6. Fasting: last time ate / drank at the appointment used ---------
cat("\n==== C6. Fasting variables (raw), adults 18+ in BP/glucose households ====\n")
for (v in c("sb261a","sb262a","sb263a","sb361a","sb362a","sb363a")) if (v %in% names(b)) {
  x <- b[[v]]; cat("\n---", v, ":", attr(x, "label"), "---\n")
  print(summary(num(x))); vl <- attr(x, "labels"); if (!is.null(vl)) { cat("Value labels:\n"); print(vl) }
}
appt <- function(a, b2, c3) { g <- function(x) tolower(as.character(as_factor(x))) == "granted"
  ifelse(g(c3) %in% TRUE, "c", ifelse(g(b2) %in% TRUE, "b", ifelse(g(a) %in% TRUE, "a", NA))) }
b$appt <- sexval(appt(b$sb360a, b$sb360b, b$sb360c), appt(b$sb260a, b$sb260b, b$sb260c), b$female)
cat("\nAppointment at which glucose was tested:\n"); print(table(b$sex, b$appt, useNA = "ifany"))
lastate <- function(pfx) { out <- rep(NA_real_, nrow(b)); for (k in c("a","b","c")) {
  v <- paste0(pfx, k); if (v %in% names(b)) out <- ifelse(b$appt %in% k, num(b[[v]]), out) }; out }
b$ate   <- sexval(lastate("sb361"), lastate("sb261"), b$female)
b$drank <- sexval(lastate("sb362"), lastate("sb262"), b$female)
cat("\nLast ate (raw value at the test appointment), by sex:\n")
print(tapply(b$ate, b$sex, quantile, probs = c(0, .05, .25, .5, .75, .95, 1), na.rm = TRUE))
cat("Last drank (raw), by sex:\n")
print(tapply(b$drank, b$sex, quantile, probs = c(0, .05, .25, .5, .75, .95, 1), na.rm = TRUE))
hhmm2h <- function(x) ifelse(!is.na(x) & x >= 0 & x <= 2359 & x %% 100 < 60, floor(x / 100) + (x %% 100) / 60, NA)
b$fast_h <- (hhmm2h(tt) - hhmm2h(b$ate)) %% 24
cat("\nTentative hours since last food, IF last-ate is a clock time (hhmm):\n")
print(tapply(b$fast_h, b$sex, quantile, probs = c(0, .05, .1, .25, .5, .75, 1), na.rm = TRUE))
cat("Share with < 8 h since food:", round(mean(b$fast_h < 8, na.rm = TRUE), 3), "\n")

## ---- D. Outcomes ----------------------------------------------------------
d <- d %>% mutate(
  bp3 = case_when(                                   # JNC7
    bp_med ~ 2L,
    is.na(sbp_fin) | is.na(dbp_fin) ~ NA_integer_,
    sbp_fin >= 140 | dbp_fin >= 90 ~ 2L,
    sbp_fin >= 120 | dbp_fin >= 80 ~ 1L,
    TRUE ~ 0L),
  glyc3 = case_when(                                 # WHO
    dm_med ~ 2L,
    is.na(glu_mmol) ~ NA_integer_,
    glu_mmol >= 7.0 ~ 2L,
    glu_mmol >= 6.1 ~ 1L,
    TRUE ~ 0L),
  bmi_ok = !is.na(bmi) & bmi >= 12 & bmi <= 60,
  # medication users without a measurement keep their top category
  has_bp  = !is.na(bp3), has_glu = !is.na(glyc3)
)

## ---- E. Sample flow by sex ------------------------------------------------
cat("\n==== E. Sample flow by sex ====\n")
flow <- list()
s0 <- d %>% filter(age >= 18);                       flow[["1 Household members 18+"]] <- s0
s1 <- s0 %>% filter(defacto %in% TRUE);              flow[["2 De facto (slept there last night)"]] <- s1
s2 <- s1 %>% filter(bp_hh %in% TRUE);                flow[["3 In household selected for BP/glucose"]] <- s2
s3 <- s2 %>% filter(!(pregnant %in% TRUE));          flow[["4 Not pregnant"]] <- s3
s4 <- s3 %>% filter(has_bp);                         flow[["5 Valid BP status"]] <- s4
s5 <- s4 %>% filter(has_glu);                        flow[["6 Valid glycaemic status"]] <- s5
s6 <- s5 %>% filter(bmi_ok);                         flow[["7 Valid BMI = analytic sample"]] <- s6
s7 <- s6 %>% filter(!is.na(educ), !is.na(wealth), !is.na(marital)); flow[["8 Complete covariates"]] <- s7
ft <- do.call(rbind, lapply(names(flow), function(k)
  data.frame(step = k, men = sum(flow[[k]]$sex == "men"), women = sum(flow[[k]]$sex == "women"))))
ft$total <- ft$men + ft$women
print(ft, row.names = FALSE, right = FALSE)
write.csv(ft, file.path(dir_out, "step2_sample_flow.csv"), row.names = FALSE)
cat("\nPregnant women removed at step 4:", sum(s2$pregnant %in% TRUE), "\n")
cat("Pregnancy status missing among women at step 3:", sum(s2$female & is.na(s2$pregnant)), "\n")

## ---- F. Included vs excluded at steps 3 -> 7, by sex ----------------------
cat("\n==== F. Included vs excluded (from step 3), by sex ====\n")
s2$included <- paste(s2$hhid, s2$hvidx) %in% paste(s6$hhid, s6$hvidx)
print(s2 %>% filter(!(pregnant %in% TRUE)) %>% group_by(sex, included) %>%
  summarise(n = n(), mean_age = round(mean(age), 1), urban = round(mean(residence == "urban"), 3),
            richest = round(mean(wealth == "richest"), 3), .groups = "drop"))

## ---- G. Outcome distributions in the analytic sample ----------------------
a <- s6
cat("\n==== G1. BP status (0 normal, 1 pre-HTN, 2 HTN incl. medication) ====\n")
print(table(a$sex, a$bp3)); print(round(prop.table(table(a$sex, a$bp3), 1), 3))
cat("\n==== G2. Glycaemic status (0 normal, 1 IFG 6.1-6.9, 2 DM incl. medication) ====\n")
print(table(a$sex, a$glyc3)); print(round(prop.table(table(a$sex, a$glyc3), 1), 3))
cat("\nDiabetes if mg/dl variable were used instead (>=126 or medication):\n")
print(round(tapply(a$dm_med | a$glu_mgdl >= 126, a$sex, mean, na.rm = TRUE), 3))
cat("\n==== G3. BMI by sex ====\n")
print(do.call(rbind, tapply(a$bmi, a$sex, function(z) round(c(mean = mean(z), sd = sd(z), quantile(z, c(.05, .5, .95))), 2))))
cat("Asian overweight (BMI >= 23) share:\n"); print(round(tapply(a$bmi >= 23, a$sex, mean), 3))
cat("\n==== G4. Weighted prevalence (hv005), by sex ====\n")
wp <- a %>% group_by(sex) %>% summarise(
  htn = weighted.mean(bp3 == 2, wt), prehtn = weighted.mean(bp3 == 1, wt),
  dm = weighted.mean(glyc3 == 2, wt), ifg = weighted.mean(glyc3 == 1, wt),
  overweight_asian = weighted.mean(bmi >= 23, wt))
print(as.data.frame(wp), digits = 3)
cat("\n==== G5. Crude (unadjusted) Spearman correlations by sex ====\n")
for (s in c("men", "women")) { z <- a[a$sex == s, c("bmi", "bp3", "glyc3")]; cat(s, "\n"); print(round(cor(z, method = "spearman"), 3)) }
cat("\n==== G6. Clusters and adults per cluster in analytic sample ====\n")
cat("PSUs:", length(unique(a$psu)), "\n"); print(summary(as.vector(table(a$psu))))
cat("Adults per household:\n"); print(table(table(a$hhid)))

## ---- H. Save analysis file -------------------------------------------------
keep <- c("hhid", "hvidx", "psu", "strata", "wt", "division", "residence", "wealth", "educ",
          "marital", "sex", "female", "age", "bmi", "sbp_fin", "dbp_fin", "bp_med", "bp3",
          "glu_mmol", "glu_mgdl", "dm_med", "glyc3")
saveRDS(a[, keep], file.path(dir_out, "analysis_data_step2.rds"))
cat("\nSaved analysis_data_step2.rds with", nrow(a), "adults.\n")
sink()
cat("\nDone. Log: output/step2_output.txt\n")
