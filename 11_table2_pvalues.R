## =============================================================================
## 11_table2_pvalues.R  -  design-based p-values for Table 2. Run time: 1-3 minutes.
## Same data, definitions, weights and design as 04b_tables.R (Table 2). No model is fitted.
##  (1) Within each sex: does the outcome differ across levels of each characteristic?
##      Hypertension, diabetes: Rao-Scott corrected chi-squared test (svychisq, F version).
##      Mean BMI: design-based Wald F test of the characteristic in svyglm(bmi ~ characteristic).
##  (2) Men vs women within each row (Total and each level): same tests with sex as the factor.
## Output: step11_table2_pvalues_output.txt and table2_pvalues.csv (output folder).
## =============================================================================
pkgs <- c("dplyr", "survey")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(survey) })
options(survey.lonely.psu = "adjust", width = 200)
source("00_config.R")   # sets dir_data and dir_out
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step11_table2_pvalues_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
cat("Script version 2026-12-23a | started", format(Sys.time()), "\n")

## ---- 1. Data and definitions (as in 04b_tables.R) -------------------------------
a <- readRDS(file.path(dir_out, "analysis_data_final.rds"))
cat("Analytic sample:", nrow(a), "\n"); print(table(a$sex))
if (nrow(a) != 13126) cat("WARNING: expected 13,126 adults (Tables 1-2); check the data file.\n")
cap <- function(f) { f <- droplevels(factor(f)); levels(f) <- paste0(toupper(substring(levels(f), 1, 1)), substring(levels(f), 2)); f }
a <- a %>% mutate(
  hhsize_cat = cut(hhsize, c(0, 3, 5, 100), labels = c("1-3", "4-5", "6+")),
  head_sex   = factor(ifelse(head_female, "Female", "Male"), levels = c("Male", "Female")),
  agegrp = droplevels(agegrp),
  educ = cap(educ), wealth = cap(wealth), marital = cap(marital), religion = cap(religion),
  position = cap(position), residence = cap(residence), division = cap(division),
  htn = as.numeric(bp3 == 2), dm = as.numeric(glyc3 == 2),
  sexf = factor(sex, levels = c("men", "women")))
stopifnot(!anyNA(a$htn), !anyNA(a$dm), !anyNA(a$bmi), !anyNA(a$sexf))
des <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = a)
t2_vars <- list(agegrp = "Age group (years)", educ = "Education", wealth = "Wealth quintile",
  marital = "Marital status", religion = "Religion (household)", position = "Position in household",
  head_sex = "Sex of household head", hhsize_cat = "Household size (members)",
  residence = "Place of residence", division = "Division")
for (v in names(t2_vars)) stopifnot(!anyNA(a[[v]]))

## ---- 2. Test functions ---------------------------------------------------------------
fp <- function(p) ifelse(is.na(p), "-", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
ptest <- function(d, x, y) {   # x = grouping factor, y = outcome ("htn", "dm" or "bmi")
  if (length(unique(d$variables[[x]])) < 2) return(NA_real_)
  if (y == "bmi") {
    f <- svyglm(as.formula(paste("bmi ~", x)), design = d)
    as.numeric(regTermTest(f, as.formula(paste("~", x)), method = "Wald")$p)
  } else {
    as.numeric(svychisq(as.formula(paste("~", x, "+", y)), d, statistic = "F")$p.value)
  }
}
ys <- c(bmi = "Mean BMI", htn = "Hypertension", dm = "Diabetes")

## ---- 3. (1) Across levels of each characteristic, within each sex ----------------------
dsex <- list(Men = subset(des, sexf == "men"), Women = subset(des, sexf == "women"))
res1 <- bind_rows(lapply(names(t2_vars), function(v) {
  r <- data.frame(Characteristic = t2_vars[[v]], check.names = FALSE)
  for (s in names(dsex)) for (y in names(ys)) r[[paste(s, ys[[y]], "p")]] <- fp(ptest(dsex[[s]], v, y))
  r
}))
cat("\n==== (1) p-values across levels of each characteristic, within sex ====\n")
cat("Hypertension, diabetes: Rao-Scott F; mean BMI: design-based Wald F\n")
print(res1, right = FALSE, row.names = FALSE)

## ---- 4. (2) Men vs women within each row ----------------------------------------------
res2 <- list(); k <- 0
add <- function(lab, d) {
  k <<- k + 1
  res2[[k]] <<- data.frame(Row = lab, `Men vs women, Mean BMI p` = fp(ptest(d, "sexf", "bmi")),
                           `Men vs women, Hypertension p` = fp(ptest(d, "sexf", "htn")),
                           `Men vs women, Diabetes p` = fp(ptest(d, "sexf", "dm")), check.names = FALSE)
}
add("Total", des)
for (v in names(t2_vars)) {
  k <- k + 1; res2[[k]] <- data.frame(Row = t2_vars[[v]], `Men vs women, Mean BMI p` = "", `Men vs women, Hypertension p` = "",
                                       `Men vs women, Diabetes p` = "", check.names = FALSE)
  for (l in levels(a[[v]])) add(paste0("   ", l), subset(des, des$variables[[v]] == l))
}
res2 <- bind_rows(res2)
cat("\n==== (2) p-values, men vs women within each row ====\n")
print(res2, right = FALSE, row.names = FALSE)

out <- bind_rows(res1 %>% mutate(block = "across levels, within sex"),
                 res2 %>% rename(Characteristic = Row) %>% mutate(block = "men vs women, within row"))
write.csv(out, file.path(dir_out, "table2_pvalues.csv"), row.names = FALSE, na = "")
cat("\nWrote table2_pvalues.csv\nDone", format(Sys.time()), "\n")
sink()
