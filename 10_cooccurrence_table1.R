## =============================================================================
## 10_cooccurrence_table1.R  -  observed co-occurrence of overweight/obesity, hypertension and diabetes,
## for the last block of Table 1. Run time: under a minute. No model is fitted.
## Eight mutually exclusive groups of BMI >= 23 kg/m2, hypertension and diabetes (same definitions,
## weights and design as Tables 1-2 in 04b_tables.R): unweighted n and survey-weighted % within men,
## women and all adults. No p-values or odds ratios.
## Output: step10_cooccurrence_output.txt and table1_cooccurrence.csv (output folder).
## =============================================================================
pkgs <- c("dplyr", "survey")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(survey) })
options(survey.lonely.psu = "adjust")
source("00_config.R")   # sets dir_data and dir_out
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step10_cooccurrence_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() })
cat("Script version 2026-12-22a | started", format(Sys.time()), "\n")

## ---- 1. Data and definitions (as in 04b_tables.R) -------------------------------
a <- readRDS(file.path(dir_out, "analysis_data_final.rds"))
cat("Analytic sample:", nrow(a), "\n"); print(table(a$sex))
if (nrow(a) != 13126) cat("WARNING: expected 13,126 adults (Tables 1-2); check the data file.\n")
stopifnot(!anyNA(a$bp3), !anyNA(a$glyc3), !anyNA(a$bmi), !anyNA(a$wt))
a <- a %>% mutate(htn = as.numeric(bp3 == 2), dm = as.numeric(glyc3 == 2), ow = as.numeric(bmi >= 23))
lv <- c("None of the three", "Overweight/obesity only", "Hypertension only", "Diabetes only",
        "Overweight/obesity + hypertension", "Overweight/obesity + diabetes", "Hypertension + diabetes",
        "All three")
key <- paste0(a$ow, a$htn, a$dm)   # ow, htn, dm
map <- c("000" = lv[1], "100" = lv[2], "010" = lv[3], "001" = lv[4],
         "110" = lv[5], "101" = lv[6], "011" = lv[7], "111" = lv[8])
a$combo <- factor(unname(map[key]), levels = lv)
stopifnot(!anyNA(a$combo))

## ---- 2. Checks: the eight groups are exclusive and add up to the sample ----------------
cat("\nCross-check against the single conditions (unweighted counts):\n")
print(table(combo = a$combo, sex = a$sex))
stopifnot(sum(table(a$combo)) == nrow(a))
stopifnot(sum(a$combo %in% lv[c(2, 5, 6, 8)]) == sum(a$ow == 1),
          sum(a$combo %in% lv[c(3, 5, 7, 8)]) == sum(a$htn == 1),
          sum(a$combo %in% lv[c(4, 6, 7, 8)]) == sum(a$dm == 1))
cat("OK: 8 groups sum to", nrow(a), "and reproduce the counts of each condition.\n")

## ---- 3. Unweighted n and survey-weighted % within each sex and overall ----------------
des <- svydesign(ids = ~psu, strata = ~strata, weights = ~wt, nest = TRUE, data = a)
ds <- list(Men = subset(des, sex == "men"), Women = subset(des, sex == "women"), Total = des)
cell <- function(d, nm) {
  n <- if (nm == "Total") table(a$combo) else table(a$combo[a$sex == tolower(nm)])
  p <- 100 * coef(svymean(~combo, d))
  stopifnot(abs(sum(p) - 100) < 1e-6)
  sprintf("%s (%.1f)", format(as.vector(n), big.mark = ","), p)
}
out <- data.frame(Combination = lv, sapply(names(ds), function(nm) cell(ds[[nm]], nm)), check.names = FALSE)
names(out)[-1] <- paste(names(ds), "n (%)")
cat("\n==== Co-occurrence of overweight/obesity (BMI >= 23 kg/m2), hypertension and diabetes ====\n")
cat("n unweighted; % survey-weighted (hv005) within column\n")
print(out, right = FALSE, row.names = FALSE)
cat("\nWeighted % with any two or more conditions:\n")
for (nm in names(ds)) cat(" ", nm, sprintf("%.1f", 100 * sum(coef(svymean(~combo, ds[[nm]]))[5:8])), "\n")
write.csv(out, file.path(dir_out, "table1_cooccurrence.csv"), row.names = FALSE)
cat("\nWrote table1_cooccurrence.csv\nDone", format(Sys.time()), "\n")
sink()
