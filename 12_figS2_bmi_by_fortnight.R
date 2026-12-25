## =============================================================================
## 12_figS2_bmi_by_fortnight.R  -  mean BMI with 95% CI by fieldwork fortnight, for Figure S2 panel b.
## Run time: a few seconds. Reads analysis_data_step5.rds only; fits no model.
## Same fortnights and sample as section 4 of 05a_measurement_qc.R (adults with a test date); unweighted.
## Output: step12_figS2_bmi_output.txt and figS2_bmi_by_fortnight.csv (output folder).
## =============================================================================
suppressPackageStartupMessages(library(dplyr))
source("00_config.R")   # sets dir_data and dir_out
while (sink.number() > 0) sink()
sink(file.path(dir_out, "step12_figS2_bmi_output.txt"), split = TRUE)
options(error = function() { cat("\nERROR:", geterrmessage(), "\n"); while (sink.number() > 0) sink() }, width = 200)
cat("Script version 2026-12-23a | started", format(Sys.time()), "\n")
a <- readRDS(file.path(dir_out, "analysis_data_step5.rds"))
stopifnot("test_date" %in% names(a), "bmi" %in% names(a))
cat("Adults:", nrow(a), "| with a test date:", sum(!is.na(a$test_date)), "\n")
tp <- a %>% filter(!is.na(test_date)) %>%
  mutate(fortnight = as.Date(cut(test_date, "2 weeks"))) %>% group_by(fortnight) %>%
  summarise(n = n(), bmi_mean = mean(bmi), bmi_sd = sd(bmi), .groups = "drop") %>%
  mutate(se = bmi_sd / sqrt(n), tq = qt(0.975, n - 1),
         bmi_lo = bmi_mean - tq * se, bmi_hi = bmi_mean + tq * se) %>%
  mutate(across(c(bmi_mean, bmi_sd, bmi_lo, bmi_hi), ~ round(.x, 3))) %>%
  select(fortnight, n, bmi_mean, bmi_sd, bmi_lo, bmi_hi)
cat("\nMean BMI by fieldwork fortnight (unweighted; t-based 95% CI):\n")
print(as.data.frame(tp), row.names = FALSE)
cat("Check: n sums to", sum(tp$n), "(should equal adults with a test date, 13,114 in the 05a log)\n")
write.csv(tp, file.path(dir_out, "figS2_bmi_by_fortnight.csv"), row.names = FALSE)
cat("\nWrote figS2_bmi_by_fortnight.csv\nDone", format(Sys.time()), "\n")
sink()
