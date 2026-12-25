## =====================================================================
## Step 1b: check candidate extra covariates in PR/HR (both sexes).
## Needs output/analysis_data.rds from step 3 (run step 3 first).
## Output -> output/step1b_output.txt
## =====================================================================
for (p in c("haven", "dplyr")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(haven); library(dplyr)
source("00_config.R")   # sets dir_data and dir_out
sink(file.path(dir_out, "step1b_output.txt"), split = TRUE)
options(width = 160)
options(error = function() { cat("\n*** SCRIPT STOPPED WITH AN ERROR: ", geterrmessage(), "\n"); while (sink.number() > 0) sink() })

pr <- read_dta(file.path(dir_data, "BDPR81FL.DTA")); names(pr) <- tolower(names(pr))
hr <- read_dta(file.path(dir_data, "BDHR81FL.DTA")); names(hr) <- tolower(names(hr))
a  <- readRDS(file.path(dir_out, "analysis_data.rds"))

## 1. Search labels in PR and HR
labs <- function(d, f) data.frame(file = f, var = names(d),
  label = sapply(d, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else l }), row.names = NULL)
L <- rbind(labs(pr, "PR"), labs(hr, "HR"))
pat <- "relig|fuel|cook|head|members|month of interview|month of|season|electric|years of education|education in single|media|newspaper|radio|television|internet|mobile|occupation|work|arm circ|exercis|caffeine|smoked any|eaten anything|specialist|team|interviewer|household size|de jure|usual resident"
cat("==== 1. Candidate variables by label ====\n")
print(L[grepl(pat, L$label, ignore.case = TRUE) & !grepl("^na - ", L$label), ], row.names = FALSE, right = FALSE)

## 2. Merge chosen candidates onto the analytic sample and tabulate by sex
cand_pr <- intersect(c("hv009", "hv101", "hv108", "hv006", "hv219", "hv220", "hv226", "hv206",
                       "wbp3", "wbp4", "wbp5", "wbp6", "wbp7", "mbp3", "mbp4", "mbp5", "mbp6", "mbp7",
                       "sb216", "sb316", "sb266t", "sb366t"), names(pr))
rel <- L$var[L$file == "PR" & grepl("relig", L$label, ignore.case = TRUE)]
cand_pr <- unique(c(cand_pr, rel))
m <- pr[, c("hhid", "hvidx", cand_pr)]
x <- a %>% left_join(m, by = c("hhid", "hvidx"))
cat("\nMatched", sum(!is.na(x[[cand_pr[1]]])), "of", nrow(a), "analytic adults\n")
cat("\n==== 2. Candidates in the analytic sample, by sex ====\n")
for (v in cand_pr) {
  cat("\n---", v, ":", attr(pr[[v]], "label"), "---\n")
  z <- x[[v]]
  if (!is.null(attr(z, "labels")) && length(unique(na.omit(z))) <= 25) print(table(as_factor(z), x$sex, useNA = "ifany"))
  else print(do.call(rbind, tapply(as.numeric(zap_labels(z)), x$sex, function(k)
    c(n_nonmissing = sum(!is.na(k)), min = suppressWarnings(min(k, na.rm = TRUE)), p50 = median(k, na.rm = TRUE),
      max = suppressWarnings(max(k, na.rm = TRUE)), distinct = length(unique(na.omit(k)))))))
}
## 3. How do biomarker specialists relate to PSUs?
sp <- ifelse(x$female, as.numeric(zap_labels(x$sb216)), as.numeric(zap_labels(x$sb316)))
cat("\n==== 3. Biomarker specialists ====\nDistinct specialists:", length(unique(na.omit(sp))), "\n")
cat("PSUs per specialist (summary):\n"); print(summary(as.vector(tapply(x$psu, sp, function(k) length(unique(k))))))
cat("Specialists per PSU (summary):\n"); print(summary(as.vector(tapply(sp, x$psu, function(k) length(unique(na.omit(k)))))))
sink()
cat("\nDone. Log: output/step1b_output.txt\n")
