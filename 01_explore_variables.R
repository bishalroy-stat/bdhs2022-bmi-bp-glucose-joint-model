## =====================================================================
## Step 1: find and describe biomarker, fasting, medication, weight and
## design variables in BDHS 2022 (PR, IR, HR). Read-only: changes nothing.
## Output is also saved to output/step1_output.txt inside the data folder.
## =====================================================================

pkgs <- c("haven", "dplyr", "labelled")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(haven); library(dplyr); library(labelled)

source("00_config.R")   # sets dir_data and dir_out
dir.create(dir_out, showWarnings = FALSE)
out_file <- file.path(dir_out, "step1_output.txt")
sink(out_file, split = TRUE)

cat("R version:", R.version.string, "\n\n")

pr <- read_dta(file.path(dir_data, "BDPR81FL.DTA"))
ir <- read_dta(file.path(dir_data, "BDIR81FL.DTA"))
hr <- read_dta(file.path(dir_data, "BDHR81FL.DTA"))
names(pr) <- tolower(names(pr)); names(ir) <- tolower(names(ir)); names(hr) <- tolower(names(hr))
cat("Rows x columns -- PR:", dim(pr), " IR:", dim(ir), " HR:", dim(hr), "\n\n")

## ---- 1. Search variable labels by keyword -------------------------------
lab_table <- function(d, file) {
  l <- sapply(d, function(x) { a <- attr(x, "label"); if (is.null(a)) "" else a })
  data.frame(file = file, var = names(d), label = unname(l), stringsAsFactors = FALSE)
}
labs <- rbind(lab_table(pr, "PR"), lab_table(ir, "IR"), lab_table(hr, "HR"))

keys <- c("systolic", "diastolic", "blood pressure", "glucose", "sugar", "fast",
          "eat", "drink", "medic", "insulin", "diabet", "hypert", "height",
          "weight", "body mass", "bmi", "pregnan", "biomarker", "selected",
          "eligib", "result", "consent", "smok", "tobacco", "stratum", "strata",
          "cluster", "psu", "sample weight", "remeasure")
pat <- paste(keys, collapse = "|")
hits <- labs[grepl(pat, labs$label, ignore.case = TRUE), ]
cat("==== 1. Variables whose label matches the keywords (", nrow(hits), ") ====\n")
options(width = 200)
print(hits, row.names = FALSE, right = FALSE)

## ---- 2. Adults 18+ in PR, by sex ----------------------------------------
cat("\n==== 2. PR household members by sex (hv104) and age 18+ (hv105) ====\n")
pr$sex   <- as_factor(pr$hv104)
pr$adult <- !is.na(pr$hv105) & pr$hv105 >= 18 & pr$hv105 < 98
print(table(pr$sex, adult18plus = pr$adult, useNA = "ifany"))
if ("hv103" %in% names(pr)) { cat("\nSlept here last night (hv103), adults 18+:\n"); print(table(pr$sex[pr$adult], as_factor(pr$hv103[pr$adult]), useNA = "ifany")) }

## ---- 3. Describe every PR hit among adults 18+, by sex -------------------
describe <- function(v) {
  x <- pr[[v]][pr$adult]; s <- pr$sex[pr$adult]
  lab <- attr(pr[[v]], "label"); vl <- attr(pr[[v]], "labels")
  cat("\n---", v, ":", ifelse(is.null(lab), "", lab), "---\n")
  if (!is.null(vl) && length(unique(na.omit(x))) <= 30) {
    print(table(as_factor(x), s, useNA = "ifany"))
  } else {
    xn <- as.numeric(x)
    print(do.call(rbind, tapply(xn, s, function(z)
      c(n = length(z), missing = sum(is.na(z)), min = min(z, na.rm = TRUE),
        p50 = median(z, na.rm = TRUE), max = max(z, na.rm = TRUE)))))
    if (!is.null(vl)) { cat("Value labels (special codes):\n"); print(vl) }
  }
}
cat("\n==== 3. PR candidate variables among adults 18+, by sex ====\n")
for (v in hits$var[hits$file == "PR"]) describe(v)

## ---- 4. Design and weight variables --------------------------------------
cat("\n==== 4. Design variables ====\n")
for (v in c("hv005", "hv021", "hv022", "hv023", "hv024", "hv025", "hv270")) {
  if (v %in% names(pr)) cat(v, ":", attr(pr[[v]], "label"), "| distinct values:", length(unique(pr[[v]])), "\n")
}
wvars <- hits$var[hits$file == "PR" & grepl("weight", hits$label, ignore.case = TRUE) &
                  !grepl("kg|measured|body", hits$label, ignore.case = TRUE)]
wvars <- union("hv005", wvars)
cat("\nWeight-like variables tested for being constant within cluster (hv021):\n")
for (w in wvars) if (w %in% names(pr)) {
  sd_in <- pr %>% group_by(hv021) %>% summarise(s = sd(as.numeric(.data[[w]]), na.rm = TRUE), .groups = "drop")
  cat(w, ": clusters =", nrow(sd_in), "| clusters with within-cluster SD > 0 =",
      sum(sd_in$s > 0, na.rm = TRUE), "| nonzero values =", sum(as.numeric(pr[[w]]) > 0, na.rm = TRUE), "\n")
}

## ---- 5. IR and HR: what can be merged ------------------------------------
cat("\n==== 5. IR / HR overview ====\n")
cat("IR women, age range:", range(ir$v012, na.rm = TRUE), "\n")
cat("IR hits:\n"); print(hits[hits$file == "IR", c("var", "label")], row.names = FALSE)
cat("\nHR hits:\n"); print(hits[hits$file == "HR", c("var", "label")], row.names = FALSE)

sink()
cat("\nDone. Log written to:\n", out_file, "\n")
