## Paths used by every script. Edit dir_data, then run the scripts from the repository folder.
## dir_data must contain BDPR81FL.DTA, BDIR81FL.DTA and BDHR81FL.DTA (Bangladesh DHS 2022, Stata format),
## obtained from the DHS Program. The survey data are not part of this repository.
dir_data <- "path/to/bdhs2022"
dir_out  <- file.path(dir_data, "output")   # logs, tables, fitted models; keep out of version control
if (!dir.exists(dir_data)) stop("Set dir_data in 00_config.R to the folder with the BDHS 2022 files.")
dir.create(dir_out, showWarnings = FALSE)
