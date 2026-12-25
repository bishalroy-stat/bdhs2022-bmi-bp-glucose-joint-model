## Sensitivity ii: no fieldwork-date terms; longer chains because mixing is slow.
## Fits the model (05_joint_model.R), then runs its post-fit checks (06_post_fit.R).
## Run from the repository folder, after 05a_measurement_qc.R. Takes several hours.
MODEL <- "nodate"
RUN   <- "full"
ITER  <- c(2000, 4000)   # warm-up and sampling iterations per chain
source("05_joint_model.R")
source("06_post_fit.R")
rm(MODEL, RUN, ITER)
