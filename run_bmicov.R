## Sensitivity v: BMI as a covariate (also gives the BMI curves of Figure 2c).
## Fits the model (05_joint_model.R), then runs its post-fit checks (06_post_fit.R).
## Run from the repository folder, after 05a_measurement_qc.R. Takes several hours.
MODEL <- "bmicov"
RUN   <- "full"
source("05_joint_model.R")
source("06_post_fit.R")
rm(MODEL, RUN)
