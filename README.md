# Sex differences in how BMI, blood pressure and glycaemic status are linked in Bangladesh (BDHS 2022)

Analysis code for the paper:

> *Sex differences in how body mass index, blood pressure and glycaemic status are linked among adults in Bangladesh: a Bayesian joint modelling study of the 2022 Demographic and Health Survey.*

The model jointly analyses three outcomes in 13,126 adults aged 18 years or older (6,002 men and 7,124 women) in 674 primary sampling units (PSUs):

| Outcome | Likelihood |
|---|---|
| Body mass index (BMI) | Gaussian on standardised log BMI |
| Blood pressure status (normal, pre-hypertension, hypertension) | Ordinal probit |
| Glycaemic status (normal, impaired fasting glucose, diabetes) | Ordinal probit |

Individual-level residual correlations are estimated separately for men and women. PSU random effects have their own correlation matrix, common to both sexes. The model is written in Stan and fitted through cmdstanr.

## Data (not included)

This repository contains **no survey data**. The DHS Program does not allow its datasets to be redistributed.

1. Register at <https://dhsprogram.com/data/> and request access to the Bangladesh DHS 2022.
2. Download the Household Member (`BDPR81FL.DTA`), Individual (`BDIR81FL.DTA`) and Household (`BDHR81FL.DTA`) recodes in Stata format.
3. Put the three files in one folder and set `dir_data` in `00_config.R` to that folder.

All results are written to `output/` inside the data folder. That folder also holds individual-level derived data, so it must not be shared.

## Software

- R 4.4.2 with haven, labelled, dplyr, survey, posterior, brms, loo, pbivnorm and cmdstanr
- CmdStan 2.40
- Python 3 with numpy, pandas and matplotlib (figures only)
- Node.js with the `docx` package (Word tables only)

## How to run

Run everything from the repository folder, in this order.

| Step | Script | What it does |
|---|---|---|
| 1 | `03_final_data_table1.R` | Defines outcomes and covariates, applies the exclusions, saves the analytic sample |
| 2 | `04_covariates_separate_models.R` | Adds the final covariates; fits three preliminary single-outcome models in brms |
| 3 | `05a_measurement_qc.R` | Checks measurement variation by technician and fieldwork date; saves the data used by the joint model |
| 4 | `run_main.R` | Fits the main joint model |
| 5 | Other `run_*.R` files | Fit the comparison and sensitivity models (table below) |
| 6 | `04b_tables.R`, `10_cooccurrence_table1.R`, `11_table2_pvalues.R` | Survey-weighted descriptive tables |
| 7 | `07_figure_export.R`, `09_standardised_prevalence.R`, `12_figS2_bmi_by_fortnight.R` | Summaries for the figures and Table 3 (`07` needs the main and `bmicov` fits) |
| 8 | `08_vif_check.R`, `12b_fortnight_by_sex.R` | Collinearity check; check that glucose fell over fieldwork similarly in men and women |
| 9 | `python 13_figures.py <output folder>` | Figures 1–3 and S1–S3 |
| 10 | `node 14_word_tables.js <output folder>` | Tables 1–3 and S1–S4 as Word files |

`01_explore_variables.R`, `01b_candidate_covariates.R` and `02_outcomes_sample_flow.R` are the exploratory steps that led to the final definitions. Later scripts do not depend on them. `01b` needs the output of step 1.

Each full model took about 4 to 8 hours on a Windows PC with four parallel chains. To test the setup first, set `RUN <- "pilot"` and source `05_joint_model.R`, which uses 100 random PSUs and short chains. The seed is 2022.

### Models

Every `run_*.R` file calls `05_joint_model.R` (fit) and `06_post_fit.R` (leave-one-out cross-validation and predictive checks) with a different setting.

| File | Model in the paper |
|---|---|
| `run_main.R` | Main model |
| `run_indep.R` | All correlations fixed at zero (joint versus separate models) |
| `run_prior_wide.R` | Sensitivity (i): wider priors |
| `run_nodate.R` | Sensitivity (ii): no fieldwork-date terms |
| `run_untreated.R` | Sensitivity (iii): adults taking no antihypertensive or diabetes medication |
| `run_late.R` | Sensitivity (iv): adults tested from 31 October 2022 |
| `run_bmicov.R` | Sensitivity (v): BMI as a covariate |
| `run_weighted.R` | Sensitivity (vi): survey-weighted pseudo-likelihood |
| `run_glu_mgdl.R` | Sensitivity (vii): glycaemic status from the mg/dL reading |

`joint_model.stan` is a readable copy of the Stan program. `05_joint_model.R` contains the same program and compiles it when it runs.

## Where each result comes from

| Result | Script |
|---|---|
| Table 1 | `04b_tables.R`, `10_cooccurrence_table1.R` |
| Table 2, Table S1 | `04b_tables.R`, `11_table2_pvalues.R` |
| Table 3 | `run_main.R`, `09_standardised_prevalence.R` |
| Table S2 | `run_main.R`, `run_indep.R` |
| Table S3 | `run_main.R` |
| Table S4, Figure 3 | `run_main.R` and the seven sensitivity models |
| Figure 1 | `04b_tables.R` |
| Figure 2, Figure S3 | `run_main.R`, `run_bmicov.R`, `07_figure_export.R` |
| Figure S1 | `03_final_data_table1.R` |
| Figure S2 | `05a_measurement_qc.R`, `12_figS2_bmi_by_fortnight.R` |
| Fall in glucose over fieldwork by sex (Results text) | `12b_fortnight_by_sex.R` |

`14_word_tables.js` also reads `tables/tables_content.json`, a file with the summary estimates of Tables 3 and S2–S4 taken from the logs of the model scripts. It is not included here until the paper is published.

## Licence and citation

The code is released under the MIT licence (see `LICENSE`). If you use it, please cite the paper and this repository: <https://github.com/bishalroy-stat/bdhs2022-bmi-bp-glucose-joint-model>
