# Cardiac device-measured atrial fibrillation burden, duration, and clinical outcomes

Data and code for the systematic review

> **Cardiac Device-Measured Atrial Fibrillation Burden, Duration, and Clinical Outcomes: A Systematic Review With an Exploratory Dose-Response Meta-Analysis**

The protocol is registered in PROSPERO (CRD420261404410). The reference of the article will be added here when it is published.

## What is here

| Path | Content |
|---|---|
| `data/` | The data taken from the published reports that enter the pooled analyses: one row per cohort and category of AF burden or duration. The columns are described in [`data/README.md`](data/README.md). |
| `code/pooled_analysis/` | R code of the exploratory pooled (dose-response) analyses of stroke or thromboembolism and of all-cause mortality, with their restrictions, leave-one-out, subgroup and other sensitivity analyses. |
| `output/pooled_analysis/` | The files that the code writes: tables as CSV and one console log per script. |
| `docs/reported_numbers.csv` | For 85 values printed in the article and its Supplement: the output file, the row and the columns that each value comes from. |

Not in this release: the code of the Bayesian models described in the Supplement, and the scripts that draw Figures 1 and 2. The full texts of the included studies and the files exported from the bibliographic databases are not redistributed.

## How to run

1. Install R and the packages `readxl`, `metafor` and `dosresmeta`.
2. Open `AF-Burden.Rproj` in RStudio, or start R in the folder that holds `run_all.R`.
3. Run `source("run_all.R")`.

The run takes a few minutes. It writes its results to `output/pooled_analysis/`; files already there are first moved to `output/pooled_analysis/_previous_run_<time>/`. The data files are read and never changed.

The analyses of the article were run in R 4.5.2 with metafor 5.0.1, dosresmeta 2.2.0 and readxl 1.5.0. Each run records its own versions in `output/pooled_analysis/c12_versions.csv`. The files in `output/pooled_analysis/` of this repository come from a run of this code on 22 December 2026 with those versions; each console log prints the md5 of the scripts and data files it used.

### What the code checks before it reports anything

- **Input files.** The md5 of every data file and helper script is compared with the value stored in the code. A file that differs stops the run.
- **Gate.** The pools of the original cohorts are estimated first and compared with the estimates obtained before the cohorts of the October 2026 update were added: hazard ratio 1.076 (95% CI 0.954 to 1.213) for stroke without ARTESIA, 1.060 (0.960 to 1.170) for stroke with ARTESIA, and 1.055 (0.969 to 1.148) for all-cause mortality. If these are not reproduced to three decimals, the run stops.
- **Controls.** Several scripts also compare their results with the files of an earlier run. Those files are not distributed, so these controls are reported as `SKIPPED`. Four controls of internal consistency report `PASS`. One informational control in `c14_stroke_sens.R` compares four results of the original cohorts with values printed in an earlier version of the Supplement and reports `DIFF`; as the script notes, it is reported and not interpreted. A run therefore ends with `4 PASS, 1 DIFF, 27 SKIPPED`. A `DIFF` does not stop the run.

## The scripts

`run_all.R` calls `code/pooled_analysis/c00_run_all.R`, which runs the scripts below in order (there is no `c10`).

| Script | What it does |
|---|---|
| `c01_reported_cells.R` | Slope of each cohort and the pooled estimates of each set of cohorts |
| `c02_stratification_by_family.R` | Cohorts and pools by kind of AF measure (percentage of time, duration); post hoc and descriptive |
| `c03_heterogeneity_table.R` | Heterogeneity and prediction intervals, per 10 percentage points |
| `c04_mortality_sensitivities.R` | Sensitivity analyses of the mortality pool |
| `c05_peigh_jaccep_sensitivity.R` | Post hoc sensitivity analysis in which Peigh 2024 (JACC EP) takes the place of Kaplan 2019 |
| `c06_subgroup_refits.R` | Subgroups: AF type, CHA2DS2-VASc score and kind of monitoring |
| `c07_count_based_covariance.R` | Pools with the Greenland-Longnecker covariance computed from the published counts |
| `c08_onestage_verification.R` | One-stage model, run as a verification record beside the two-stage results |
| `c09_coordinate_specification_curve.R` | Pooled estimates across alternative sets of assigned percentages |
| `c11_goodness_of_fit.R` | Goodness of fit of the linear model in each cohort |
| `c12_session_versions.R` | Software versions of the run |
| `c13_tier_root_checks.R` | Solution of the Paule-Mandel equation in the model with kind of monitoring as moderator |
| `c14_stroke_sens.R` | Restrictions and leave-one-out analyses of the stroke pool |
| `c15_post_hoc_additions.R` | Post hoc variants of the updated pools |

Helper files: `c_common.R` and `b_common.R` (reading the data, first-stage and second-stage estimators), `stage1_router.R` (how the covariance of each cohort's estimates is obtained in the first stage), `reml_tau2_max.R` (restricted maximum likelihood estimate of the between-cohort variance) and `c_pins.R` (md5 of the input files).

The scripts are those used for the article. For this repository the file paths were changed to this layout, and internal working notes were removed from comments, labels and messages.

## Terms used in the code and in the output files

| Term | Meaning |
|---|---|
| `old` roster, pools `A`, `B`, `M` | The original cohorts: stroke without ARTESIA (5 cohorts), stroke with ARTESIA (6) and all-cause mortality (3) |
| `new` roster, pools `A+`, `B+`, `M+` | The same pools with the cohorts added in the October 2026 update: Luo 2025 (stroke and mortality) and Al-Gibbawi 2021 (stroke), giving 7, 8 and 4 cohorts |
| assigned percentage, coordinate | The percentage of time in AF assigned to each category of a cohort |
| anchor | The percentage of time in AF at which a pooled estimate is expressed, against no AF: 6.6% for stroke and 11.4% for mortality |
| PM | Paule-Mandel estimator of the between-cohort variance, obtained here by direct solution of its estimating equation |
| HK, HKSJ, `knha` | Hartung-Knapp (Hartung-Knapp-Sidik-Jonkman) confidence interval |
| GL | Greenland-Longnecker covariance of the estimates of one cohort |
| `SENS-01`, `SENS-02`, ... | Number of the analysis in the list of registered sensitivity analyses |
| Tier 1, Tier 2 | Kind of monitoring: continuous monitoring by an implanted device (1) or other monitoring (2) |

For Rosman 2026 the data file stores the assigned percentages 5, 25, 60 and 92. The code replaces them with the midpoints of the published bands (15, 45, 75 and 95) before the analyses; the gate described above runs on the stored values.

## Authors

The contributions of each author are given in the article and its Supplement.

## Licence

The code is released under the MIT License ([`LICENSE`](LICENSE)). The files in `data/` and `docs/` are released under the Creative Commons Attribution 4.0 International License ([`LICENSE-DATA.md`](LICENSE-DATA.md)).

## Questions

Please open an issue in this repository.
