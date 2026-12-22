# Data

Every file holds values taken or derived from the published reports of the included cohorts. One row is one category of AF burden or duration in one cohort, for one outcome.

| File | Rows | Columns | Content |
|---|---|---|---|
| `stroke_original_cohorts.xlsx` | 25 | 24 | Stroke outcome, original cohorts (sheet `df_is_pure`) |
| `mortality_original_cohorts.xlsx` | 9 | 22 | All-cause mortality, original cohorts (sheet `df_mort_pure`) |
| `added_cohorts.csv` | 21 | 29 | Both outcomes, cohorts added in the October 2026 update, with the alternative estimates used in sensitivity analyses |
| `chew_2022_death_counts.csv` | 3 | 6 | Participants and deaths by category in Chew 2022, used by `c07_count_based_covariance.R` |

## Cohorts

| File | Cohort (`study_id`) | Label | Outcome | Rows | Monitoring | Tier | `dosresmeta_type` |
|---|---|---|---|---|---|---|---|
| `stroke_original_cohorts.xlsx` | `Kaplan-2019` | Kaplan et al. 2019 | `is` | 3 | CIED | 1 | `ci` |
| `stroke_original_cohorts.xlsx` | `Go-Kaiser-2018` | Go et al. 2018 (KP-RHYTHM) | `is` | 2 | Patch-14d | 2 | `ci` |
| `stroke_original_cohorts.xlsx` | `Van-Gelder-2017` | Van Gelder et al. 2017 (ASSERT) | `is` | 4 | CIED | 1 | `ci` |
| `stroke_original_cohorts.xlsx` | `Rosman-2026` | Rosman et al. 2026 (VHA + UNC) | `is` | 4 | CIED | 1 | `ci` |
| `stroke_original_cohorts.xlsx` | `Boriani-2014` | Boriani et al. 2014 (SOS-AF) | `is` | 6 | CIED | 1 | `ir` |
| `stroke_original_cohorts.xlsx` | `ARTESIA-2024` | McIntyre-ARTESIA burden substudy | `is` | 3 | CIED | 1 | `ci` |
| `stroke_original_cohorts.xlsx` | `Park-Samsung-2021` | Park et al. 2021 (Samsung) | `is` | 3 | CIED | 1 | `ci` |
| `mortality_original_cohorts.xlsx` | `Chew-2022` | Chew et al. 2022 (Circ Arrhythm Electrophysiol) | `mort` | 3 | CIED | 1 |  |
| `mortality_original_cohorts.xlsx` | `Peigh-Circ-2024` | Peigh et al. 2024 (Circulation) | `mort` | 4 | CIED | 1 |  |
| `mortality_original_cohorts.xlsx` | `CASTLE-AF-2021` | CASTLE-AF burden (Brachmann 2021) baseline | `mort` | 2 | CIED | 1 |  |
| `added_cohorts.csv` | `Luo-2025` | Luo J et al. 2025 (J Am Heart Assoc 14:e039547; NOAFCAMI-China) | `is` | 6 | CEM-inpatient-ECG | 2 | `ci` |
| `added_cohorts.csv` | `Luo-2025` | Luo J et al. 2025 (J Am Heart Assoc 14:e039547; NOAFCAMI-China) | `mort` | 6 | CEM-inpatient-ECG | 2 | `ci` |
| `added_cohorts.csv` | `Al-Gibbawi-2021` | Al-Gibbawi M et al. 2021 (Heart Rhythm 18:338-346) | `is` | 3 | CIED | 1 | `ci` |
| `added_cohorts.csv` | `Luo-J-2021` | Luo J et al. 2021 (Europace 23:196-204; NOAFCAMI-SH) | `is` | 3 | CEM-inpatient-ECG | 2 | `ci` |
| `added_cohorts.csv` | `Luo-J-2021` | Luo J et al. 2021 (Europace 23:196-204; NOAFCAMI-SH) | `mort` | 3 | CEM-inpatient-ECG | 2 | `ci` |

Rows without an estimate (the two non-reference rows of `Park-Samsung-2021`) do not enter any analysis: the code keeps only cohorts with complete estimates.

For `Rosman-2026` the file stores the assigned percentages 5, 25, 60 and 92; the code replaces them with 15, 45, 75 and 95 before the analyses (see the main README).

## Columns

| Column | Meaning |
|---|---|
| `row_id` | Identifier of the row (`added_cohorts.csv` only) |
| `study_id` | Identifier of the cohort, as used in the code |
| `study_label` | First author, year, and the study name or the journal |
| `publication_year` | Year of publication |
| `outcome_family` | `is`: the stroke outcome of the article (stroke or thromboembolism). `mort`: all-cause mortality |
| `analysis_role` | Which analysis the row serves (`added_cohorts.csv` only). `primary`: the updated pools. `tableS7`: estimates with the alternative adjustment set of Supplemental Table S7 of Luo 2025. `per10`: the estimate per 10 percentage points reported by Luo 2025. `luoj2021`: Luo 2021, used only in place of Luo 2025 in a sensitivity analysis |
| `n_total` | Participants in the cohort |
| `n_events` | Events in the cohort, where recorded |
| `dose_category_label` | Category of AF burden or duration, as analysed |
| `dose_midpoint_pct` | Percentage of time in AF assigned to the category (the dose of the dose-response model); 0 for a reference category without AF |
| `coordinate_status` | How the percentage in `dose_midpoint_pct` was obtained (`added_cohorts.csv` only) |
| `dose_reference_indicator` | 1 for the reference category of the cohort, 0 for the others |
| `arm_n_total` | Participants in the category, where reported |
| `arm_n_events` | Events in the category, where reported |
| `HR_reported` | Relative effect of the category against the reference category (1 for the reference). A hazard ratio where the report gives one; otherwise a ratio computed from the published counts or rates |
| `HR_ci_lower` | Lower limit of the 95% confidence interval |
| `HR_ci_upper` | Upper limit of the 95% confidence interval |
| `log_HR` | Natural logarithm of `HR_reported` (files of the original cohorts; for the added cohorts the code computes it) |
| `log_se` | Standard error of `log_HR`: (ln upper limit - ln lower limit) / 3.92 |
| `effect_basis` | `hr_ci`: hazard ratio and interval as reported. `crude_rr_from_counts`: crude risk ratio computed from counts (`added_cohorts.csv` only) |
| `adjustment_intensity` | Ordinal code for the extent of adjustment of the estimate; 0 = unadjusted. The variables are listed in `adjustment_set` |
| `adjustment_set` | Variables for which the estimate is adjusted, separated by semicolons |
| `monitoring_method` | How AF was monitored: `CIED`, `Patch-14d` or `CEM-inpatient-ECG` |
| `monitoring_intensity_tier` | Kind of monitoring, as used in the subgroup analysis. 1: continuous monitoring by an implanted cardiac device (`CIED`). 2: other monitoring (`Patch-14d`, a 14-day patch; `CEM-inpatient-ECG`, continuous ECG monitoring in hospital) |
| `follow_up_months_median` | Median follow-up in months, where recorded |
| `study_design` | Design of the study |
| `notes` | Remarks on the source and on how the values were obtained (`added_cohorts.csv` only) |
| `arm_person_years` | Person-years in the category, for the cohorts analysed as incidence rates |
| `dosresmeta_type` | Kind of data, as defined by the `dosresmeta` package and used for the covariance of the estimates of one cohort: `ci` cumulative incidence, `ir` incidence rate |
| `source_page` | Page, table or figure of the report (`added_cohorts.csv` only) |
| `value_status` | Whether the values are reported in the source or derived from it (`added_cohorts.csv` only) |
| `category_order` | Order of the category, 0 = reference (`chew_2022_death_counts.csv`) |
| `category_label` | Category of AF burden (`chew_2022_death_counts.csv`) |
| `N` | Participants in the category (`chew_2022_death_counts.csv`) |
| `deaths` | Deaths in the category (`chew_2022_death_counts.csv`) |
| `source_locator` | Where the counts are in the report (`chew_2022_death_counts.csv`) |

Empty cells mean that the value is not reported in the source or does not apply to the row (for example, the confidence limits of a reference category).
