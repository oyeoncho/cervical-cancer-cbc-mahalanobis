# Revised CBC D public analysis

Keep `public_analysis.R` and all CSV files together. From that folder, run:

```sh
Rscript public_analysis.R
```

R and the `survival` package are required. Outputs are written to
`results/paper_analysis/`. The script uses 1,000 successful bootstrap draws.

The four original public CSVs and `data_dictionary_eng.xlsx` match the
previous GitHub release. The two `NHANES_reference_group_*.csv` files
contain aggregate reference statistics, including group sizes, mean
vectors, standard deviations and covariance matrices. They contain
no participant-level NHANES records.

## What the script reproduces

| Manuscript location | Analysis |
| --- | --- |
| Table 2 and Figure 2 | Adjusted Cox HRs, Schoenfeld residual tests and time-specific HRs |
| Tables 3–4 and Figure S1 | Bootstrap AUC and Brier scores and out-of-bag calibration |
| Tables S1–S2 | CBC reference summaries and week-specific D associations |
| Tables S4–S8 | Comparison with individual CBC variables, D-only AUC, exploratory cutoff, same-draw minimum-Hb and alternative-reference/component sensitivities |
| Figure S2 | Baseline-D ROC and cutoff distribution |
| Figure S3 | Cutoff-based Kaplan–Meier curves and adjusted HRs |
| Table S10 | Additional EQD2 and duration adjustment in the time-varying model |
| Table S13 | Time-varying OS using age-specific NHANES reference distributions |
| Table S11 | Time-varying OS HRs using eight-component D and six-component D after omitting MPV and RDW |

Table S11 is written to `time_hr_OS_MPV_RDW_sensitivity.csv`. Both models
use the same patients and covariates, with HRs per cohort SD of each D definition.

Table S13 is written to `time_hr_OS_age_specific_reference.csv`. Each patient
is scored against the corresponding age-band reference and the Cox model
uses the full cohort and the Figure 2 adjustment set.

Table 1 recurrence patterns, the exact initiation and cohort restrictions
in Tables 5 and S12, treatment era and radiotherapy field adjustment
(Table S9), the cutoff validation in Table S3, and the lymphocyte-slope
landmark analysis (Table S10) depend on institutional records. Delivered
EQD2 and duration sensitivity is reproducible from the public data.

## Optional temporal prediction validation

With authorized access to the institutional linkage, set
`CBC_TEMPORAL_ERA_FILE` to a CSV with one `study_id` and `era`
(`2001-2012` or `2013-2024`) per public analysis patient. Retain the
institutional linkage row order to reproduce the seeded bootstrap draws.
The script fits models in the earlier era, holds them fixed, and scores
and resamples the later era. Outputs are `temporal_validation.csv`
and `temporal_validation_delta.csv`, covering the prediction comparisons
in Table S3. The patient-level mapping is held by the institution.

Figure S2 output covers the baseline ROC and cutoff distribution. The
weekly ROC comparisons in the supplementary figure are outside this script.

In the NHANES files, use `reference` and `age_band` to identify a
reference group. `feature` identifies the CBC variable and covariance
row. The remaining covariance columns identify the corresponding
CBC variable on the other matrix axis.
