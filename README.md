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
| Table S11 | Time-varying OS HRs using eight-component D and six-component D after omitting MPV and RDW |

Table S11 is written to `time_hr_OS_MPV_RDW_sensitivity.csv`. Both models
use the same patients and covariates, with HRs per cohort SD of each D definition.

The clinical sensitivity using delivered EQD2 and duration in Table 5
is also reproduced. Table 1 recurrence patterns, exact initiation-based
endpoints, temporal validation (Table S3), era and treatment field
(Table S9), and the slope-adjusted landmark analysis (Table S10) require
additional institutional data. The original Figure S2 comparison among
weekly ROC curves is outside this script.

In the NHANES files, use `reference` and `age_band` to identify a
reference group. `feature` identifies the CBC variable and covariance
row. The remaining covariance columns identify the corresponding
CBC variable on the other matrix axis.
