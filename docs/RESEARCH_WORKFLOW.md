# Running the retained research code

The original statistical code is under research/. Public-release changes externalize
participant membership, private counts and workstation paths. This allows inspection
without exposing research data. It does not make private datasets openly available.

## Eight models

The demo is the supported public execution path. For an authorized local dataset, supply
the measurement CSV, cohort CSV, exclusion CSV and verified counts. The measurements
need `id, year, month, eosi_ratio, lymp_ratio, mono_ratio, neut_ratio`; the cohort needs
unique `id, sex, yob`. Exclusions use a single `id` column. An explicitly supplied empty
exclusion file is valid. No additional filtering is done to improve model fit.

Set `WBC_PUBLIC_CONFIG` to the absolute path to `R/release_config.R`,
`WBC_EXCLUSION_FILE` to the private exclusion CSV, `WBC_EXPECTED_BASELINE_RECORDS`
and `WBC_EXPECTED_BASELINE_PEOPLE` to independently verified counts, then run:

```sh
Rscript research/Eight_Selected_Lmer_Models.R measurements.csv cohort.csv private/new-run
```

The primary search retains GS_PROJECT_ROOT, GS_DATA_PATH, GS_COHORT_PATH and
GS_LMER_OUTPUT routing. Set GS_PROJECT_ROOT to the absolute research/ directory and
GS_LMER_OUTPUT to a fresh private output directory. WBC_ALLOW_LARGE_RUN=1 is required
for the full runner. Review the code before launching its 1,248 primary fits and CV.

## Rollback analysis

`research/rollback/Rollback_01.R` preserves the prepare/full/cv phases and helpers.
`Bootstrap_Paired.R` performs paired participant resampling, assigning separate random
effect groups to repeated sampled copies. `Summarize_Rollback.R` compares curves,
contrasts, RMSE/MAE and descriptive R-squared. The uncertainty and figure scripts
consume those results. All visits from a person remain in the same CV fold.

The rollback scripts require the original private baseline/progress layout, named
through WBC_BASELINE_DIR and WBC_PROGRESS_DIR, and expected counts through
WBC_EXPECTED_*. They are preserved research code, not a second automatic demo.
Private flags named early_three/later_eight denote the historical exclusion groups;
their membership is not included. No claim about who made each exclusion is made.
The scripts source Rollback_01.R from the run directory, matching the original workflow.
Copy the retained rollback scripts into a new authorized run directory when using them.

## Historical scope

The extension/ code is historical decomposed-age analysis and requires
WBC_RUN_HISTORICAL=1. The supplementary runner contains pooled, random-curvature
and historical models; inspect its scope before setting WBC_ALLOW_LARGE_RUN=1.
Neither is called by scripts/run_demo.R. The current primary definitions use age directly.

## Reproducibility

Use a new output directory for each run. Preserve sessionInfo(), package versions,
warnings, failures and convergence/singularity/rank checks. Never assume regenerating
R outputs updates slides or workbooks. Never commit raw records, model objects,
participant-level predictions, fold assignments or private exclusion lists.
