# Original R source and public release changes

The research/ directory preserves the actual analysis code used in this project.
It is not a TypeScript implementation or a replacement statistical model.
Only public-release input plumbing, private membership/count removal, and explicit
guards for large/historical runs were added. Formulas, fitting options and statistical
calculations remain in R. The local originals are preserved outside this repository.

| Public source | Origin |
|---|---|
| `research/Eight_Selected_Lmer_Models.R` | Baseline package: Eight_Selected_Lmer_Models.R |
| `research/Recreate_Current_Figures.R` | Baseline package: Recreate_Current_Figures.R |
| `research/master/expanded_lmer/RUN_ALL.R` | Baseline package: master/expanded_lmer/RUN_ALL.R |
| `research/master/expanded_lmer/analysis/Expanded_Lmer_Search.R` | Baseline package: master/expanded_lmer/analysis/Expanded_Lmer_Search.R |
| `research/master/expanded_lmer/analysis/Run_Expanded_Analysis.R` | Baseline package: master/expanded_lmer/analysis/Run_Expanded_Analysis.R |
| `research/master/expanded_lmer/analysis/Finalize_and_Validate.R` | Baseline package: master/expanded_lmer/analysis/Finalize_and_Validate.R |
| `research/master/expanded_lmer/figures/Make_Expanded_Lmer_Figures.R` | Baseline package: master/expanded_lmer/figures/Make_Expanded_Lmer_Figures.R |
| `research/master/expanded_lmer/supplementary/Run_Supplementary_Lmer.R` | Baseline package: master/expanded_lmer/supplementary/Run_Supplementary_Lmer.R |
| `research/master/expanded_lmer/supplementary/Summarize_Supplementary.R` | Baseline package: master/expanded_lmer/supplementary/Summarize_Supplementary.R |
| `research/master/expanded_lmer/extension/analysis/Extended_Selection.R` | Baseline package: master/expanded_lmer/extension/analysis/Extended_Selection.R |
| `research/master/expanded_lmer/extension/analysis/Extended_CV.R` | Baseline package: master/expanded_lmer/extension/analysis/Extended_CV.R |
| `research/rollback/Rollback_01.R` | Rollback 1: Rollback_01.R |
| `research/rollback/Bootstrap_Paired.R` | Rollback 1: Bootstrap_Paired.R |
| `research/rollback/Summarize_Rollback.R` | Rollback 1: Summarize_Rollback.R |
| `research/rollback/Add_Bootstrap_Intervals.R` | Rollback 1: Add_Bootstrap_Intervals.R |
| `research/rollback/Make_Rollback_Figures.R` | Rollback 1: Make_Rollback_Figures.R |
| `research/rollback/Verify_Rollback.R` | Rollback 1: Verify_Rollback.R |
| `research/visualisation/Make_Density_Figures.R` | Figure workflow: Make_Density_Figures.R |
| `research/visualisation/Update_Log_Y_Axes.R` | Figure workflow: Update_Log_Y_Axes.R |
| `research/visualisation/Overlay_Retained_Data.R` | Figure workflow: Overlay_Retained_Data.R |
| `research/visualisation/Broaden_Male_Eosinophils.R` | Figure workflow: Broaden_Male_Eosinophils.R |

## Input changes

- Participant exclusions now come from WBC_EXCLUSION_FILE (one `id` column).
- Frozen sample-size assertions now read WBC_EXPECTED_* variables, instead of
  publishing cohort counts inside code. Missing expectations fail explicitly.
- Host-specific baseline/progress paths now come from WBC_BASELINE_DIR and
  WBC_PROGRESS_DIR. Old data and output paths remain as expected local schemas.
- The definition CSV contains specifications only: fitted BICs, coefficients,
  gaps and unpublished comparisons were omitted.
- The supplementary runner still contains historical decomposed-age models.
  Inspect it before opting in. Those terms are not used by the eight primary models.
- Figure-history scripts expect the earlier saved geometry/curves and the private
  folder layout. They document the actual workflow; they are not run by the demo.
- Source-level sample membership and workstation details have been removed.
- Narrative captions quoting unpublished density-peak values were generalized;
  their statistical calculations were not changed.

## Execution status

All public R files are syntax checked. The synthetic demo executes the actual
Eight_Selected_Lmer_Models.R on invented records, then renders the public figures
in R. The large search, historical scripts and research Rollback 1 are retained
as source; they are not rerun for this public release. Earlier private execution
does not prove every sanitized entry point will run without its required inputs.

The public plotting helper is a small portable companion to the original plotting
scripts. It generates new synthetic figures; it does not reproduce private estimates.
Private audit outputs, participant records, fitted R objects, unpublished figures,
presentation-builder code and historical file backups are intentionally omitted.
