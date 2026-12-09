# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
if (Sys.getenv("WBC_ALLOW_LARGE_RUN") != "1") stop("Large analysis is opt-in; set WBC_ALLOW_LARGE_RUN=1 after reviewing scope.")
# Reproduce the current primary direct-age analysis and R figures.
# Run from the delivered Expanded_Lmer_Research_Package directory:
# Rscript master/expanded_lmer/RUN_ALL.R
# Requires R and lme4. No automatic installation. Historical W models do not run.
root <- normalizePath(Sys.getenv("GS_PROJECT_ROOT", getwd()),mustWork=TRUE)
Sys.setenv(GS_PROJECT_ROOT=root)
rscript <- file.path(R.home("bin"),"Rscript")
run <- function(rel) {
 status <- system2(rscript,shQuote(file.path(root,rel)))
 if(status != 0) stop("R phase failed: ",rel)
}
run("master/expanded_lmer/analysis/Run_Expanded_Analysis.R")
run("master/expanded_lmer/figures/Make_Expanded_Lmer_Figures.R")
message("Current primary results: ", file.path(Sys.getenv("GS_LMER_OUTPUT", file.path(root, "master/expanded_lmer")), "results/all_selected.csv"))
