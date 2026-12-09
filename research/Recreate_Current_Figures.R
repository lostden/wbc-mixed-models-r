# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Recreate every current graph from the supplied selected lmer fitted objects.
# Run from Expanded_Lmer_Research_Package, with R and lme4 installed.
root <- normalizePath(Sys.getenv("GS_PROJECT_ROOT",getwd()),mustWork=TRUE)
Sys.setenv(GS_PROJECT_ROOT=root)
source(file.path(root,"master/expanded_lmer/figures/Make_Expanded_Lmer_Figures.R"))
