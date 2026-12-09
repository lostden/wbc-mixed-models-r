# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Eight primary direct-age models selected from the existing 1,248-fit grid.
# Usage: Rscript Eight_Selected_Lmer_Models.R dataset.csv cohort.csv output_folder
# No person-mean or person-centered age predictors.
# Current numerical results come from the existing native R 4.3.3 / lme4 1.1-35.1 run.
suppressPackageStartupMessages(library(lme4))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Supply the measurement CSV and cohort CSV paths.")
out <- if (length(args) >= 3L) args[3] else "eight_selected_models"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dataset <- read.csv(args[1], stringsAsFactors = FALSE)
cohort <- read.csv(args[2], stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(cohort$id))
j <- match(dataset$id, cohort$id)
stopifnot(!anyNA(j))
dataset$sex <- cohort$sex[j]
dataset$yob <- cohort$yob[j]
excluded <- public_exclusions()
dataset <- dataset[!dataset$id %in% excluded, ]
dataset <- dataset[order(dataset$id,dataset$year,dataset$month), ]
# Birth month is unavailable. Midyear is a documented age convention, not assigned data.
dataset$time <- dataset$year + (dataset$month - 1)/12
dataset$age <- dataset$time - (dataset$yob + 0.5)
dataset$a <- (dataset$age - 50)/10
dataset$b <- (dataset$yob - 1950)/10
dataset$a0 <- dataset$age/10
dataset$id <- factor(dataset$id)
dataset$yob_group <- factor(dataset$yob)
for (cell in c("eosi","lymp","mono","neut")) {
  dataset[[paste0(cell,"_pp")]] <- 100 * dataset[[paste0(cell,"_ratio")]]
}
stopifnot(!anyNA(dataset), nrow(dataset) == public_expected("baseline_records"), nlevels(dataset$id) == public_expected("baseline_people"))
models <- list()

# Female Eosinophils: M027, Cubic; Correlated intercept + age slope.
models[['F_eosi']] <- lmer(eosi_pp ~ a + I(a^2) + I(a^3) + (1 + a | id), data = subset(dataset, sex == 'F'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Female Lymphocytes: M035, Cubic age × birth year; Correlated intercept + age slope.
models[['F_lymp']] <- lmer(lymp_pp ~ (a + I(a^2) + I(a^3)) * b + (1 + a | id), data = subset(dataset, sex == 'F'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Female Monocytes: M003, Cubic; Intercept only.
models[['F_mono']] <- lmer(mono_pp ~ a + I(a^2) + I(a^3) + (1 | id), data = subset(dataset, sex == 'F'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Female Neutrophils: M047, Cubic age × birth year; Uncorrelated intercept + age slope.
models[['F_neut']] <- lmer(neut_pp ~ (a + I(a^2) + I(a^3)) * b + (1 + a || id), data = subset(dataset, sex == 'F'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Male Eosinophils: M037, Linear; Uncorrelated intercept + age slope.
models[['M_eosi']] <- lmer(eosi_pp ~ a + (1 + a || id), data = subset(dataset, sex == 'M'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Male Lymphocytes: M038, Quadratic; Uncorrelated intercept + age slope.
models[['M_lymp']] <- lmer(lymp_pp ~ a + I(a^2) + (1 + a || id), data = subset(dataset, sex == 'M'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Male Monocytes: M038, Quadratic; Uncorrelated intercept + age slope.
models[['M_mono']] <- lmer(mono_pp ~ a + I(a^2) + (1 + a || id), data = subset(dataset, sex == 'M'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

# Male Neutrophils: M038, Quadratic; Uncorrelated intercept + age slope.
models[['M_neut']] <- lmer(neut_pp ~ a + I(a^2) + (1 + a || id), data = subset(dataset, sex == 'M'), REML = FALSE, control=lmerControl(optimizer='bobyqa', optCtrl=list(maxfun=200000)))

audit <- do.call(rbind,lapply(names(models), function(key) {
 f <- models[[key]]
 data.frame(group=key, formula=paste(deparse(formula(f)),collapse=" "),
   n=nobs(f), AIC=AIC(f), BIC=BIC(f), singular=isSingular(f,tol=1e-4),
   convergence_messages=paste(f@optinfo$conv$lme4$messages,collapse="; "))
}))
write.csv(audit,file.path(out,"refitted_eight_model_audit.csv"),row.names=FALSE)
saveRDS(models,file.path(out,"eight_selected_lmer_objects.rds"))
capture.output(sessionInfo(),file=file.path(out,"session_info.txt"))
print(audit)
