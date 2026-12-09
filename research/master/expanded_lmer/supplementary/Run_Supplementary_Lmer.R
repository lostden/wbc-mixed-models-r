# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
if (Sys.getenv("WBC_ALLOW_LARGE_RUN") != "1") stop("Large analysis is opt-in; set WBC_ALLOW_LARGE_RUN=1 after reviewing scope.")
# Supplementary, prespecified lmer comparisons for Generation Scotland.
# These 56 fits were supplementary to the original 1,248-fit grid. The 32
# sex-specific fits were subsequently incorporated into the expanded 1,328-
# candidate analysis; the 24 pooled fits remain diagnostic comparisons.
# Run from the project root, or set GS_PROJECT_ROOT and GS_SUPPLEMENT_OUT.
options(stringsAsFactors=FALSE, width=160)
suppressPackageStartupMessages(library(lme4))
ROOT <- Sys.getenv("GS_PROJECT_ROOT", getwd())
CORE <- Sys.getenv("GS_LMER_OUTPUT",file.path(ROOT,"master/expanded_lmer"))
OUT <- Sys.getenv("GS_SUPPLEMENT_OUT", file.path(CORE,"supplementary/output"))
RESUME <- tolower(Sys.getenv("GS_SUPPLEMENT_RESUME","false")) %in% c("1","true","yes")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(Sys.getenv("GS_DATA_PATH",file.path(ROOT,"tmp/weekly2/data/dataset.csv")))
cohort <- read.csv(Sys.getenv("GS_COHORT_PATH",file.path(ROOT,"upload/cohort[1].csv")))
stopifnot(!anyDuplicated(cohort$id))
ix <- match(d$id, cohort$id)
d$sex <- factor(cohort$sex[ix], levels=c("F","M"))
d$yob <- cohort$yob[ix]
exclusions <- public_exclusions()
d <- d[!d$id %in% exclusions,]
d <- d[order(d$id,d$year,d$month),]
d$id <- factor(d$id)
d$time <- d$year+(d$month-1)/12
d$age <- d$time-d$yob-0.5
d$a <- (d$age-50)/10
d$a0 <- d$age/10
d$b <- (d$yob-1950)/10
d$Y <- factor(d$yob)
d$yob_sex <- interaction(d$yob,d$sex, drop=TRUE)
d$person_mean_age <- ave(d$age,d$id,FUN=mean)
d$age_within <- (d$age-d$person_mean_age)/10
d$age_mean <- (d$person_mean_age-50)/10
stopifnot(nrow(d)==public_expected("baseline_records"),nlevels(d$id)==public_expected("baseline_people"),!anyNA(d$sex),!anyNA(d$yob))
cells <- c("eosi","lymp","mono","neut")
for(cell in cells) d[[paste0(cell,"_ratio_pp")]] <- 100*d[[paste0(cell,"_ratio")]]
write.csv(data.frame(variable=c("response","age","a","a0","b","Y","yob_sex","age_within","age_mean"),
 definition=c("100 * cell_ratio; units are percentage points", "year + (month - 1)/12 - yob - 0.5; midyear birthday convention", "(age - 50)/10", "age/10; raw-age zero retained", "(yob - 1950)/10", "factor(yob)", "interaction(yob, sex, drop=TRUE)", "(age - person_mean_age)/10", "(person_mean_age - 50)/10")),file.path(OUT,"variable_definitions.csv"),row.names=FALSE)

specs <- list()
add <- function(group, cell, model, rhs, note) {
 specs[[length(specs)+1L]] <<- list(group=group,cell=cell,model=model,
   formula=paste0(cell,"_ratio_pp ~ ",rhs),note=note)
}
for(cell in cells) {
 add("Pooled",cell,"pooled_sex_Yuncor_centered","a + (1+a|sex) + (1+a||yob_sex) + (1+a|id)",
   "Professor's pooled example with uncorrelated cohort-within-sex effects; age centered at 50 changes the cohort covariance constraint. Only two sex levels.")
 add("Pooled",cell,"pooled_sex_Ycor_centered","a + (1+a|sex) + (1+a|yob_sex) + (1+a|id)",
   "Professor's correlated pooled example; centering and decade rescaling preserve the unconstrained correlated model family. Only two sex levels.")
 add("Pooled",cell,"pooled_sex_Yuncor_rawzero","a0 + (1+a0|sex) + (1+a0||yob_sex) + (1+a0|id)",
   "Equivalent to professor's raw-age uncorrelated example up to nonzero scaling, with zero retained at birth. Only two sex levels.")
 add("Pooled",cell,"pooled_sex_Ycor_rawzero","a0 + (1+a0|sex) + (1+a0|yob_sex) + (1+a0|id)",
   "Equivalent to professor's raw-age correlated example up to nonzero scaling; should match centered correlated likelihood numerically. Only two sex levels.")
 add("Pooled",cell,"pooled_fixedsex_age","a*sex + (1+a|id)",
   "Sex as a fixed effect with sex-specific intercept and age slope, a more interpretable benchmark for two sex categories.")
 add("Pooled",cell,"pooled_fixedsex_age_yob","(a+b)*sex + (1+a|id)",
   "Sex-specific fixed age and birth-year slopes; includes sex main effect and age:sex and yob:sex interactions, not an age:yob interaction.")
}
for(sex in c("F","M")) for(cell in cells) {
 add(sex,cell,"within_between_additive","age_within + age_mean + b + (1+age_within|id)",
   "Within-participant age change separated from between-participant average age; observed follow-up and cohort are still associated, and no causal aging claim is identified.")
 add(sex,cell,"within_between_interaction","age_within*age_mean + b + (1+age_within|id)",
   "Within-person age slope may differ with participant's average observed age. Person-specific centering defines a different random-effect model from global age centering.")
}
for(sex in c("F","M")) for(cell in cells) {
 add(sex,cell,"random_quadratic_correlated","a + I(a^2) + I(a^3) + b + (1+a+I(a^2)|id)",
   "Random intercept, linear age slope, and quadratic age coefficient with all covariances; short individual follow-up can make this weakly identified.")
 add(sex,cell,"random_quadratic_uncorrelated","a + I(a^2) + I(a^3) + b + (1+a+I(a^2)||id)",
   "Random intercept, linear age slope, and quadratic age coefficient constrained pairwise uncorrelated at age 50; depends on centering convention.")
}
spec_frame <- do.call(rbind,lapply(specs,as.data.frame))
write.csv(spec_frame,file.path(OUT,"supplementary_specifications.csv"),row.names=FALSE)

ctl <- lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=100000),calc.derivs=TRUE)
results <- list(); coefficients <- list(); variances <- list()
for(k in seq_along(specs)) {
 s <- specs[[k]]; key <- paste(s$group,s$cell,s$model,sep="__")
 checkpoint <- file.path(OUT,paste0(key,".rds"))
 cat(format(Sys.time()),k,"/",length(specs),key,"\n");flush.console()
 if(RESUME && file.exists(checkpoint)) {
   z <- readRDS(checkpoint)
 } else {
   dd <- if(s$group=="Pooled") d else droplevels(d[d$sex==s$group,])
   warnings <- messages <- character(); start <- proc.time()[3]
   fit <- tryCatch(withCallingHandlers(lmer(as.formula(s$formula),data=dd,REML=FALSE,control=ctl),
     warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")},
     message=function(m){messages<<-c(messages,conditionMessage(m));invokeRestart("muffleMessage")}),error=function(e)e)
   elapsed <- unname(proc.time()[3]-start)
   error <- inherits(fit,"error")
   conv <- if(error) NA_character_ else paste(unlist(fit@optinfo$conv$lme4$messages),collapse=" | ")
   optimizer_code <- if(error) NA_character_ else paste(fit@optinfo$conv$opt,collapse=";")
   gradient <- if(error) NA_real_ else tryCatch(max(abs(fit@optinfo$derivs$gradient)),error=function(e) NA_real_)
   scaled_gradient <- if(error) NA_real_ else tryCatch(max(abs(solve(chol(fit@optinfo$derivs$Hessian),fit@optinfo$derivs$gradient))),error=function(e) NA_real_)
   drop_cols <- if(error) NA_character_ else paste(names(fixef(fit,add.dropped=TRUE))[is.na(fixef(fit,add.dropped=TRUE))],collapse=";")
   rr <- data.frame(group=s$group,cell=s$cell,model=s$model,formula=s$formula,
     exact_lmer_call=paste0("lmer(",s$formula,", data = ",if(s$group=="Pooled") "analysis_data" else paste0("subset(analysis_data, sex == '",s$group,"')"),", REML = FALSE)"),
     n=nrow(dd),participants=nlevels(dd$id),sex_levels=nlevels(dd$sex),yob_levels=nlevels(dd$Y),
     yob_sex_levels=nlevels(dd$yob_sex),elapsed_seconds=elapsed,
     fitted=!error,logLik=if(error) NA_real_ else as.numeric(logLik(fit)),
     AIC=if(error) NA_real_ else AIC(fit),BIC=if(error) NA_real_ else BIC(fit),
     parameters=if(error) NA_integer_ else attr(logLik(fit),"df"),
     singular=if(error) NA else isSingular(fit,tol=1e-4),
     optimizer_code=optimizer_code,convergence_message=conv,
     maximum_absolute_gradient=gradient,maximum_absolute_scaled_gradient=scaled_gradient,
     dropped_columns=drop_cols,warnings=paste(unique(warnings),collapse=" | "),
     messages=paste(unique(messages),collapse=" | "),error=if(error) conditionMessage(fit) else "",note=s$note)
   cc <- if(error) data.frame() else {
     cf <- as.data.frame(coef(summary(fit)));cf$term<-rownames(cf);rownames(cf)<-NULL
     names(cf)[1:3] <- c("estimate","SE","t_value")
     cbind(group=s$group,cell=s$cell,model=s$model,cf)
   }
   vv <- if(error) data.frame() else cbind(group=s$group,cell=s$cell,model=s$model,as.data.frame(VarCorr(fit)))
   z <- list(results=rr,coefficients=cc,variances=vv)
   saveRDS(z,checkpoint)
   rm(fit);gc(verbose=FALSE)
 }
 results[[k]]<-z$results;coefficients[[k]]<-z$coefficients;variances[[k]]<-z$variances
 write.csv(do.call(rbind,results),file.path(OUT,"supplementary_model_results.csv"),row.names=FALSE)
 write.csv(do.call(rbind,coefficients),file.path(OUT,"supplementary_fixed_coefficients.csv"),row.names=FALSE)
 write.csv(do.call(rbind,variances),file.path(OUT,"supplementary_variance_components.csv"),row.names=FALSE)
}
capture.output(sessionInfo(),file=file.path(OUT,"session_info.txt"))
cat("COMPLETED",length(specs),"supplementary fits\n")
