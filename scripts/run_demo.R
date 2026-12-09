# Run from repository root. Fits only invented records using the original R script.
options(stringsAsFactors=FALSE,warn=1)
stopifnot(requireNamespace("lme4",quietly=TRUE),requireNamespace("MASS",quietly=TRUE))
source("R/synthetic_data.R");source("R/public_figures.R")
args<-commandArgs(trailingOnly=TRUE)
out<-if(length(args))args[1] else file.path("runs",paste0("synthetic-",format(Sys.time(),"%Y%m%d-%H%M%S")))
if(dir.exists(out))stop("Choose a new output directory; existing runs are preserved.")
dir.create(out,recursive=TRUE);out<-normalizePath(out,winslash="/")
sim<-simulate_wbc();d<-prepare_synthetic(sim)
write.csv(sim$measurements,file.path(out,"synthetic_measurements.csv"),row.names=FALSE)
write.csv(sim$cohort,file.path(out,"synthetic_cohort.csv"),row.names=FALSE)
write.csv(data.frame(id=character()),file.path(out,"synthetic_exclusions.csv"),row.names=FALSE)
Sys.setenv(WBC_PUBLIC_CONFIG=normalizePath("R/release_config.R",winslash="/"),
           WBC_EXCLUSION_FILE=file.path(out,"synthetic_exclusions.csv"),
           WBC_EXPECTED_BASELINE_RECORDS=nrow(d),WBC_EXPECTED_BASELINE_PEOPLE=nlevels(d$id))
rscript<-file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe" else "Rscript")
status<-system2(rscript,c("--vanilla",shQuote("research/Eight_Selected_Lmer_Models.R"),
  shQuote(file.path(out,"synthetic_measurements.csv")),shQuote(file.path(out,"synthetic_cohort.csv")),
  shQuote(file.path(out,"models"))),stdout=file.path(out,"fit.log"),stderr=file.path(out,"fit.log"))
if(status!=0L)stop("Original eight-model script failed; see fit.log")
models<-readRDS(file.path(out,"models/eight_selected_lmer_objects.rds"))
for(k in names(models))stopifnot(inherits(models[[k]],"lmerMod"),!lme4::isREML(models[[k]]))
objects<-render_public_figures(d,models,"figures")
checks<-do.call(rbind,lapply(names(objects),function(k){
  ob<-objects[[k]]
  data.frame(key=k,synthetic_only=all(grepl("^SIM_",as.character(ob$d$id))),
    all_points_in_view=all(ob$values>=ob$yl[1]&ob$values<=ob$yl[2]),
    contours_above_lowest_point=all(vapply(ob$contours,function(z)min(z$y)>=min(ob$values),logical(1))),
    maximum_prediction_check=max(abs(ob$p$mean-predict(models[[k]],newdata=prediction_grid(ob$d),re.form=NA,allow.new.levels=TRUE))))
}))
stopifnot(all(checks$synthetic_only),all(checks$all_points_in_view),all(checks$contours_above_lowest_point),all(checks$maximum_prediction_check<1e-8))
write.csv(checks,file.path(out,"figure_checks.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines(c("Synthetic-only demonstration; no private data read.",paste("Seed:",sim$seed),
  "The actual eight-specification R script was executed. The full model search and research rollback were not executed.",
  "Fit warnings and singularity diagnostics are retained in fit.log and models/refitted_eight_model_audit.csv.",
  "Contour KDE is estimated in percentage coordinates, reflected at zero, then displayed on log Y for eosinophils/monocytes.",
  "Only naturally closed contours above the lowest simulated observation are displayed; every simulated point remains plotted.",
  "Contour levels are fractions of peak density, not fractions of observations enclosed."),file.path(out,"README.txt"))
cat("PASS: original R eight-model workflow on synthetic data; 11 public PNG figures. Run:",out,"\n")
