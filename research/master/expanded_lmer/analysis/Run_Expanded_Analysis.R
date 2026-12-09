# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
if (Sys.getenv("WBC_ALLOW_LARGE_RUN") != "1") stop("Large analysis is opt-in; set WBC_ALLOW_LARGE_RUN=1 after reviewing scope.")
# Run from the root of the delivered project directory.
# Optional: Sys.setenv(GS_DATA_PATH="path/to/dataset.csv", GS_COHORT_PATH="path/to/cohort.csv")
# Optional: Sys.setenv(GS_LMER_OUTPUT="path/to/output", GS_WORKERS="4")
# Requires R and lme4. No internet download or package installation is performed here.
stopifnot(requireNamespace("lme4",quietly=TRUE))
root<-Sys.getenv("GS_PROJECT_ROOT",getwd())
analysis_dir<-file.path(root,"master/expanded_lmer/analysis")
output<-Sys.getenv("GS_LMER_OUTPUT",file.path(root,"master/expanded_lmer"))
dir.create(file.path(output,"logs"),recursive=TRUE,showWarnings=FALSE)
script<-file.path(analysis_dir,"Expanded_Lmer_Search.R")
validation<-file.path(analysis_dir,"Finalize_and_Validate.R")
stopifnot(file.exists(script),file.exists(validation))
Sys.setenv(GS_PROJECT_ROOT=root,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
workers<-max(1L,min(4L,as.integer(Sys.getenv("GS_WORKERS","4"))))
rscript<-file.path(R.home("bin"),"Rscript")
run<-function(file,args,logfile) {
  code<-system2(rscript,c(shQuote(file),vapply(args,shQuote,character(1))),stdout=logfile,stderr=logfile)
  if(code!=0)stop("Analysis phase failed; inspect ",logfile)
  invisible(code)
}
groups<-expand.grid(sex=c("F","M"),cell=c("eosi","lymp","mono","neut"),stringsAsFactors=FALSE)
run_groups<-function(file,phase) {
  jobs<-seq_len(nrow(groups))
  one<-function(i){s<-groups$sex[i];c<-groups$cell[i];run(file,c(phase,s,c),file.path(output,"logs",paste0(s,"_",c,"_",phase,".log")))}
  res<-if(.Platform$OS.type=="windows" || workers==1L)lapply(jobs,one) else parallel::mclapply(jobs,one,mc.cores=workers)
  if(any(vapply(res,inherits,logical(1),"try-error")))stop("At least one group failed. Inspect logs before continuing.")
}
run(script,"prepare",file.path(output,"logs/prepare.log"))
run_groups(script,"group")
run_groups(validation,"recover")
run(script,"aggregate",file.path(output,"logs/aggregate_grid.log"))
run(validation,"folds",file.path(output,"logs/folds.log"))
run_groups(validation,"cv")
run(validation,"aggregate",file.path(output,"logs/aggregate_validation.log"))
cat("Completed: results in",file.path(output,"results"),"\n")
