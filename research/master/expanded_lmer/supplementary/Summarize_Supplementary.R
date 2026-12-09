# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
options(stringsAsFactors=FALSE,width=160)
ROOT <- Sys.getenv("GS_PROJECT_ROOT",getwd())
CORE <- Sys.getenv("GS_LMER_OUTPUT",file.path(ROOT,"master/expanded_lmer"))
OUT <- Sys.getenv("GS_SUPPLEMENT_OUT",file.path(CORE,"supplementary/output"))
OUT_STRATIFIED <- file.path(CORE,"supplementary/output_stratified")
x <- read.csv(file.path(OUT,"supplementary_model_results.csv"))
stopifnot(nrow(x)==56L,!anyDuplicated(x[,c("group","cell","model")]))
for(nm in c("convergence_message","dropped_columns","warnings","messages","error")) {
 x[[nm]] <- as.character(x[[nm]]); x[[nm]][is.na(x[[nm]])] <- ""
}
x$exact_lmer_call <- paste0("lmer(",x$formula,", data = ",ifelse(x$group=="Pooled","analysis_data",paste0("subset(analysis_data, sex == '",x$group,"')")),", REML = FALSE)")
strip_boundary <- function(z) trimws(gsub("boundary \\(singular\\) fit: see help\\('isSingular'\\)","",z))
x$numerical_convergence_ok <- x$fitted & x$optimizer_code=="0" & strip_boundary(x$convergence_message)==""
x$regular_candidate <- x$numerical_convergence_ok & !x$singular & x$dropped_columns==""
write.csv(x,file.path(OUT,"supplementary_model_results.csv"),row.names=FALSE)
stratified <- x[x$group %in% c("F","M"),]
stopifnot(nrow(stratified)==32L)
dir.create(OUT_STRATIFIED,recursive=TRUE,showWarnings=FALSE)
write.csv(stratified,file.path(OUT_STRATIFIED,"supplementary_model_results.csv"),row.names=FALSE)
for(filename in c("supplementary_fixed_coefficients.csv","supplementary_variance_components.csv","supplementary_specifications.csv")) {
 tab <- read.csv(file.path(OUT,filename))
 write.csv(tab[tab$group %in% c("F","M"),],file.path(OUT_STRATIFIED,filename),row.names=FALSE)
}
for(filename in c("variable_definitions.csv","session_info.txt")) {
 if(file.exists(file.path(OUT,filename))) file.copy(file.path(OUT,filename),file.path(OUT_STRATIFIED,filename),overwrite=TRUE)
}

paired <- function(label,first,second,group=NULL) {
 a<-x[x$model==first & (is.null(group)|x$group %in% group),]
 b<-x[x$model==second & (is.null(group)|x$group %in% group),]
 m<-merge(a,b,by=c("group","cell"),suffixes=c("_first","_second"))
 data.frame(comparison=rep(label,nrow(m)),group=m$group,cell=m$cell,first=m$model_first,second=m$model_second,
 BIC_first=m$BIC_first,BIC_second=m$BIC_second,second_minus_first_BIC=m$BIC_second-m$BIC_first,
 second_minus_first_logLik=m$logLik_second-m$logLik_first,
 singular_first=m$singular_first,singular_second=m$singular_second,
 numerical_convergence_first=m$numerical_convergence_ok_first,numerical_convergence_second=m$numerical_convergence_ok_second)
}
p<-rbind(
 paired("Correlated model: centering is a reparameterization","pooled_sex_Ycor_centered","pooled_sex_Ycor_rawzero"),
 paired("Uncorrelated model: centering changes covariance constraint","pooled_sex_Yuncor_centered","pooled_sex_Yuncor_rawzero"),
 paired("Fixed sex benchmark: add sex-specific birth-year effects","pooled_fixedsex_age","pooled_fixedsex_age_yob"),
 paired("Within-between: add age-within by mean-age interaction","within_between_additive","within_between_interaction"),
 paired("Random quadratic: correlated versus uncorrelated","random_quadratic_correlated","random_quadratic_uncorrelated"))
write.csv(p,file.path(OUT,"supplementary_paired_comparisons.csv"),row.names=FALSE)
core_path <- file.path(CORE,"results/all_selected.csv")
if(file.exists(core_path)) {
 core <- read.csv(core_path)
 core <- core[,c("sex","cell","model_id","BIC","n","participants","exact_lmer_call")]
 names(core) <- c("group","cell","core_model_id","core_BIC","core_n","core_participants","core_exact_lmer_call")
 comparisons <- merge(x[x$group!="Pooled",],core,by=c("group","cell"))
 stopifnot(all(comparisons$n==comparisons$core_n),all(comparisons$participants==comparisons$core_participants))
 comparisons$supplement_minus_core_BIC <- comparisons$BIC-comparisons$core_BIC
 comparisons$eligible_supplement_lower_BIC <- comparisons$regular_candidate & comparisons$supplement_minus_core_BIC<0
 write.csv(comparisons,file.path(OUT,"supplement_vs_core.csv"),row.names=FALSE)
 write.csv(comparisons,file.path(OUT_STRATIFIED,"supplement_vs_core.csv"),row.names=FALSE)
}
out<-capture.output({
 cat("SUPPLEMENTARY LMER FITS\n\n")
 cat("Fit specifications (including reparameterization checks):",nrow(x),"; successful:",sum(x$fitted),"; singular:",sum(x$singular,na.rm=TRUE),"\n")
 cat("The 32 sex-specific fits were incorporated into the expanded 1,328-candidate comparison; 24 pooled fits remain diagnostic.\n")
 cat("Numerical convergence excludes the singular-fit message; singularity is separately tabulated.\n\n")
 cat("Counts by diagnostic family and fit status:\n")
 print(table(x$model,x$singular,useNA="ifany"))
 cat("\nPaired comparisons (negative delta BIC favors second specification):\n")
 print(p,row.names=FALSE)
 if(exists("comparisons")) {
   cat("\nSupplementary models compared with each group's core selected model:\n")
   print(comparisons[,c("group","cell","model","regular_candidate","supplement_minus_core_BIC","eligible_supplement_lower_BIC")],row.names=FALSE)
 }
 cat("\nInterpretation notes:\n")
 cat("1. The professor's age||id and (1|id)+(0+age|id) formulations are one covariance model for numeric age, not independent model classes.\n")
 cat("2. The raw-age pooled formulas retain zero at birth using a0=age/10; rescaling alone preserves the family. Centering an uncorrelated model changes its constraint.\n")
 cat("3. The correlated pooled centered/raw-zero formulas are reparameterizations. Numerical differences diagnose optimization, not a biological effect.\n")
 cat("4. Sex as a random factor has only two levels. Its covariance estimate is poorly supported; all warnings and boundary results are retained.\n")
 cat("5. Each id belongs to one yob_sex; grouping effects are hierarchical when IDs are globally unique. Separate grouping terms do not estimate cross-level correlations.\n")
 cat("6. Within/between age separation changes the question and the random-effect age origin. Mean age depends on each person's observed follow-up.\n")
 cat("7. Random quadratic coefficients can be weakly estimated with short, sparse longitudinal records.\n")
 cat("8. All responses are percent shares (100*ratio); BIC values should be compared only within the same cell and data subset.\n")
})
writeLines(out,file.path(OUT,"supplementary_summary.txt"))
cat(out,sep="\n")
