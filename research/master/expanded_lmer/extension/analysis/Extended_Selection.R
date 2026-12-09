# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
if (Sys.getenv("WBC_RUN_HISTORICAL") != "1") stop("Historical decomposed-age analysis: explicit opt-in required; not primary analysis.")
# Expanded primary comparison: 156 stage-one +8 within/between +2 random-quadratic candidates per group.
Sys.setenv(GS_LMER_LIBRARY_ONLY="1")
source(file.path(Sys.getenv("GS_PROJECT_ROOT",getwd()),"master/expanded_lmer/analysis/Expanded_Lmer_Search.R"))
Sys.unsetenv("GS_LMER_LIBRARY_ONLY")
CORE<-OUT;EXT<-file.path(CORE,"extension")
for(sub in c("results/groups","models","logs"))dir.create(file.path(EXT,sub),recursive=TRUE,showWarnings=FALSE)
wb_fixed<-c(additive="age_within + age_mean + b",interaction="age_within * age_mean + b")
wb_random<-c(RI="(1 | id)",slope_only="(0 + age_within | id)",correlated="(1 + age_within | id)",uncorrelated="(1 + age_within || id)")
wb<-expand.grid(random_id=names(wb_random),fixed_id=names(wb_fixed),stringsAsFactors=FALSE)
wb$model_id<-sprintf("W%03d",seq_len(nrow(wb)))
wb$fixed_rhs<-unname(wb_fixed[wb$fixed_id]);wb$random_rhs<-unname(wb_random[wb$random_id])
wb$fixed_id<-paste0("within_between_",wb$fixed_id);wb$random_id<-paste0("id_within_",wb$random_id)
wb$formula<-paste("response ~",wb$fixed_rhs,"+",wb$random_rhs)
q<-data.frame(model_id=c("Q001","Q002"),fixed_id="age_cubic_yob_linear",random_id=c("id_random_quadratic_correlated","id_random_quadratic_uncorrelated"),
 fixed_rhs="a + I(a^2) + I(a^3) + b",random_rhs=c("(1 + a + I(a^2) | id)","(1 + a + I(a^2) || id)"))
q$formula<-paste("response ~",q$fixed_rhs,"+",q$random_rhs)
all_catalog<-rbind(catalog[,names(q)],wb[,names(q)],q)
phase<-args[1]
if(phase=="prepare") {
 d<-readRDS(file.path(CORE,"results/analysis_data.rds"));d$person_mean_age<-ave(d$age,d$id,FUN=mean)
 d$age_within<-(d$age-d$person_mean_age)/10;d$age_mean<-(d$person_mean_age-50)/10
 stopifnot(max(abs(d$a-d$age_within-d$age_mean))<1e-12)
 save_rds_atomic(d,file.path(EXT,"results/analysis_data.rds"));write_csv(all_catalog,file.path(EXT,"results/candidate_catalog.csv"))
} else if(phase=="group") {
 sex<-args[2];cell<-args[3];group<-paste(sex,cell,sep="_")
 d<-readRDS(file.path(EXT,"results/analysis_data.rds"));d<-droplevels(d[d$sex==sex,]);d$response<-d[[paste0(cell,"_pp")]]
 core<-read.csv(file.path(CORE,"results/all_candidates.csv"),colClasses=c(sex="character"));core<-core[core$sex==sex & core$cell==cell,]
 base_cols<-setdiff(names(core),c("delta_BIC_literal","delta_BIC_eligible","selected_eligible","selected_literal"))
 tab<-core[,base_cols];tab$stage<-"core156";tab$original_supplement_BIC<-NA_real_
 fits<-list();wb_rows<-list()
 for(i in seq_len(nrow(wb))) {
  cr<-wb[i,];res<-capture_fit(cr$formula,d);r<-fit_row(res,cr,sex,cell,d)
  if(!r$converged) {rr<-capture_fit(cr$formula,d,"bobyqa");r2<-fit_row(rr,cr,sex,cell,d);if(r2$converged){r<-r2;res<-rr}}
  r$stage<-"within_between8";r$original_supplement_BIC<-NA_real_;wb_rows[[i]]<-r;fits[[cr$model_id]]<-res$fit
  cat(group,cr$model_id,"BIC",r$BIC,"converged",r$converged,"singular",r$singular,"\n");flush.console()
 }
 supp<-read.csv(file.path(CORE,"supplementary/output_stratified/supplementary_model_results.csv"),colClasses=c(group="character"))
 supp<-supp[supp$group==sex & supp$cell==cell,]
 variance<-read.csv(file.path(CORE,"supplementary/output_stratified/supplementary_variance_components.csv"),colClasses=c(group="character"))
 wb_rows<-do.call(rbind,wb_rows)
 for(pair in list(c("W003","within_between_additive"),c("W007","within_between_interaction"))) {
  ii<-match(pair[1],wb_rows$model_id);z<-supp[supp$model==pair[2],];wb_rows$original_supplement_BIC[ii]<-z$BIC
 }
 for(i in 1:2) {
  nm<-if(i==1)"random_quadratic_correlated" else "random_quadratic_uncorrelated";z<-supp[supp$model==nm,];stopifnot(nrow(z)==1)
  r<-core[1,base_cols];for(n in names(r))r[[n]]<-if(is.character(r[[n]]))"" else NA
  r$sex<-sex;r$cell<-cell;r$cell_label<-unname(labels[cell]);r$model_id<-q$model_id[i];r$fixed_id<-q$fixed_id[i];r$random_id<-q$random_id[i]
  r$formula<-q$formula[i];r$fixed_rhs<-q$fixed_rhs[i];r$random_rhs<-q$random_rhs[i];r$n<-z$n;r$participants<-z$participants;r$yob_groups<-z$yob_levels
  r$fitted<-z$fitted;r$converged<-z$numerical_convergence_ok;r$singular<-z$singular;r$fixed_rank_ok<-is.na(z$dropped_columns) || z$dropped_columns=="";r$dropped_fixed_columns<-ifelse(is.na(z$dropped_columns),"",z$dropped_columns)
  r$logLik<-z$logLik;r$npar<-z$parameters;r$fixed_npar<-5L;r$theta_npar<-z$parameters-6L;r$AIC<-z$AIC;r$BIC<-z$BIC
  v<-variance[variance$group==sex & variance$cell==cell & variance$model==nm,];r$residual_SD<-v$sdcor[v$grp=="Residual"]
  r$optimizer<-"bobyqa";r$optimizer_code<-as.character(z$optimizer_code);r$maximum_absolute_gradient<-z$maximum_absolute_gradient;r$maximum_scaled_gradient<-z$maximum_absolute_scaled_gradient
  r$variance_components<-paste(sprintf("%s:%s:%s=%.10g",v$grp,v$var1,ifelse(is.na(v$var2),"",v$var2),v$vcov),collapse="; ")
  r$convergence_messages<-ifelse(is.na(z$convergence_message),"",z$convergence_message);r$warnings<-ifelse(is.na(z$warnings),"",z$warnings);r$messages<-ifelse(is.na(z$messages),"",z$messages);r$error<-ifelse(is.na(z$error),"",z$error)
  r$elapsed_seconds<-z$elapsed_seconds;r$stage<-"random_quadratic2";r$original_supplement_BIC<-z$BIC
  tab<-rbind(tab,r)
 }
 tab<-rbind(tab,wb_rows);stopifnot(nrow(tab)==166,!anyDuplicated(tab$model_id),all(tab$n==nrow(d)))
 primary<-tab;write_csv(primary,file.path(EXT,"results/groups",paste0(group,"_precheck_candidates.csv")))
 elig<-which(tab$converged & !tab$singular & tab$fixed_rank_ok)
 check_indices<-unique(c(head(elig[order(tab$BIC[elig])],2),which.min(tab$BIC),which(!tab$converged & tab$BIC<=min(tab$BIC[elig])+20)))
 checks<-list()
 for(k in seq_along(check_indices)) {
  i<-check_indices[k];cr<-all_catalog[match(tab$model_id[i],all_catalog$model_id),];old<-tab[i,]
  res<-capture_fit(cr$formula,d,"bobyqa");r<-fit_row(res,cr,sex,cell,d)
  # Imported quadratic fits already used bobyqa: verify with nloptwrap as a distinct optimizer too.
  if(grepl("^Q",cr$model_id)) {res2<-capture_fit(cr$formula,d,"nloptwrap");r2<-fit_row(res2,cr,sex,cell,d);if(r2$converged && (!r$converged || r2$BIC<r$BIC)){res<-res2;r<-r2}}
  checks[[k]]<-data.frame(sex=sex,cell=cell,model_id=cr$model_id,initial_BIC=old$BIC,checked_BIC=r$BIC,BIC_difference=r$BIC-old$BIC,
   initial_converged=old$converged,checked_converged=r$converged,initial_singular=old$singular,checked_singular=r$singular,checked_optimizer=r$optimizer)
  if(r$converged && (!old$converged || r$BIC<old$BIC)){tab[i,base_cols]<-r;fits[[cr$model_id]]<-res$fit}
  else if(is.null(fits[[cr$model_id]]) && r$converged && abs(r$BIC-old$BIC)<1e-4)fits[[cr$model_id]]<-res$fit
 }
 elig<-which(tab$converged & !tab$singular & tab$fixed_rank_ok);best<-elig[which.min(tab$BIC[elig])];raw<-which.min(tab$BIC)
 tab$delta_BIC_literal<-tab$BIC-tab$BIC[raw];tab$delta_BIC_eligible<-tab$BIC-tab$BIC[best]
 tab$selected_eligible<-seq_len(nrow(tab))==best;tab$selected_literal<-seq_len(nrow(tab))==raw
 selected<-tab[best,];selected$runner_up_delta_BIC<-sort(tab$BIC[elig])[2]-selected$BIC
 selected$literal_model_id<-tab$model_id[raw];selected$literal_BIC<-tab$BIC[raw];selected$literal_singular<-tab$singular[raw];selected$literal_converged<-tab$converged[raw]
 selected$BIC_cost_of_eligibility<-selected$BIC-tab$BIC[raw]
 corebest<-core[core$selected_eligible,];selected$core_best_model_id<-corebest$model_id;selected$core_best_BIC<-corebest$BIC;selected$BIC_improvement_over_core<-corebest$BIC-selected$BIC
 selected$exact_lmer_call<-paste0("lmer(",sub("response",paste0(cell,"_pp"),selected$formula,fixed=TRUE),", data = subset(dataset, sex == '",sex,"'), REML = FALSE)")
 for(i in unique(c(best,raw))) {
  mid<-tab$model_id[i];f<-fits[[mid]]
  if(is.null(f) && grepl("^M",mid) && file.exists(file.path(CORE,"models",paste0(group,"_",mid,".rds"))))f<-readRDS(file.path(CORE,"models",paste0(group,"_",mid,".rds")))
  if(is.null(f))f<-capture_fit(tab$formula[i],d,tab$optimizer[i])$fit
  stopifnot(abs(BIC(f)-tab$BIC[i])<1e-3)
  save_rds_atomic(f,file.path(EXT,"models",paste0(group,"_",mid,".rds")))
 }
 write_csv(tab,file.path(EXT,"results/groups",paste0(group,"_candidates.csv")));write_csv(selected,file.path(EXT,"results/groups",paste0(group,"_selected.csv")))
 write_csv(do.call(rbind,checks),file.path(EXT,"results/groups",paste0(group,"_optimizer_checks.csv")))
 cat("FROZEN",group,selected$model_id,selected$formula,"\n")
} else if(phase=="aggregate") {
 groups<-as.vector(outer(c("F","M"),names(labels),paste,sep="_"))
 for(suffix in c("candidates","selected","optimizer_checks")) {
  paths<-file.path(EXT,"results/groups",paste0(groups,"_",suffix,".csv"));stopifnot(all(file.exists(paths)))
  write_csv(do.call(rbind,lapply(paths,read.csv,colClasses=c(sex="character"))),file.path(EXT,"results",paste0("all_",suffix,".csv")))
 }
 tab<-read.csv(file.path(EXT,"results/all_candidates.csv"));stopifnot(nrow(tab)==1328)
 audit<-do.call(rbind,lapply(split(tab,paste(tab$sex,tab$cell,sep="_")),function(z)data.frame(sex=z$sex[1],cell=z$cell[1],candidates=nrow(z),successful=sum(z$fitted),converged=sum(z$converged),singular=sum(z$singular),eligible=sum(z$converged & !z$singular & z$fixed_rank_ok),rank_deficient=sum(!z$fixed_rank_ok))))
 write_csv(audit,file.path(EXT,"results/search_audit.csv"));print(read.csv(file.path(EXT,"results/all_selected.csv"))[,c("sex","cell","model_id","BIC","runner_up_delta_BIC","literal_model_id","literal_singular","BIC_cost_of_eligibility","BIC_improvement_over_core")])
} else stop("Unknown phase")
