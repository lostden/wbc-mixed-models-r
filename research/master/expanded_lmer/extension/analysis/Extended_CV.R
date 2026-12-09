# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
if (Sys.getenv("WBC_RUN_HISTORICAL") != "1") stop("Historical decomposed-age analysis: explicit opt-in required; not primary analysis.")
# INTERNAL post-selection, retrospective known-assessment-schedule prediction.
# Person mean ages use full assessment schedules but no test outcomes.
Sys.setenv(GS_LMER_LIBRARY_ONLY="1")
source(file.path(Sys.getenv("GS_PROJECT_ROOT",getwd()),"master/expanded_lmer/analysis/Expanded_Lmer_Search.R"))
Sys.unsetenv("GS_LMER_LIBRARY_ONLY");CORE<-OUT;EXT<-file.path(CORE,"extension")
phase<-args[1]
if(phase=="cv") {
 sex<-args[2];cell<-args[3];group<-paste(sex,cell,sep="_")
 d<-readRDS(file.path(EXT,"results/analysis_data.rds"));d<-droplevels(d[d$sex==sex,]);d$response<-d[[paste0(cell,"_pp")]]
 ff<-read.csv(file.path(CORE,"results/participant_folds.csv"),colClasses=c("character","character","integer"));ff<-ff[ff$sex==sex,]
 d$fold<-ff$fold[match(as.character(d$id),ff$id)];stopifnot(!anyNA(d$fold))
 tab<-read.csv(file.path(EXT,"results/groups",paste0(group,"_candidates.csv")),colClasses=c(sex="character"))
 elig<-tab[tab$converged & !tab$singular & tab$fixed_rank_ok,];elig<-elig[order(elig$BIC),]
 core<-read.csv(file.path(CORE,"results/all_selected.csv"));core<-core[core$sex==sex & core$cell==cell,]
 old<-tab[tab$fixed_id %in% c("age_yob_additive_linear","age_yob_additive_quadratic","age_yob_additive_cubic") &
   tab$random_id %in% c("id_RI","id_correlated_RI_RS") & tab$converged,];old<-old[order(old$BIC),]
 choices<-c(selected=elig$model_id[1],runner_up=elig$model_id[2],core_best=core$model_id,previous_six_best=old$model_id[1])
 rows<-list();preds<-list();k<-0L
 for(mid in unique(choices))for(fold in 1:5) {
  tr<-droplevels(d[d$fold!=fold,]);te<-d[d$fold==fold,];cr<-tab[match(mid,tab$model_id),]
  res<-capture_fit(cr$formula,tr);r<-fit_row(res,cr,sex,cell,tr)
  if(!r$converged) {rr<-capture_fit(cr$formula,tr,"bobyqa");r2<-fit_row(rr,cr,sex,cell,tr);if(r2$converged){res<-rr;r<-r2}}
  stopifnot(!is.null(res$fit));pred<-as.numeric(predict(res$fit,newdata=te,re.form=NA,allow.new.levels=TRUE));k<-k+1L
  role<-paste(names(choices)[choices==mid],collapse=";")
  rows[[k]]<-data.frame(sex=sex,cell=cell,model_id=mid,role=role,fold=fold,training_draws=nrow(tr),test_draws=nrow(te),test_participants=length(unique(te$id)),
   converged=r$converged,singular=r$singular,optimizer=r$optimizer,messages=r$convergence_messages,
   observation_RMSE_pp=sqrt(mean((te$response-pred)^2)),participant_equal_RMSE_pp=sqrt(mean(tapply((te$response-pred)^2,te$id,mean),na.rm=TRUE)))
  preds[[k]]<-data.frame(sex=sex,cell=cell,model_id=mid,role=role,id=as.character(te$id),year=te$year,month=te$month,fold=fold,
   observed_pp=te$response,predicted_pp=pred,squared_error=(te$response-pred)^2)
  cat(group,"CV",mid,fold,"converged",r$converged,"singular",r$singular,"\n");flush.console()
 }
 pred<-do.call(rbind,preds);write_csv(do.call(rbind,rows),file.path(EXT,"results/groups",paste0(group,"_cv_folds.csv")))
 write_csv(pred,file.path(EXT,"results/groups",paste0(group,"_cv_predictions.csv")))
 summary<-do.call(rbind,lapply(split(pred,pred$model_id),function(z)data.frame(sex=sex,cell=cell,model_id=z$model_id[1],role=z$role[1],draws=nrow(z),participants=length(unique(z$id)),
  observation_RMSE_pp=sqrt(mean(z$squared_error)),participant_equal_RMSE_pp=sqrt(mean(tapply(z$squared_error,z$id,mean))))))
 write_csv(summary,file.path(EXT,"results/groups",paste0(group,"_cv_summary.csv")))
} else if(phase=="aggregate") {
 groups<-as.vector(outer(c("F","M"),names(labels),paste,sep="_"))
 for(suffix in c("cv_folds","cv_summary")) {
  paths<-file.path(EXT,"results/groups",paste0(groups,"_",suffix,".csv"));stopifnot(all(file.exists(paths)))
  write_csv(do.call(rbind,lapply(paths,read.csv,colClasses=c(sex="character"))),file.path(EXT,"results",paste0("all_",suffix,".csv")))
 }
 writeLines(c("Five-fold participant-blocked internal POST-SELECTION check. Final models were selected on all data before these folds: this is not nested CV or independent validation.",
  "Prediction task: retrospective new-participant profile prediction with the full observed assessment schedule known. Person-mean age is calculated from each participant's assessment dates, including test-participant dates. No held-out outcomes enter any predictor.",
  "This is not prospective first-visit or future-draw prediction: full future schedules would not be available then.",
  "Population fixed effects only, predict(...,re.form=NA). No participant/cohort random effects included in held-out predictions.",
  "Same deterministic five participant folds as the first stage, identical across outcomes within sex. F seed20261015,Mseed20261016.",
  "Primary: sqrt(mean over participants(mean of squared prediction errors over that participant's observations))), percentage points. Secondary: observation-level RMSE, percentage points.",
  "Compared frozen final eligibleBICwinner, finaleligible runnerup, frozen stage-onewinner, and bestprevioussix-family model, deduplicating identical formulas. CV does not change BICselection.",
  "Training-fold convergence/singularity audited. Singular training-fold predictions retained and labeled."),file.path(EXT,"results/cv_methods.txt"))
 s<-read.csv(file.path(EXT,"results/all_selected.csv"));cc<-vc<-audit<-list()
 for(i in seq_len(nrow(s))) {
  r<-s[i,];f<-readRDS(file.path(EXT,"models",paste0(r$sex,"_",r$cell,"_",r$model_id,".rds")));cf<-coef(summary(f))
  cc[[i]]<-data.frame(sex=r$sex,cell=r$cell,model_id=r$model_id,term=rownames(cf),estimate=cf[,1],standard_error=cf[,2],t_value=cf[,3])
  vc[[i]]<-cbind(data.frame(sex=r$sex,cell=r$cell,model_id=r$model_id),as.data.frame(VarCorr(f)))
  audit[[i]]<-data.frame(sex=r$sex,cell=r$cell,model_id=r$model_id,n=nobs(f),BIC_difference=BIC(f)-r$BIC,singular=isSingular(f),formula=paste(deparse(formula(f)),collapse=" "))
 }
 audit<-do.call(rbind,audit);stopifnot(all(abs(audit$BIC_difference)<1e-3),all(!audit$singular),all(audit$n==s$n))
 write_csv(audit,file.path(EXT,"results/saved_model_audit.csv"));write_csv(do.call(rbind,cc),file.path(EXT,"results/selected_fixed_coefficients.csv"));write_csv(do.call(rbind,vc),file.path(EXT,"results/selected_random_components.csv"))
} else stop("Unknown phase")
