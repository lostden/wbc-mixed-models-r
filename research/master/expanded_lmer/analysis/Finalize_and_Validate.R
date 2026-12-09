# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Secondary optimizer recovery and explicitly internal post-selection cross-validation.
Sys.setenv(GS_LMER_LIBRARY_ONLY="1")
source(file.path(Sys.getenv("GS_PROJECT_ROOT",getwd()),"master/expanded_lmer/analysis/Expanded_Lmer_Search.R"))
Sys.unsetenv("GS_LMER_LIBRARY_ONLY")
phase<-args[1]
if(phase=="recover") {
  sex<-args[2];cell<-args[3];group<-paste(sex,cell,sep="_")
  d<-read_data();d<-droplevels(d[d$sex==sex,]);d$response<-d[[paste0(cell,"_pp")]]
  path<-file.path(OUT,"results/groups",paste0(group,"_candidates.csv"));tab<-read.csv(path,check.names=FALSE,colClasses=c(sex="character"))
  tab$sex<-sex;tab$cell<-cell
  base_names<-names(fit_row(capture_fit("response ~ a + (1|id)",d),catalog[1,],sex,cell,d))
  good<-which(tab$converged & !tab$singular);bestBIC<-min(tab$BIC[good])
  ii<-which(!tab$converged & is.finite(tab$BIC) & tab$BIC<=bestBIC+20)
  audit<-data.frame(sex=character(),cell=character(),model_id=character(),primary_BIC=numeric(),alternate_BIC=numeric(),
    primary_converged=logical(),alternate_converged=logical(),primary_singular=logical(),alternate_singular=logical(),
    BIC_distance_to_initial_eligible_minimum=numeric(),primary_messages=character(),alternate_messages=character(),alternate_warnings=character())
  for(i in ii) {
    old<-tab[i,];res<-capture_fit(old$formula,d,"bobyqa");new<-fit_row(res,catalog[match(old$model_id,catalog$model_id),],sex,cell,d)
    audit<-rbind(audit,data.frame(sex=sex,cell=cell,model_id=old$model_id,primary_BIC=old$BIC,alternate_BIC=new$BIC,
      primary_converged=old$converged,alternate_converged=new$converged,primary_singular=old$singular,alternate_singular=new$singular,
      BIC_distance_to_initial_eligible_minimum=old$BIC-bestBIC,primary_messages=old$convergence_messages,
      alternate_messages=new$convergence_messages,alternate_warnings=new$warnings))
    if(new$converged)tab[i,base_names]<-new
    cat(group,"recovery",old$model_id,"newconverged",new$converged,"BIC",new$BIC,"\n");flush.console()
  }
  tab$delta_BIC_literal<-tab$BIC-min(tab$BIC,na.rm=TRUE)
  good<-which(tab$converged & !is.na(tab$singular) & !tab$singular)
  best<-good[which.min(tab$BIC[good])];raw<-which.min(tab$BIC)
  tab$delta_BIC_eligible<-tab$BIC-tab$BIC[best];tab$selected_eligible<-seq_len(nrow(tab))==best;tab$selected_literal<-seq_len(nrow(tab))==raw
  selected<-tab[best,];selected$runner_up_delta_BIC<-sort(tab$BIC[good])[2]-selected$BIC
  selected$literal_model_id<-tab$model_id[raw];selected$literal_BIC<-tab$BIC[raw];selected$literal_singular<-tab$singular[raw];selected$literal_converged<-tab$converged[raw]
  selected$BIC_cost_of_eligibility<-selected$BIC-tab$BIC[raw]
  selected$exact_lmer_call<-paste0("lmer(",sub("response",paste0(cell,"_pp"),selected$formula,fixed=TRUE),", data = subset(dataset, sex == '",sex,"'), REML = FALSE)")
  write_csv(tab,path);write_csv(selected,file.path(OUT,"results/groups",paste0(group,"_selected.csv")))
  write_csv(audit,file.path(OUT,"results/groups",paste0(group,"_competitive_recovery.csv")))
  for(i in unique(c(best,raw))) {
    rds<-file.path(OUT,"models",paste0(group,"_",tab$model_id[i],".rds"))
    # Refit if this candidate was recovered; otherwise preserve its independently checked fitted object.
    if(!file.exists(rds) || i %in% ii)save_rds_atomic(capture_fit(tab$formula[i],d,tab$optimizer[i])$fit,rds)
  }
  cat("FROZEN",group,selected$model_id,selected$formula,"\n")
} else if(phase=="folds") {
  d<-read_data();folds<-list()
  for(s in c("F","M")) {
    ids<-sort(unique(as.character(d$id[d$sex==s])));set.seed(if(s=="F")20261015 else 20261016)
    folds[[s]]<-data.frame(sex=s,id=ids,fold=sample(rep(1:5,length.out=length(ids))))
  }
  write_csv(do.call(rbind,folds),file.path(OUT,"results/participant_folds.csv"))
} else if(phase=="cv") {
  sex<-args[2];cell<-args[3];group<-paste(sex,cell,sep="_")
  d<-read_data();d<-droplevels(d[d$sex==sex,]);d$response<-d[[paste0(cell,"_pp")]]
  foldmap<-read.csv(file.path(OUT,"results/participant_folds.csv"),colClasses=c("character","character","integer"))
  ff<-foldmap[foldmap$sex==sex,];d$fold<-ff$fold[match(as.character(d$id),ff$id)];stopifnot(!anyNA(d$fold))
  tab<-read.csv(file.path(OUT,"results/groups",paste0(group,"_candidates.csv")),colClasses=c(sex="character"))
  eligible<-tab[tab$converged & !tab$singular,];eligible<-eligible[order(eligible$BIC),]
  old<-tab[tab$fixed_id %in% c("age_yob_additive_linear","age_yob_additive_quadratic","age_yob_additive_cubic") &
    tab$random_id %in% c("id_RI","id_correlated_RI_RS") & tab$converged,]
  old<-old[order(old$BIC),]
  choices<-c(selected=eligible$model_id[1],runner_up=eligible$model_id[2],previous_six_best=old$model_id[1])
  rows<-list();preds<-list();k<-0L
  for(mid in unique(choices)) for(fold in 1:5) {
    tr<-droplevels(d[d$fold!=fold,]);te<-d[d$fold==fold,];cr<-catalog[match(mid,catalog$model_id),]
    res<-capture_fit(cr$formula,tr);row<-fit_row(res,cr,sex,cell,tr)
    if(!row$converged) {res2<-capture_fit(cr$formula,tr,"bobyqa");row2<-fit_row(res2,cr,sex,cell,tr);if(row2$converged){res<-res2;row<-row2}}
    stopifnot(!is.null(res$fit))
    pred<-as.numeric(predict(res$fit,newdata=te,re.form=NA,allow.new.levels=TRUE))
    k<-k+1L;rows[[k]]<-data.frame(sex=sex,cell=cell,model_id=mid,role=paste(names(choices)[choices==mid],collapse=";"),fold=fold,
      training_draws=nrow(tr),test_draws=nrow(te),test_participants=length(unique(te$id)),converged=row$converged,
      singular=row$singular,optimizer=row$optimizer,messages=row$convergence_messages,
      observation_RMSE_pp=sqrt(mean((te$response-pred)^2)),participant_equal_RMSE_pp=sqrt(mean(tapply((te$response-pred)^2,te$id,mean),na.rm=TRUE)))
    preds[[k]]<-data.frame(sex=sex,cell=cell,model_id=mid,role=paste(names(choices)[choices==mid],collapse=";"),
      id=as.character(te$id),year=te$year,month=te$month,fold=fold,observed_pp=te$response,predicted_pp=pred,squared_error=(te$response-pred)^2)
    cat(group,"CV",mid,fold,"converged",row$converged,"\n");flush.console()
  }
  pred<-do.call(rbind,preds);write_csv(do.call(rbind,rows),file.path(OUT,"results/groups",paste0(group,"_cv_folds.csv")))
  write_csv(pred,file.path(OUT,"results/groups",paste0(group,"_cv_predictions.csv")))
  summary<-do.call(rbind,lapply(split(pred,pred$model_id),function(z)data.frame(sex=sex,cell=cell,model_id=z$model_id[1],role=z$role[1],
    draws=nrow(z),participants=length(unique(z$id)),observation_RMSE_pp=sqrt(mean(z$squared_error)),
    participant_equal_RMSE_pp=sqrt(mean(tapply(z$squared_error,z$id,mean))))))
  write_csv(summary,file.path(OUT,"results/groups",paste0(group,"_cv_summary.csv")))
} else if(phase=="aggregate") {
  groups<-as.vector(outer(c("F","M"),names(labels),paste,sep="_"))
  for(suffix in c("competitive_recovery","cv_folds","cv_summary")) {
    files<-file.path(OUT,"results/groups",paste0(groups,"_",suffix,".csv"));stopifnot(all(file.exists(files)))
    write_csv(do.call(rbind,lapply(files,read.csv,colClasses=c(sex="character"))),file.path(OUT,"results",paste0("all_",suffix,".csv")))
  }
  writeLines(c("Five-fold participant-blocked CV; every person's observations belong to one fold.",
    "Identical folds across outcomes within each sex. Seeds: F20261015; M20261016.",
    "Compare frozen besteligibleBIC, eligibleBICrunnerup, and bestconverged candidate from the previous six-family ladder.",
    "Population fixed-effect predictions only: predict(..., re.form=NA). No participant or cohort random effects used for held-out predictions.",
    "Primary metric sqrt(mean over participants(mean squared error over that participant's draws))), in percentage points.",
    "Secondary metric sqrt(mean squared error over all draws), also percentage points.",
    "IMPORTANT: This is an INTERNAL POST-SELECTION CHECK, because finalists were selected on the full data before folds. It is not nested cross-validation or independent validation; model selection is not changed by these scores.",
    "A model singular in a training fold is flagged and retained for transparent prediction comparison; it does not alter the full-data singularity-based operational selection rule."),file.path(OUT,"results/cv_methods.txt"))
  s<-read.csv(file.path(OUT,"results/all_selected.csv"),colClasses=c(sex="character"))
  cc<-list();vc<-list();saved_audit<-list()
  for(i in seq_len(nrow(s))) {
    r<-s[i,];f<-readRDS(file.path(OUT,"models",paste0(r$sex,"_",r$cell,"_",r$model_id,".rds")))
    co<-coef(summary(f));cc[[i]]<-data.frame(sex=r$sex,cell=r$cell,model_id=r$model_id,term=rownames(co),estimate=co[,1],standard_error=co[,2],t_value=co[,3])
    vv<-as.data.frame(VarCorr(f));vc[[i]]<-cbind(data.frame(sex=r$sex,cell=r$cell,model_id=r$model_id),vv)
    saved_audit[[i]]<-data.frame(sex=r$sex,cell=r$cell,model_id=r$model_id,n=nobs(f),BIC_difference=BIC(f)-r$BIC,singular=isSingular(f),formula=paste(deparse(formula(f)),collapse=" "))
  }
  saved_audit<-do.call(rbind,saved_audit)
  stopifnot(all(abs(saved_audit$BIC_difference)<1e-5),all(!saved_audit$singular),all(saved_audit$n==s$n))
  write_csv(saved_audit,file.path(OUT,"results/saved_model_audit.csv"))
  write_csv(do.call(rbind,cc),file.path(OUT,"results/selected_fixed_coefficients.csv"))
  write_csv(do.call(rbind,vc),file.path(OUT,"results/selected_random_components.csv"))
  cand<-read.csv(file.path(OUT,"results/all_candidates.csv"),colClasses=c(sex="character"))
  comparisons<-do.call(rbind,lapply(seq_len(nrow(s)),function(i){r<-s[i,]
    z<-cand[cand$sex==r$sex & cand$cell==r$cell & cand$fixed_id %in% c("age_yob_additive_linear","age_yob_additive_quadratic","age_yob_additive_cubic") &
      cand$random_id %in% c("id_RI","id_correlated_RI_RS") & cand$converged,];z<-z[which.min(z$BIC),]
    data.frame(sex=r$sex,cell=r$cell,expanded_model=r$model_id,expanded_formula=r$formula,expanded_BIC=r$BIC,
      old_six_model=z$model_id,old_six_formula=z$formula,old_six_BIC=z$BIC,BIC_improvement=z$BIC-r$BIC)}))
  write_csv(comparisons,file.path(OUT,"results/previous_six_comparison.csv"))
} else stop("Unknown phase")
