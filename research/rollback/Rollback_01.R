# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
options(stringsAsFactors=FALSE, width=180, warn=1)
suppressPackageStartupMessages(library(lme4))
args<-commandArgs(trailingOnly=TRUE)
OUT<-normalizePath(args[1],winslash='/',mustWork=TRUE)
phase<-args[2]
BASE<-Sys.getenv('WBC_BASELINE_DIR',file.path(getwd(),'private/baseline'))
PROG<-Sys.getenv('WBC_PROGRESS_DIR',file.path(getwd(),'private/progress'))
ROOT<-file.path(BASE,'master/expanded_lmer')
for(p in c('data','models','fold_models','results','figures','logs'))dir.create(file.path(OUT,p),showWarnings=FALSE)
wc<-function(x,p)write.csv(x,file.path(OUT,p),row.names=FALSE,na='')
cell_names<-c(eosi='Eosinophils',lymp='Lymphocytes',mono='Monocytes',neut='Neutrophils')
defs<-read.csv(file.path(BASE,'Eight_Selected_Model_Definitions.csv'),check.names=FALSE)
defs$key<-paste(defs$sex,defs$cell,sep='_')
defs$fixed_age_degree<-c(3,3,3,3,1,2,2,2)
getform<-function(s)as.formula(sub('^lmer\\((.*), data =.*$','\\1',s$exact_lmer_call))
keyfun<-function(d)paste(as.character(d$id),d$year,d$month,sep='|')
fixed_pred<-function(f,g){
 X<-model.matrix(delete.response(terms(nobars(formula(f)))),g)
 X<-X[,names(fixef(f)),drop=FALSE];V<-as.matrix(vcov(f))
 se<-sqrt(pmax(0,rowSums((X%*%V)*X)));mu<-drop(X%*%fixef(f))
 data.frame(fitted_pp=mu,se_pp=se,lower_pp=mu-qnorm(.975)*se,upper_pp=mu+qnorm(.975)*se)
}
good<-function(f){
 if(is.null(f))return(FALSE)
 messages<-f@optinfo$conv$lme4$messages
 all(f@optinfo$conv$opt==0) && !any(!grepl('boundary.*singular',messages)) && is.null(attr(getME(f,'X'),'col.dropped'))
}
atomic_save<-function(f,path){
 stopifnot(!file.exists(path));tmp<-paste0(path,'.tmp-',Sys.getpid())
 saveRDS(f,tmp);back<-readRDS(tmp);stopifnot(identical(class(back),class(f)))
 if(inherits(f,'merMod'))stopifnot(identical(fixef(f),fixef(back)),nobs(f)==nobs(back))
 stopifnot(file.rename(tmp,path))
}
fit_once<-function(form,d,optimizer,strict=FALSE){
 warnings<-messages<-character();err<-'';st<-proc.time()[3]
 opt<-if(optimizer=='bobyqa')list(maxfun=200000) else list(maxeval=200000,ftol_abs=1e-8,xtol_abs=1e-8)
 f<-tryCatch(withCallingHandlers(lmer(form,data=d,REML=FALSE,na.action=na.fail,
  control=lmerControl(optimizer=optimizer,calc.derivs=TRUE,optCtrl=opt)),
  warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')},
  message=function(m){messages<<-c(messages,conditionMessage(m));invokeRestart('muffleMessage')}),
  error=function(e){err<<-conditionMessage(e);NULL})
 list(fit=f,optimizer=optimizer,warnings=paste(unique(warnings),collapse=' | '),messages=paste(unique(messages),collapse=' | '),error=err,elapsed=unname(proc.time()[3]-st))
}
audit_row<-function(r,s,policy,fold=0L,attempt=1L){
 f<-r$fit;ok<-!is.null(f);g<-if(ok)f@optinfo$derivs$gradient else NULL
 h<-if(ok)f@optinfo$derivs$Hessian else NULL
 scaled<-if(length(g)&&!is.null(h))tryCatch(max(abs(solve(chol(h),g))),error=function(e)NA_real_) else NA_real_
 data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,policy=policy,fold=fold,attempt=attempt,
 formula=if(ok)paste(deparse(formula(f)),collapse=' ') else paste(deparse(getform(s)),collapse=' '),
 fixed_age_degree=s$fixed_age_degree,random_structure=s$random_description,
 n=if(ok)nobs(f) else NA_integer_,people=if(ok)unname(ngrps(f)[1]) else NA_integer_,
 optimizer=r$optimizer,converged=good(f),singular=if(ok)isSingular(f,tol=1e-4) else NA,
 fixed_rank_ok=if(ok)is.null(attr(getME(f,'X'),'col.dropped')) else FALSE,
 logLik=if(ok)as.numeric(logLik(f)) else NA_real_,residual_SD=if(ok)sigma(f) else NA_real_,
 scaled_gradient=scaled,convergence_messages=if(ok)paste(f@optinfo$conv$lme4$messages,collapse=' | ') else '',
 warnings=r$warnings,messages=r$messages,error=r$error,elapsed_seconds=r$elapsed)
}
fit_save<-function(d,s,policy,fold=0L){
 stem<-paste(s$key,s$model_id,policy,if(fold)paste0('fold',fold) else 'full',sep='_')
 path<-file.path(OUT,if(fold)'fold_models' else 'models',paste0(stem,'.rds'))
 auditpath<-file.path(OUT,'results',paste0(stem,'_attempts.csv'))
 if(file.exists(path))return(list(fit=readRDS(path),audit=read.csv(auditpath,check.names=FALSE),path=path))
 d<-droplevels(d);form<-getform(s);r1<-fit_once(form,d,'bobyqa');candidates<-list(r1)
 if(!good(r1$fit))candidates[[2]]<-fit_once(form,d,'nloptwrap',TRUE)
 ar<-do.call(rbind,lapply(seq_along(candidates),function(i)audit_row(candidates[[i]],s,policy,fold,i)))
 valid<-which(vapply(candidates,function(x)good(x$fit),logical(1)))
 if(!length(valid)){write.csv(ar,auditpath,row.names=FALSE);stop('No converged fit for ',stem)}
 selected<-valid[which.max(vapply(candidates[valid],function(x)as.numeric(logLik(x$fit)),numeric(1)))]
 ar$selected_attempt<-seq_along(candidates)==selected
 f<-candidates[[selected]]$fit
 stopifnot(nobs(f)==nrow(d),isFALSE(isREML(f)))
 atomic_save(f,path);write.csv(ar,auditpath,row.names=FALSE)
 cat(stem,'n=',nobs(f),'people=',unname(ngrps(f)[1]),'seconds=',round(sum(ar$elapsed_seconds),2),'singular=',isSingular(f,tol=1e-4),'\n');flush.console()
 list(fit=f,audit=ar,path=path)
}
if(phase=='prepare'){
 full<-readRDS(file.path(PROG,'raw_data_reconciliation_2026-12-06/PRIVATE_complete_raw_with_analysis_flags.rds'))
 restored<-full[full$year>=2004 & full$year<=2011,]
 restored<-restored[order(restored$id,restored$year,restored$month),]
 restored$id<-factor(restored$id);restored$sex<-factor(restored$sex,levels=c('F','M'))
 baseline<-droplevels(restored[!restored$early_three & !restored$later_eight,])
 supplied<-readRDS(file.path(ROOT,'results/analysis_data.rds'))
 stopifnot(nrow(restored)==public_expected("restored_records"),length(unique(restored$id))==public_expected("restored_people"),nrow(baseline)==public_expected("baseline_records"),length(unique(baseline$id))==public_expected("baseline_people"))
 stopifnot(!anyDuplicated(keyfun(restored)),setequal(keyfun(baseline),keyfun(supplied)))
 required<-c('id','sex','year','month','yob','age','a','b',paste0(names(cell_names),'_pp'))
 stopifnot(!anyNA(restored[,required]))
 m<-match(keyfun(supplied),keyfun(baseline))
 for(n in c('age','a','b',paste0(names(cell_names),'_pp')))stopifnot(max(abs(supplied[[n]]-baseline[[n]][m]))<1e-10)
 original_folds<-read.csv(file.path(ROOT,'results/participant_folds.csv'),colClasses=c(sex='character',id='character',fold='integer'))
 fm<-original_folds
 for(sex in c('F','M')){
  ids<-sort(unique(as.character(restored$id[restored$sex==sex])));extra<-setdiff(ids,fm$id)
  set.seed(if(sex=='F')2026120601 else 2026120602)
  for(id in extra){
   tab<-tabulate(fm$fold[fm$sex==sex],nbins=5);available<-which(tab==min(tab));fold<-available[sample.int(length(available),1)]
   fm<-rbind(fm,data.frame(sex=sex,id=id,fold=fold))
  }
 }
 stopifnot(nrow(fm)==public_expected("restored_people"),!anyDuplicated(fm$id))
 restored$fold<-fm$fold[match(as.character(restored$id),fm$id)]
 baseline$fold<-fm$fold[match(as.character(baseline$id),fm$id)]
 stopifnot(!anyNA(restored$fold))
 saveRDS(list(restored=restored,baseline=baseline),file.path(OUT,'data/PRIVATE_analysis_sets.rds'))
 wc(fm,'data/PRIVATE_participant_folds.csv');wc(defs,'results/exact_model_definitions.csv')
 grid<-read.csv(file.path(ROOT,'figures/selected_model_curves.csv'))
 stopifnot(nrow(grid)==2008)
 for(sex in c('F','M'))stopifnot(min(grid$age[grid$sex==sex])<40,max(grid$age[grid$sex==sex])>70)
 saveRDS(grid,file.path(OUT,'data/frozen_reference_grid.rds'))
 counts<-do.call(rbind,lapply(c('baseline','restored'),function(p){d<-get(p);do.call(rbind,lapply(c('F','M'),function(s){z<-d[d$sex==s,];data.frame(policy=p,sex=s,records=nrow(z),people=length(unique(z$id)),added_records=sum(z$early_three|z$later_eight),added_people=length(unique(z$id[z$early_three|z$later_eight])))}))}))
 wc(counts,'results/data_counts.csv');print(counts,row.names=FALSE)
 writeLines(capture.output(sessionInfo()),file.path(OUT,'sessionInfo.txt'))
 wc(data.frame(package=c('R','lme4','Matrix','minqa','nloptr'),version=c(as.character(getRversion()),vapply(c('lme4','Matrix','minqa','nloptr'),function(x)as.character(packageVersion(x)),character(1)))),'package_versions.csv')
 cat('Preparation passed. No fits in this phase.\n')
}
if(phase=='full'){
 sex<-args[3];ds<-readRDS(file.path(OUT,'data/PRIVATE_analysis_sets.rds'));audit<-list()
 for(i in which(defs$sex==sex))for(policy in c('baseline','restored')){
  s<-defs[i,];d<-ds[[policy]];d<-d[d$sex==sex,]
  r<-fit_save(d,s,policy);audit[[paste(s$key,policy)]]<-r$audit
 }
 wc(do.call(rbind,audit),paste0('results/full_fit_audit_',sex,'.csv'))
}
if(phase=='cv'){
 sex<-args[3];ds<-readRDS(file.path(OUT,'data/PRIVATE_analysis_sets.rds'));audit<-list()
 for(i in which(defs$sex==sex)){
  s<-defs[i,];predictions<-list()
  for(fold in 1:5){
   te<-ds$restored[ds$restored$sex==sex & ds$restored$fold==fold,]
   for(policy in c('baseline','restored')){
    tr<-ds[[policy]][ds[[policy]]$sex==sex & ds[[policy]]$fold!=fold,]
    stopifnot(!length(intersect(as.character(te$id),as.character(tr$id))))
    r<-fit_save(tr,s,policy,fold);f<-r$fit
    pred<-predict(f,newdata=te,re.form=NA,allow.new.levels=TRUE)
    predictions[[paste(policy,fold)]]<-data.frame(key=s$key,sex=sex,cell=s$cell,model_id=s$model_id,policy=policy,id=as.character(te$id),year=te$year,month=te$month,fold=fold,restored_person=te$early_three|te$later_eight,observed_pp=te[[paste0(s$cell,'_pp')]],predicted_pp=as.numeric(pred))
    audit[[paste(s$key,policy,fold)]]<-r$audit
   }
  }
  wc(do.call(rbind,predictions),paste0('results/PRIVATE_',s$key,'_cv_predictions.csv'))
 }
 wc(do.call(rbind,audit),paste0('results/cv_fit_audit_',sex,'.csv'))
}
