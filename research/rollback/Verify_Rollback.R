# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Independent reconstruction from original source CSVs and saved output checks.
options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages(library(lme4))
args<-commandArgs(trailingOnly=TRUE);out<-normalizePath(args[1],winslash='/',mustWork=TRUE)
base<-'private/baseline'
rawdir<-'private/progress/raw_data_reconciliation_2026-12-06/source'
files<-c(eosi='eosinophils.csv',lymp='lymphocytes.csv',mono='monocytes.csv',neut='neutrophils.csv')
parts<-lapply(names(files),function(cell){d<-read.csv(file.path(rawdir,files[cell]));names(d)[4]<-paste0(cell,'_count');d})
raw<-Reduce(function(a,b)merge(a,b,by=c('id','year','month'),all=FALSE),parts)
raw<-raw[raw$year>=2004 & raw$year<=2011,]
cohort<-read.csv(file.path(rawdir,'cohort.csv'));m<-match(raw$id,cohort$id)
raw$sex<-cohort$sex[m];raw$yob<-cohort$yob[m]
raw$age<-raw$year+(raw$month-1)/12-(raw$yob+.5);raw$a<-(raw$age-50)/10;raw$b<-(raw$yob-1950)/10
raw<-raw[order(raw$id,raw$year,raw$month),]
for(cell in names(files))raw[[paste0(cell,'_pp')]]<-100*raw[[paste0(cell,'_count')]]/rowSums(raw[,paste0(names(files),'_count')])
excluded <- public_exclusions()
checks<-list();check<-function(name,ok,detail='')checks[[length(checks)+1L]]<<-data.frame(check=name,pass=isTRUE(ok),detail=as.character(detail))
check('Independent raw inner join yields restored [dataset-specific count] rows',nrow(raw)==public_expected("restored_records"),nrow(raw))
check('Independent raw inner join yields restored [dataset-specific count] people',length(unique(raw$id))==public_expected("restored_people"))
check('All eleven documented IDs present',all(excluded %in% raw$id))
check('Exactly 402 records restored',sum(raw$id %in% excluded)==402)
defs<-read.csv(file.path(out,'results/exact_model_definitions.csv'))
for(i in seq_len(nrow(defs))){
 s<-defs[i,];d<-raw[raw$sex==s$sex,];f<-readRDS(file.path(out,'models',paste0(s$key,'_',s$model_id,'_restored_full.rds')))
 original<-readRDS(file.path(base,'master/expanded_lmer/models',paste0(s$key,'_',s$model_id,'.rds')))
 mf<-model.frame(f);form<-as.formula(sub('^lmer\\((.*), data =.*$','\\1',s$exact_lmer_call))
 expectedX<-model.matrix(delete.response(terms(reformulas::nobars(form))),d)
 check(paste(s$key,'all sex-specific raw records fitted'),nobs(f)==nrow(d))
 check(paste(s$key,'participant grouping matches raw rows'),identical(as.character(mf$id),as.character(d$id)))
 check(paste(s$key,'outcome equals original four-cell shares'),max(abs(model.response(mf)-d[[paste0(s$cell,'_pp')]]))<1e-10)
 check(paste(s$key,'exact fixed design matrix'),identical(colnames(getME(f,'X')),colnames(expectedX)) && max(abs(getME(f,'X')-expectedX))<1e-12)
 check(paste(s$key,'random structure matches baseline'),identical(unname(getME(f,'cnms')),unname(getME(original,'cnms')))&&identical(names(getME(f,'flist')),names(getME(original,'flist'))))
 check(paste(s$key,'maximum likelihood retained'),!isREML(f))
 check(paste(s$key,'full rank and nonsingular'),is.null(attr(getME(f,'X'),'col.dropped'))&&!isSingular(f,tol=1e-4))
 check(paste(s$key,'successful optimizer'),all(f@optinfo$conv$opt==0)&&!length(f@optinfo$conv$lme4$messages))
 p<-read.csv(file.path(out,'results',paste0('PRIVATE_',s$key,'_cv_predictions.csv')),colClasses=c(id='character'))
 fm<-read.csv(file.path(out,'data/PRIVATE_participant_folds.csv'),colClasses=c(id='character'))
 for(policy in c('baseline','restored')){
  z<-p[p$policy==policy,]
  check(paste(s$key,policy,'every restored record tested exactly once'),nrow(z)==nrow(d)&&!anyDuplicated(paste(z$id,z$year,z$month)))
  check(paste(s$key,policy,'test folds match fixed map'),all(z$fold==fm$fold[match(z$id,fm$id)]))
  for(k in 1:5){
   ff<-readRDS(file.path(out,'fold_models',paste0(s$key,'_',s$model_id,'_',policy,'_fold',k,'.rds')))
   check(paste(s$key,policy,'fold',k,'no participant leakage'),!any(as.character(model.frame(ff)$id) %in% z$id[z$fold==k]))
  }
 }
 b<-readRDS(file.path(out,'bootstrap',paste0(s$key,'_paired_bootstrap.rds')))
 check(paste(s$key,'bootstrap minimum success rate'),sum(b$audit$paired_success)>=380)
 lens<-table(d$id);ids<-names(lens)
 expectedn<-vapply(seq_len(399),function(j){set.seed(if(s$sex=='F')6100000L+j else 6200000L+j);draw<-sample.int(length(lens),length(lens),replace=TRUE);c(restored=sum(lens[draw]),baseline=sum(lens[draw][!as.numeric(ids[draw])%in%excluded]))},numeric(2))
 check(paste(s$key,'bootstrap counts reproduce fixed seeds'),all(expectedn['restored',]==b$audit$restored_records)&&all(expectedn['baseline',]==b$audit$baseline_records))
}
curves<-read.csv(file.path(out,'results/curve_comparison_with_paired_bootstrap.csv'))
summary<-read.csv(file.path(out,'results/robustness_summary.csv'))
effects<-read.csv(file.path(out,'results/effect_comparison_with_paired_bootstrap.csv'))
for(key in defs$key){
 s<-defs[defs$key==key,];z<-curves[curves$sex==s$sex & curves$cell==s$cell,];r<-summary[summary$key==key,]
 check(paste(key,'Dmax matches emitted curves'),abs(max(abs(z$restored_fitted_pp-z$baseline_fitted_pp))-r$Dmax_pp)<1e-10)
 check(paste(key,'curve change intervals finite and ordered'),all(is.finite(z$change_bootstrap_lower_pp))&&all(z$change_bootstrap_lower_pp<=z$change_bootstrap_upper_pp))
 e<-effects[effects$key==key,]
 check(paste(key,'effect delta arithmetic'),abs(e$change_pp-(e$restored_estimate_pp-e$baseline_estimate_pp))<1e-10)
}
check('PNG figure count',length(list.files(file.path(out,'figures'),pattern='\\.png$'))==11)
check('PDF figure count',length(list.files(file.path(out,'figures'),pattern='\\.pdf$'))==11)
checks<-do.call(rbind,checks);write.csv(checks,file.path(out,'results/independent_verification.csv'),row.names=FALSE)
cat('Independent verification:',sum(checks$pass),'/',nrow(checks),'PASS\n')
if(any(!checks$pass)){print(checks[!checks$pass,],row.names=FALSE);quit(status=1)}
