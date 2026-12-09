# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Paired cluster bootstrap of restored and baseline exclusion policies.
# The sourcing phase 'bootstrap' loads helpers only and launches no full/CV fits.
args<-commandArgs(trailingOnly=TRUE)
source(file.path(args[1],'Rollback_01.R'))
group<-args[3];B<-as.integer(args[4]);stopifnot(B==399L)
s<-defs[defs$key==group,];stopifnot(nrow(s)==1)
dir.create(file.path(OUT,'bootstrap'),showWarnings=FALSE)
final<-file.path(OUT,'bootstrap',paste0(group,'_paired_bootstrap.rds'))
if(file.exists(final)){cat('Completed bootstrap already exists:',group,'\n');quit(status=0)}
ds<-readRDS(file.path(OUT,'data/PRIVATE_analysis_sets.rds'))
d<-droplevels(ds$restored[ds$restored$sex==s$sex,])
rows<-split(seq_len(nrow(d)),d$id,drop=TRUE)
grid0<-readRDS(file.path(OUT,'data/frozen_reference_grid.rds'))
grid<-grid0[grid0$sex==s$sex & grid0$cell==s$cell,]
ref<-unique(grid$time_ref);stopifnot(length(ref)==1)
cg<-data.frame(age=c(40,70));cg$yob<-ref-cg$age-.5;cg$a<-(cg$age-50)/10;cg$b<-(cg$yob-1950)/10
form<-getform(s)
checkpoint<-file.path(OUT,'bootstrap',paste0(group,'_checkpoint.rds'))
if(file.exists(checkpoint)){
 ans<-readRDS(checkpoint);start<-nrow(ans$audit)+1L
}else{
 ans<-list(key=group,sex=s$sex,cell=s$cell,model_id=s$model_id,B=B,age=grid$age,
 baseline=matrix(NA_real_,B,nrow(grid)),restored=matrix(NA_real_,B,nrow(grid)),
 baseline_contrast=rep(NA_real_,B),restored_contrast=rep(NA_real_,B),audit=data.frame())
 start<-1L
}
fit_boot<-function(dd){
 rr<-list(fit_once(form,droplevels(dd),'bobyqa'))
 if(!good(rr[[1]]$fit))rr[[2]]<-fit_once(form,droplevels(dd),'nloptwrap',TRUE)
 ix<-which(vapply(rr,function(x)good(x$fit),logical(1)))
 chosen<-if(length(ix))ix[which.max(vapply(rr[ix],function(x)as.numeric(logLik(x$fit)),numeric(1)))] else NA_integer_
 list(fit=if(is.na(chosen))NULL else rr[[chosen]]$fit,
 warnings=paste(unique(vapply(rr,function(x)paste(x$warnings,x$messages,x$error,sep=' | '),character(1))),collapse=' || '),
 attempts=length(rr),seconds=sum(vapply(rr,'[[',numeric(1),'elapsed')))
}
for(b in seq.int(start,B)){
 seed<-if(s$sex=='F')6100000L+b else 6200000L+b
 set.seed(seed);draw<-sample.int(length(rows),length(rows),replace=TRUE)
 ix<-unlist(rows[draw],use.names=FALSE);dd<-d[ix,]
 dd$id<-factor(rep(seq_along(draw),lengths(rows[draw])))
 bb<-droplevels(dd[!dd$early_three & !dd$later_eight,])
 br<-fit_boot(bb);rr<-fit_boot(dd);ok<-!is.null(br$fit)&&!is.null(rr$fit)
 if(ok){
  ans$baseline[b,]<-as.numeric(predict(br$fit,newdata=grid,re.form=NA,allow.new.levels=TRUE))
  ans$restored[b,]<-as.numeric(predict(rr$fit,newdata=grid,re.form=NA,allow.new.levels=TRUE))
  ans$baseline_contrast[b]<-diff(predict(br$fit,newdata=cg,re.form=NA,allow.new.levels=TRUE))
  ans$restored_contrast[b]<-diff(predict(rr$fit,newdata=cg,re.form=NA,allow.new.levels=TRUE))
 }
 ans$audit<-rbind(ans$audit,data.frame(key=group,replicate=b,seed=seed,paired_success=ok,
  baseline_records=nrow(bb),restored_records=nrow(dd),
  baseline_singular=if(!is.null(br$fit))isSingular(br$fit,tol=1e-4) else NA,
  restored_singular=if(!is.null(rr$fit))isSingular(rr$fit,tol=1e-4) else NA,
  baseline_attempts=br$attempts,restored_attempts=rr$attempts,
  elapsed_seconds=br$seconds+rr$seconds,baseline_warnings=br$warnings,restored_warnings=rr$warnings))
 if(b%%25L==0L||b==B){
  saveRDS(ans,checkpoint)
  write.csv(ans$audit,file.path(OUT,'bootstrap',paste0(group,'_audit.csv')),row.names=FALSE)
  cat(group,'paired bootstrap',b,'/',B,'successful',sum(ans$audit$paired_success),'\n');flush.console()
 }
}
stopifnot(sum(ans$audit$paired_success)>=ceiling(.95*B))
atomic_save(ans,final)
cat('Finished',group,'with',sum(ans$audit$paired_success),'successful pairs\n')
