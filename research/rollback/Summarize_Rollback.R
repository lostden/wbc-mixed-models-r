# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
args<-commandArgs(trailingOnly=TRUE)
source(file.path(args[1],'Rollback_01.R'))
ds<-readRDS(file.path(OUT,'data/PRIVATE_analysis_sets.rds'))
grid0<-readRDS(file.path(OUT,'data/frozen_reference_grid.rds'))
curves<-effects<-summaries<-reproduction<-r2rows<-coefs<-cvrows<-cvdelta<-validation<-list()
verify<-function(test,pass,detail='')validation[[length(validation)+1L]]<<-data.frame(test=test,pass=isTRUE(pass),detail=as.character(detail))
contrast<-function(f,g){
 X<-model.matrix(delete.response(terms(nobars(formula(f)))),g)[,names(fixef(f)),drop=FALSE]
 cvec<-X[2,]-X[1,];est<-sum(cvec*fixef(f));se<-sqrt(drop(t(cvec)%*%as.matrix(vcov(f))%*%cvec))
 c(estimate=est,se=se,lower=est-qnorm(.975)*se,upper=est+qnorm(.975)*se)
}
r2calc<-function(f,d){
 vf<-var(as.numeric(predict(f,re.form=NA)))
 vr<-sigma(f)^2*mean(Matrix::colSums((getME(f,'Lambdat')%*%getME(f,'Zt'))^2))
 vr_check<-0
 for(vc in VarCorr(f)){
  nm<-colnames(vc);Z<-matrix(NA_real_,nrow(d),length(nm),dimnames=list(NULL,nm))
  for(j in seq_along(nm))Z[,j]<-if(nm[j]=='(Intercept)')1 else d[[nm[j]]]
  vr_check<-vr_check+mean(rowSums((Z%*%as.matrix(vc))*Z))
 }
 verify('Random variance calculation agrees with VarCorr',abs(vr-vr_check)<1e-8,abs(vr-vr_check))
 ve<-sigma(f)^2;tot<-vf+vr+ve
 data.frame(fixed_variance=vf,mean_random_variance=vr,residual_variance=ve,marginal_R2=vf/tot,conditional_R2=(vf+vr)/tot)
}
for(i in seq_len(nrow(defs))){
 s<-defs[i,];g<-grid0[grid0$sex==s$sex & grid0$cell==s$cell,]
 old<-readRDS(file.path(ROOT,'models',paste0(s$key,'_',s$model_id,'.rds')))
 refit<-readRDS(file.path(OUT,'models',paste0(s$key,'_',s$model_id,'_baseline_full.rds')))
 restored<-readRDS(file.path(OUT,'models',paste0(s$key,'_',s$model_id,'_restored_full.rds')))
 po<-fixed_pred(old,g);pb<-fixed_pred(refit,g);pr<-fixed_pred(restored,g)
 verify(paste(s$key,'reference curve reproduces saved table'),max(abs(po$fitted_pp-g$fitted_pp))<1e-8)
 verify(paste(s$key,'restored prediction matrix agrees with predict'),max(abs(pr$fitted_pp-predict(restored,newdata=g,re.form=NA,allow.new.levels=TRUE)))<1e-9)
 verify(paste(s$key,'baseline rerun agrees numerically'),max(abs(po$fitted_pp-pb$fitted_pp))<1e-4 && abs(as.numeric(logLik(old)-logLik(refit)))<.01)
 reproduction[[s$key]]<-data.frame(key=s$key,model_id=s$model_id,supplied_logLik=as.numeric(logLik(old)),rerun_logLik=as.numeric(logLik(refit)),difference_logLik=as.numeric(logLik(refit)-logLik(old)),max_coefficient_difference=max(abs(fixef(old)-fixef(refit))),max_curve_difference_pp=max(abs(po$fitted_pp-pb$fitted_pp)),max_se_difference_pp=max(abs(po$se_pp-pb$se_pp)))
 curve<-g[,c('sex','cell','model_id','time_ref','age','yob','a','b')]
 for(n in names(po)){curve[[paste0('baseline_',n)]]<-po[[n]];curve[[paste0('restored_',n)]]<-pr[[n]]}
 curve$change_pp<-pr$fitted_pp-po$fitted_pp
 curves[[s$key]]<-curve
 d<-curve$change_pp;k<-which.max(abs(d))
 cg<-data.frame(age=c(40,70));cg$yob<-unique(g$time_ref)-cg$age-.5;cg$a<-(cg$age-50)/10;cg$b<-(cg$yob-1950)/10
 eo<-contrast(old,cg);er<-contrast(restored,cg);eb<-contrast(refit,cg)
 effects[[s$key]]<-data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,contrast='age70 minus age40 at fixed reference calendar time',time_ref=unique(g$time_ref),baseline_estimate_pp=eo[1],baseline_se_pp=eo[2],baseline_lower_pp=eo[3],baseline_upper_pp=eo[4],restored_estimate_pp=er[1],restored_se_pp=er[2],restored_lower_pp=er[3],restored_upper_pp=er[4],change_pp=er[1]-eo[1],change_vs_runtime_baseline_pp=er[1]-eb[1])
 summaries[[s$key]]<-data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,fixed_age_degree=s$fixed_age_degree,random_structure=s$random_description,age_min=min(g$age),age_max=max(g$age),Dmax_pp=max(abs(d)),Dmax_age=g$age[k],signed_change_at_Dmax_pp=d[k],RMS_curve_change_pp=sqrt(mean(d^2)),mean_absolute_curve_change_pp=mean(abs(d)),baseline_mean_ci_width_pp=mean(po$upper_pp-po$lower_pp),restored_mean_ci_width_pp=mean(pr$upper_pp-pr$lower_pp),mean_ci_width_change_percent=100*(mean(pr$upper_pp-pr$lower_pp)/mean(po$upper_pp-po$lower_pp)-1),baseline_contrast_pp=eo[1],restored_contrast_pp=er[1],contrast_change_pp=er[1]-eo[1])
 for(policy in c('supplied_baseline','baseline_refit','restored')){
  f<-switch(policy,supplied_baseline=old,baseline_refit=refit,restored=restored)
  dat<-if(policy=='restored')ds$restored else ds$baseline;dat<-dat[dat$sex==s$sex,]
  r2rows[[paste(s$key,policy)]]<-cbind(data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,policy=policy,records=nobs(f),participants=unname(ngrps(f)[1]),singular=isSingular(f,tol=1e-4),residual_SD_pp=sigma(f),conditional_training_RMSE_pp=sqrt(mean(residuals(f)^2))),r2calc(f,dat))
  be<-fixef(f);se<-sqrt(diag(vcov(f)))
  coefs[[paste(s$key,policy)]]<-data.frame(key=s$key,model_id=s$model_id,policy=policy,term=names(be),estimate=as.numeric(be),se=as.numeric(se),lower=be-qnorm(.975)*se,upper=be+qnorm(.975)*se)
 }
 cv<-read.csv(file.path(OUT,'results',paste0('PRIVATE_',s$key,'_cv_predictions.csv')),colClasses=c(id='character'))
 bp<-cv[cv$policy=='baseline',];rp<-cv[cv$policy=='restored',];m<-match(keyfun(bp),keyfun(rp));rp<-rp[m,]
 verify(paste(s$key,'paired test observations identical'),nrow(bp)==nrow(rp)&&!anyNA(m)&&all(bp$observed_pp==rp$observed_pp)&&all(bp$fold==rp$fold))
 ebase<-bp$predicted_pp-bp$observed_pp;erest<-rp$predicted_pp-rp$observed_pp
 err<-data.frame(id=bp$id,restored_person=bp$restored_person,base_sq=ebase^2,rest_sq=erest^2,base_abs=abs(ebase),rest_abs=abs(erest),base_bias=ebase,rest_bias=erest)
 person<-aggregate(err[,3:8],list(id=err$id,restored_person=err$restored_person),mean)
 wc(person,paste0('results/PRIVATE_',s$key,'_participant_cv_errors.csv'))
 for(subgroup in c('all_restored_population','previously_retained','restored_11_only')){
  ix<-switch(subgroup,all_restored_population=rep(TRUE,nrow(person)),previously_retained=!person$restored_person,restored_11_only=person$restored_person)
  z<-person[ix,];drawix<-switch(subgroup,all_restored_population=rep(TRUE,nrow(err)),previously_retained=!err$restored_person,restored_11_only=err$restored_person)
  zd<-err[drawix,];np<-nrow(z);stopifnot(np>0)
  a<-sqrt(mean(z$base_sq));b<-sqrt(mean(z$rest_sq));ma<-mean(z$base_abs);mb<-mean(z$rest_abs)
  for(policy in c('baseline','restored')){
   cvrows[[paste(s$key,subgroup,policy)]]<-data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,subgroup=subgroup,policy=policy,people=np,records=nrow(zd),participant_equal_RMSE_pp=if(policy=='baseline')a else b,participant_equal_MAE_pp=if(policy=='baseline')ma else mb,participant_equal_bias_pp=if(policy=='baseline')mean(z$base_bias) else mean(z$rest_bias),draw_weighted_RMSE_pp=sqrt(mean(if(policy=='baseline')zd$base_sq else zd$rest_sq)),draw_weighted_MAE_pp=mean(if(policy=='baseline')zd$base_abs else zd$rest_abs))
  }
  set.seed(7100000L+i*10L+match(subgroup,c('all_restored_population','previously_retained','restored_11_only')))
  boot<-replicate(5000,{j<-sample.int(np,np,replace=TRUE);aa<-sqrt(mean(z$base_sq[j]));bb<-sqrt(mean(z$rest_sq[j]));c(RMSE=bb-aa,MAE=mean(z$rest_abs[j]-z$base_abs[j]),relative_RMSE=100*(bb/aa-1))})
  qs<-apply(boot,1,quantile,probs=c(.025,.975))
  cvdelta[[paste(s$key,subgroup)]]<-data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,subgroup=subgroup,people=np,records=nrow(zd),baseline_RMSE_pp=a,restored_RMSE_pp=b,delta_RMSE_pp=b-a,delta_RMSE_lower_pp=qs[1,'RMSE'],delta_RMSE_upper_pp=qs[2,'RMSE'],relative_RMSE_change_percent=100*(b/a-1),relative_RMSE_lower_percent=qs[1,'relative_RMSE'],relative_RMSE_upper_percent=qs[2,'relative_RMSE'],baseline_MAE_pp=ma,restored_MAE_pp=mb,delta_MAE_pp=mb-ma,delta_MAE_lower_pp=qs[1,'MAE'],delta_MAE_upper_pp=qs[2,'MAE'],resamples=5000)
 }
 cat('Summarized',s$key,'Dmax',format(summaries[[s$key]]$Dmax_pp,digits=5),'pp\n');flush.console()
}
wc(do.call(rbind,curves),'results/mean_curve_comparison.csv')
wc(do.call(rbind,effects),'results/age40_to70_effect_comparison.csv')
wc(do.call(rbind,summaries),'results/robustness_summary.csv')
wc(do.call(rbind,reproduction),'results/baseline_runtime_reproduction.csv')
wc(do.call(rbind,r2rows),'results/model_fit_statistics.csv')
wc(do.call(rbind,coefs),'results/fixed_effect_coefficients.csv')
wc(do.call(rbind,cvrows),'results/cv_scores.csv')
wc(do.call(rbind,cvdelta),'results/cv_score_changes_paired_resampling.csv')
vr<-do.call(rbind,validation);wc(vr,'results/summary_verification.csv')
cat('Summary checks:',sum(vr$pass),'/',nrow(vr),'PASS\n')
if(any(!vr$pass)){print(vr[!vr$pass,]);quit(status=1)}
