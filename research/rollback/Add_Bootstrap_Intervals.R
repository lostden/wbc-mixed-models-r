# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
args<-commandArgs(trailingOnly=TRUE)
source(file.path(args[1],'Rollback_01.R'))
curves<-read.csv(file.path(OUT,'results/mean_curve_comparison.csv'))
effects<-read.csv(file.path(OUT,'results/age40_to70_effect_comparison.csv'))
summaries<-list();all_audit<-list()
for(i in seq_len(nrow(defs))){
 s<-defs[i,];b<-readRDS(file.path(OUT,'bootstrap',paste0(s$key,'_paired_bootstrap.rds')))
 ok<-b$audit$paired_success;stopifnot(sum(ok)>=380,nrow(b$audit)==399)
 ix<-which(curves$sex==s$sex & curves$cell==s$cell)
 stopifnot(max(abs(curves$age[ix]-b$age))<1e-10)
 delta<-b$restored[ok,,drop=FALSE]-b$baseline[ok,,drop=FALSE]
 q<-apply(delta,2,quantile,probs=c(.025,.975))
 curves$change_bootstrap_lower_pp[ix]<-q[1,]
 curves$change_bootstrap_upper_pp[ix]<-q[2,]
 curves$change_bootstrap_median_pp[ix]<-apply(delta,2,median)
 ei<-which(effects$key==s$key)
 bq<-quantile(b$baseline_contrast[ok],c(.025,.975));rq<-quantile(b$restored_contrast[ok],c(.025,.975))
 dq<-quantile(b$restored_contrast[ok]-b$baseline_contrast[ok],c(.025,.975))
 effects$baseline_cluster_lower_pp[ei]<-bq[1];effects$baseline_cluster_upper_pp[ei]<-bq[2]
 effects$restored_cluster_lower_pp[ei]<-rq[1];effects$restored_cluster_upper_pp[ei]<-rq[2]
 effects$change_paired_cluster_lower_pp[ei]<-dq[1];effects$change_paired_cluster_upper_pp[ei]<-dq[2]
 effects$successful_resamples[ei]<-sum(ok)
 summaries[[s$key]]<-data.frame(key=s$key,sex=s$sex,cell=s$cell,model_id=s$model_id,requested_pairs=399,successful_pairs=sum(ok),failed_pairs=sum(!ok),baseline_singular_replicates=sum(b$audit$baseline_singular,na.rm=TRUE),restored_singular_replicates=sum(b$audit$restored_singular,na.rm=TRUE),baseline_extra_attempts=sum(b$audit$baseline_attempts-1),restored_extra_attempts=sum(b$audit$restored_attempts-1),total_fit_attempts=sum(b$audit$baseline_attempts+b$audit$restored_attempts),change_effect_lower_pp=dq[1],change_effect_upper_pp=dq[2])
 all_audit[[s$key]]<-b$audit
}
wc(curves,'results/curve_comparison_with_paired_bootstrap.csv')
wc(effects,'results/effect_comparison_with_paired_bootstrap.csv')
wc(do.call(rbind,summaries),'results/bootstrap_summary.csv')
wc(do.call(rbind,all_audit),'results/bootstrap_all_attempts_summary.csv')
print(do.call(rbind,summaries),row.names=FALSE)
