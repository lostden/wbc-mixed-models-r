# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
args<-commandArgs(trailingOnly=TRUE)
source(file.path(args[1],'Rollback_01.R'))
preview<-length(args)>=3L && args[3]=='preview'
curves<-read.csv(file.path(OUT,if(preview)'results/mean_curve_comparison.csv' else 'results/curve_comparison_with_paired_bootstrap.csv'))
effects<-read.csv(file.path(OUT,if(preview)'results/age40_to70_effect_comparison.csv' else 'results/effect_comparison_with_paired_bootstrap.csv'))
summary<-read.csv(file.path(OUT,'results/robustness_summary.csv'))
navy<-'#17324D';gray<-'#697783';sexcol<-c(F='#A53678',M='#087F8C')
ylim_mean<-ylim_delta<-list()
for(cell in names(cell_names)){
 z<-curves[curves$cell==cell,]
 yy<-range(z$baseline_lower_pp,z$baseline_upper_pp,z$restored_lower_pp,z$restored_upper_pp)
 if(cell %in% c('eosi','mono')){
  stopifnot(yy[1]>0);span<-diff(log10(yy));ylim_mean[[cell]]<-10^(log10(yy)+c(-.08,.08)*span)
 }else ylim_mean[[cell]]<-yy+c(-.1,.1)*diff(yy)
 yy<-range(0,z$change_pp,z$change_bootstrap_lower_pp,z$change_bootstrap_upper_pp)
 ylim_delta[[cell]]<-yy+c(-.08,.08)*diff(yy)
}
render<-function(name,w,h,draw){
 png(file.path(OUT,'figures',paste0(name,'.png')),width=w,height=h,res=180,type='cairo',bg='white');draw();dev.off()
 pdf(file.path(OUT,'figures',paste0(name,'.pdf')),width=w/180,height=h/180,family='Helvetica',useDingbats=FALSE);draw();dev.off()
}
panel<-function(s,delta=FALSE,small=FALSE){
 z<-curves[curves$sex==s$sex & curves$cell==s$cell,];col<-sexcol[[s$sex]]
 logaxis<-!delta && s$cell %in% c('eosi','mono')
 plot(z$age,z$baseline_fitted_pp,type='n',ylim=if(delta)ylim_delta[[s$cell]] else ylim_mean[[s$cell]],
  log=if(logaxis)'y' else '',xlab='Age at reference time (years)',
  ylab=if(delta)'Restored - baseline (percentage points)' else paste0('Predicted share (%)',if(logaxis)' | log axis' else ''),
  col.axis=navy,col.lab=navy,bty='l',las=1,cex.axis=.85,cex.lab=.9)
 grid(col='#E8EDF1',lty=1)
 if(delta){
  abline(h=0,col=gray,lty=2,lwd=1.3)
  polygon(c(z$age,rev(z$age)),c(z$change_bootstrap_lower_pp,rev(z$change_bootstrap_upper_pp)),col=adjustcolor(col,alpha.f=.16),border=NA)
  lines(z$age,z$change_pp,col=col,lwd=2.3)
 }else{
  polygon(c(z$age,rev(z$age)),c(z$baseline_lower_pp,rev(z$baseline_upper_pp)),col=adjustcolor(gray,alpha.f=.16),border=NA)
  polygon(c(z$age,rev(z$age)),c(z$restored_lower_pp,rev(z$restored_upper_pp)),col=adjustcolor(col,alpha.f=.15),border=NA)
  lines(z$age,z$baseline_fitted_pp,col=gray,lty=2,lwd=2.2)
  lines(z$age,z$restored_fitted_pp,col=col,lwd=2.4)
 }
 title(main=paste(if(s$sex=='F')'Female' else 'Male',cell_names[[s$cell]],'|',s$model_id),adj=0,col.main=navy,cex.main=if(small)1.04 else 1.1)
 if(delta){
  sm<-summary[summary$key==s$key,]
  mtext(sprintf('Maximum grid change: %.4f pp',sm$Dmax_pp),side=3,line=.1,adj=1,cex=if(small).7 else .82,col=navy)
 }else if(!small)legend('topleft',legend=c('Current baseline','All 11 restored'),col=c(gray,col),lty=c(2,1),lwd=2.2,bty='n',cex=.85)
}
order<-as.vector(t(outer(names(cell_names),c('F','M'),function(c,s)paste(s,c,sep='_'))))
render('Eight_Model_Curve_Comparison',3200,2700,function(){
 par(mfrow=c(4,2),mar=c(4.0,4.8,2.5,1.0),mgp=c(2.2,.7,0),oma=c(3.3,0,3.5,0),family='sans')
 for(key in order)panel(defs[defs$key==key,],small=TRUE)
 mtext('Rollback 1: restore all 11 participants',outer=TRUE,side=3,line=1.5,cex=1.6,font=2,col=navy)
 mtext('2004-2011 | Same eight specifications | Dashed gray: baseline; solid color: restored',outer=TRUE,side=3,line=.15,cex=1.0,col=navy)
 mtext('Shading: pointwise model-based 95% intervals for the mean. Matching female/male ranges within cell type.',outer=TRUE,side=1,line=1.0,cex=.88,col=navy)
 mtext('Reference calendar time 2008.583; age and birth year vary jointly. Associations, not causal aging effects.',outer=TRUE,side=1,line=2.1,cex=.88,col=navy)
})
if(preview){cat('Rendered mean-curve overview for visual review; bootstrap panels pending.\n');quit(status=0)}
render('Eight_Model_Curve_Changes',3200,2700,function(){
 par(mfrow=c(4,2),mar=c(4.0,5.0,2.5,1.0),mgp=c(2.2,.7,0),oma=c(3.4,0,3.5,0),family='sans')
 for(key in order)panel(defs[defs$key==key,],delta=TRUE,small=TRUE)
 mtext('How much did the mean curves move?',outer=TRUE,side=3,line=1.5,cex=1.6,font=2,col=navy)
 mtext('Restored minus baseline | Linear percentage-point scale | Dashed horizontal line: no change',outer=TRUE,side=3,line=.15,cex=1.0,col=navy)
 mtext('Shading: pointwise percentile 95% intervals from 399 paired participant resamples; not simultaneous bands.',outer=TRUE,side=1,line=1.0,cex=.86,col=navy)
 mtext('Fixed model specifications and reference grid. Model selection and instrument-era sensitivity are not assessed here.',outer=TRUE,side=1,line=2.1,cex=.86,col=navy)
})
for(i in seq_len(nrow(defs))){
 s<-defs[i,]
 render(paste0(s$key,'_',s$model_id,'_Rollback_Comparison'),2800,1250,function(){
  par(mfrow=c(1,2),mar=c(4.2,5.2,3.2,1.1),mgp=c(2.3,.7,0),oma=c(4.2,0,2.0,0),family='sans')
  panel(s);panel(s,delta=TRUE)
  mtext('Rollback 1 | 2004-2011 | All 11 participants restored',side=3,outer=TRUE,line=.6,cex=1.2,font=2,col=navy)
  form<-paste(deparse(getform(s)),collapse=' ')
  mtext(form,side=1,outer=TRUE,line=.4,cex=.86,col=navy)
  mtext(paste('Age degree',s$fixed_age_degree,'|',s$random_description,'| a=(age-50)/10; b=(birth year-1950)/10'),side=1,outer=TRUE,line=1.5,cex=.83,col=navy)
  mtext('Left: model-based mean intervals. Right: paired participant-bootstrap change intervals. Both pointwise 95%.',side=1,outer=TRUE,line=2.6,cex=.8,col=navy)
 })
}
render('Change_in_Age40_to70_Association',2600,1600,function(){
 e<-effects[match(order,effects$key),];y<-rev(seq_len(nrow(e)))
 xr<-range(0,e$change_paired_cluster_lower_pp,e$change_paired_cluster_upper_pp,e$change_pp);xr<-xr+c(-.1,.1)*diff(xr)
 par(mar=c(5.5,15,4.8,2.2),oma=c(2,0,0,0),family='sans')
 plot(e$change_pp,y,xlim=xr,ylim=c(.5,8.5),yaxt='n',pch=16,cex=1.4,col=sexcol[e$sex],xlab='Change in age70-minus-age40 association (percentage points)',ylab='',bty='l',col.axis=navy,col.lab=navy)
 abline(v=0,lty=2,col=gray)
 segments(e$change_paired_cluster_lower_pp,y,e$change_paired_cluster_upper_pp,y,col=sexcol[e$sex],lwd=2)
 points(e$change_pp,y,pch=16,cex=1.4,col=sexcol[e$sex])
 axis(2,at=y,labels=paste(ifelse(e$sex=='F','Female','Male'),cell_names[e$cell],e$model_id),las=1,tick=FALSE,col.axis=navy,cex.axis=.9)
 title(main='Sensitivity of the age40-to70 association',adj=0,col.main=navy,cex.main=1.5)
 mtext('Restored-data estimate minus the current-baseline estimate',side=3,line=.7,adj=0,cex=.95,col=navy)
 mtext('Intervals: 399 paired participant-bootstrap resamples; exploratory and conditional on the selected specifications.',outer=TRUE,side=1,line=.2,cex=.83,col=navy)
})
wc(data.frame(cell=names(cell_names),mean_ymin=vapply(ylim_mean,'[',numeric(1),1),mean_ymax=vapply(ylim_mean,'[',numeric(1),2),mean_axis=ifelse(names(cell_names)%in%c('eosi','mono'),'log10 display','linear'),change_ymin=vapply(ylim_delta,'[',numeric(1),1),change_ymax=vapply(ylim_delta,'[',numeric(1),2)),'results/figure_axis_ranges.csv')
cat('Rendered 11 scientific figures in PNG and PDF from R.\n')
