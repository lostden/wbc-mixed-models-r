# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Density follow-up: descriptive KDE and count-sized bin means. No model fitting.
options(stringsAsFactors=FALSE,width=180,warn=1)
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2)
ROOT<-normalizePath(args[1],mustWork=TRUE);RUN<-normalizePath(args[2],mustWork=TRUE)
OUT<-file.path(RUN,'figures');dir.create(OUT,showWarnings=FALSE)
library(lme4);library(MASS)
for(fun in c('lmer','glmer','nlmer','refit','update.merMod'))trace(fun,where=asNamespace('lme4'),tracer=quote(stop('Model fitting is prohibited in this figure run.')),print=FALSE)
warnings_seen<-character()
withCallingHandlers({
d<-readRDS(file.path(ROOT,'master/expanded_lmer/results/analysis_data.rds'))
stopifnot(nrow(d)==public_expected("baseline_records"),length(unique(d$id))==public_expected("baseline_people"),all(is.finite(d$age)))
selected<-read.csv(file.path(ROOT,'Eight_Selected_Model_Definitions.csv'))
cells<-c('eosi','lymp','mono','neut');keys<-c(paste('F',cells,sep='_'),paste('M',cells,sep='_'))
selected<-selected[match(keys,paste(selected$sex,selected$cell,sep='_')),]
cell_names<-c(eosi='Eosinophils',lymp='Lymphocytes',mono='Monocytes',neut='Neutrophils')
sex_names<-c(F='Female',M='Male');colors<-c(F='#A53678',M='#087F8C')
navy<-'#17324D';gray<-'#75818B';time_ref<-median(d$time)
objects<-list();curve_rows<-list();bin_rows<-list();crosschecks<-list()
for(i in seq_len(8)){
 s<-selected[i,];key<-keys[i];dd<-droplevels(d[d$sex==s$sex,])
 f<-readRDS(file.path(ROOT,'master/expanded_lmer/models',paste0(key,'_',s$model_id,'.rds')))
 stopifnot(inherits(f,'lmerMod'),nobs(f)==nrow(dd),max(abs(model.response(model.frame(f))-dd[[paste0(s$cell,'_pp')]]))<1e-9)
 qs<-quantile(dd$age,c(.05,.95));grid<-data.frame(age=seq(qs[1],qs[2],length.out=251))
 grid$yob<-time_ref-grid$age-.5;grid$a<-(grid$age-50)/10;grid$b<-(grid$yob-1950)/10
 X<-model.matrix(delete.response(terms(reformulas::nobars(formula(f)))),grid)
 beta<-fixef(f);X<-X[,names(beta),drop=FALSE];V<-as.matrix(vcov(f))[names(beta),names(beta),drop=FALSE]
 mu<-as.vector(X%*%beta);se<-sqrt(pmax(rowSums((X%*%V)*X),0))
 p<-cbind(data.frame(sex=s$sex,cell=s$cell,model_id=s$model_id,time_ref=time_ref),grid,fitted_pp=mu,se_pp=se,lower_pp=mu-qnorm(.975)*se,upper_pp=mu+qnorm(.975)*se)
 check_grid<-grid;check_grid$id<-rep(dd$id[1],nrow(grid));direct<-predict(f,newdata=check_grid,re.form=NA,allow.new.levels=TRUE)
 stopifnot(max(abs(direct-mu))<1e-10)
 ref<-dd[abs(dd$time-time_ref)<=.5 & dd$age>=qs[1] & dd$age<=qs[2],]
 ref$age_bin<-floor(ref$age/5)*5;ref$response<-ref[[paste0(s$cell,'_pp')]]
 z<-do.call(rbind,lapply(split(ref,ref$age_bin),function(v)data.frame(age_bin=v$age_bin[1],age=mean(v$age),mean_pp=mean(v$response),draws=nrow(v),participants=length(unique(v$id)))))
 z<-z[z$draws>=30 & z$participants>=15,,drop=FALSE];z$sex<-s$sex;z$cell<-s$cell
 objects[[key]]<-list(selected=s,data=dd,predictions=p,bins=z)
 curve_rows[[key]]<-p;bin_rows[[key]]<-z
 crosschecks[[key]]<-data.frame(sex=s$sex,cell=s$cell,model_id=s$model_id,maximum_predict_difference=max(abs(direct-mu)),draws=nrow(dd),participants=length(unique(dd$id)))
}
all_curves<-do.call(rbind,curve_rows);all_bins<-do.call(rbind,bin_rows)
oldcurves<-read.csv(file.path(ROOT,'master/expanded_lmer/figures/selected_model_curves.csv'))
oldbins<-read.csv(file.path(ROOT,'master/expanded_lmer/figures/descriptive_reference_window_bins.csv'))
align<-function(x,cols)x[do.call(order,x[cols]),,drop=FALSE]
aa<-align(all_curves,c('sex','cell','age'));bb<-align(oldcurves,c('sex','cell','age'))
curve_diff<-max(abs(as.matrix(aa[c('age','yob','a','b','fitted_pp','se_pp','lower_pp','upper_pp')])-as.matrix(bb[c('age','yob','a','b','fitted_pp','se_pp','lower_pp','upper_pp')])))
cc<-align(all_bins,c('sex','cell','age_bin'));ee<-align(oldbins,c('sex','cell','age_bin'))
bin_diff<-max(abs(as.matrix(cc[c('age_bin','age','mean_pp','draws','participants')])-as.matrix(ee[c('age_bin','age','mean_pp','draws','participants')])))
stopifnot(curve_diff<1e-10,bin_diff<1e-10,nrow(all_bins)==80)
write.csv(all_curves,file.path(OUT,'selected_model_curves.csv'),row.names=FALSE)
write.csv(all_bins,file.path(OUT,'count_sized_reference_bins.csv'),row.names=FALSE)
write.csv(do.call(rbind,crosschecks),file.path(OUT,'prediction_checks.csv'),row.names=FALSE)
write.csv(data.frame(check=c('max_curve_difference_from_baseline','max_bin_difference_from_baseline'),value=c(curve_diff,bin_diff)),file.path(OUT,'baseline_numeric_comparison.csv'),row.names=FALSE)
y_limits<-setNames(lapply(cells,function(cell){p<-all_curves[all_curves$cell==cell,];z<-all_bins[all_bins$cell==cell,];r<-range(c(p$lower_pp,p$upper_pp,z$mean_pp));pad<-max(diff(r)*.12,.05);c(r[1]-pad,r[2]+pad)}),cells)
global_max<-max(all_bins$draws);stopifnot(is.finite(global_max),global_max>0)
all_bins$circle_relative_area<-all_bins$draws/global_max
all_bins$circle_radius_inches_main<-.12*sqrt(all_bins$draws/global_max)
write.csv(all_bins,file.path(OUT,'count_sized_reference_bins.csv'),row.names=FALSE)

# Shared smoothing and full-range axes for each cell outcome across sexes.
# KDE includes every retained draw, without log transformation or trimming.
kdes<-list();density_audit<-list();bandwidths<-list()
age_limits<-c(floor(min(d$age)/5)*5,ceiling(max(d$age)/5)*5)
for(cell in cells){
 y_all<-d[[paste0(cell,'_pp')]];stopifnot(all(is.finite(y_all)),all(y_all>=0 & y_all<=100))
 h<-c(MASS::bandwidth.nrd(d$age),MASS::bandwidth.nrd(y_all))
 yl<-c(0,ceiling(max(y_all)/5)*5)
 bandwidths[[cell]]<-data.frame(cell=cell,h_argument_age=h[1],h_argument_percentage_points=h[2],effective_kernel_sd_age=h[1]/4,effective_kernel_sd_pp=h[2]/4,y_min=yl[1],y_max=yl[2],age_min=age_limits[1],age_max=age_limits[2],grid_n=300)
 for(sex in c('F','M')){
  key<-paste(sex,cell,sep='_');dd<-objects[[key]]$data;y<-dd[[paste0(cell,'_pp')]]
  kd<-MASS::kde2d(dd$age,y,h=h,n=300,lims=c(age_limits,yl));kd$relative<-kd$z/max(kd$z)
  kdes[[key]]<-kd
  density_audit[[key]]<-data.frame(sex=sex,cell=cell,draws_used=nrow(dd),participants=length(unique(dd$id)),excluded_for_plotting=0,nonfinite=sum(!is.finite(y)),outside_display=sum(dd$age<age_limits[1]|dd$age>age_limits[2]|y<yl[1]|y>yl[2]),peak_density=max(kd$z),integral_over_display=sum(kd$z)*diff(kd$x[1:2])*diff(kd$y[1:2]),x_axis='Age at measurement (years)',y_axis='Share of four-cell total (%)',log_transform=FALSE)
 }
}
write.csv(do.call(rbind,bandwidths),file.path(OUT,'density_bandwidths_and_axes.csv'),row.names=FALSE)
write.csv(do.call(rbind,density_audit),file.path(OUT,'density_sample_audit.csv'),row.names=FALSE)
saveRDS(kdes,file.path(OUT,'aggregate_density_grids.rds'))

render<-function(name,width,height,draw){
 png(file.path(OUT,paste0(name,'.png')),width=width,height=height,res=200,type='cairo',bg='white');draw();dev.off()
 pdf(file.path(OUT,paste0(name,'.pdf')),width=width/200,height=height/200,family='Helvetica',useDingbats=FALSE,bg='white');draw();dev.off()
}
circle<-function(x,y,count,maxradius=.12,col=gray,bg='white'){
 radii<-maxradius*diff(par('usr')[1:2])/par('pin')[1]*sqrt(count/global_max)
 symbols(x,y,circles=radii,inches=FALSE,add=TRUE,fg=col,bg=bg,lwd=1.3,xpd=NA)
}
dots_plot<-function(ob,combined=FALSE){
 s<-ob$selected;p<-ob$predictions;z<-ob$bins;color<-colors[s$sex]
 if(!combined)par(oma=c(1.5,0,1.8,0),mar=c(4.7,5.6,4.3,1.1),mgp=c(3,.75,0),family='sans',cex.axis=1.18,cex.lab=1.25,las=1,col.axis=navy,col.lab=navy)
 plot(p$age,p$fitted_pp,type='n',ylim=y_limits[[s$cell]],bty='n',xaxt='n',xlab='Age at reference time (years)',ylab='Share of four-cell total (%)',xaxs='i')
 axis(1,at=seq(20,80,10),col='#B6C0C7',col.axis=navy);abline(h=axTicks(2),col='#E6EAED',lwd=.8)
 polygon(c(p$age,rev(p$age)),c(p$lower_pp,rev(p$upper_pp)),col=adjustcolor(color,.16),border=NA)
 lines(p$age,p$fitted_pp,col=color,lwd=if(combined)2.8 else 3.2)
 circle(z$age,z$mean_pp,z$draws,if(combined).095 else .12,bg=adjustcolor('white',.8))
 points(z$age,z$mean_pp,pch=16,cex=.25,col=gray)
 if(combined){title(main=paste(cell_names[s$cell],'|',sex_names[s$sex]),adj=0,col.main=navy,cex.main=1.25,line=1.1);mtext(paste0(s$model_id,'  |  circle area = draw count'),side=3,line=-.05,adj=0,cex=.70,col=gray)}else{
  mtext(paste(cell_names[s$cell],'|',sex_names[s$sex]),side=3,outer=TRUE,line=.3,adj=.10,col=navy,cex=1.55,font=2)
  u<-par('usr');wx<-diff(u[1:2]);wy<-diff(u[3:4]);legend(u[1],u[4]+.17*wy,legend=c('Selected model mean','95% mean confidence band'),col=c(color,adjustcolor(color,.28)),lwd=c(3,9),bty='n',cex=.88,horiz=TRUE,xpd=NA,text.col=navy)
  xx<-u[1]+c(.64,.77,.90)*wx;yy<-rep(u[4]+.105*wy,3);circle(xx,yy,c(50,150,450));text(xx+.023*wx,yy,labels=c('50','150','450 draws'),adj=0,cex=.86,col=navy,xpd=NA)
  mtext('Circle area is proportional to blood-draw count in the original five-year reference-window bins.',side=1,outer=TRUE,line=0,cex=.82,col=gray)
 }
}
contour_layer<-function(kd,color,xlim,ylim,labels=TRUE,axis=TRUE,main=NULL,cexaxis=1.1){
 plot(NA,xlim=xlim,ylim=ylim,xaxs='i',yaxs='i',bty='n',axes=FALSE,xlab='',ylab='')
 pal<-colorRampPalette(c('white',grDevices::adjustcolor(color,alpha.f=1)))(80)
 # Compress the fill intensity so contour lines and the black model mean remain clear.
 pal<-colorRampPalette(c('#FFFFFF',if(color==colors['F'])'#F0DFE9' else '#DDEEF0'))(80)
 image(kd$x,kd$y,kd$relative,zlim=c(0,1),col=pal,add=TRUE,useRaster=TRUE)
 abline(h=pretty(ylim),v=seq(10,100,10),col='#E6EAED',lwd=.55)
 contour(kd$x,kd$y,kd$relative,levels=seq(.1,.9,.1),add=TRUE,drawlabels=FALSE,col=color,lwd=1.35)
 if(axis){axis(1,col='#B6C0C7',col.axis=navy,cex.axis=cexaxis);axis(2,col=NA,col.axis=navy,las=1,cex.axis=cexaxis)}
 if(!is.null(main))title(main=main,col.main=navy,adj=0,cex.main=.9)
}
contour_plot<-function(ob,combined=FALSE){
 s<-ob$selected;key<-paste(s$sex,s$cell,sep='_');kd<-kdes[[key]];p<-ob$predictions;color<-colors[s$sex]
 if(!combined)par(oma=c(1.5,0,1.8,0),mar=c(4.7,5.6,3.7,1.1),mgp=c(3,.75,0),family='sans',cex.axis=1.18,cex.lab=1.25,las=1,col.axis=navy,col.lab=navy)
 contour_layer(kd,color,range(kd$x),range(kd$y),labels=!combined,cexaxis=if(combined)1 else 1.18)
 title(xlab='Age at measurement (years)',ylab='Share of four-cell total (%)')
 lines(p$age,p$fitted_pp,col=navy,lwd=if(combined)2.5 else 3)
 if(combined){title(main=paste(cell_names[s$cell],'|',sex_names[s$sex]),adj=0,col.main=navy,cex.main=1.25,line=1.1);mtext(paste0(format(nrow(ob$data),big.mark=','),' draws; ',s$model_id),side=3,line=-.05,adj=0,cex=.72,col=gray)}else{
  mtext(paste(cell_names[s$cell],'|',sex_names[s$sex]),side=3,outer=TRUE,line=.3,adj=.10,col=navy,cex=1.55,font=2)
  legend('top',inset=c(0,-.15),legend=c('Contours: 10-90% of panel peak (10% steps)','Selected model mean at reference time'),col=c(color,navy),lwd=c(1.5,3),bty='n',cex=.87,horiz=TRUE,xpd=NA,text.col=navy)
  mtext(paste0(format(nrow(ob$data),big.mark=','),' blood draws / ',format(length(unique(ob$data$id)),big.mark=','),' people. All retained draws enter the KDE. Contours are not confidence intervals.'),side=1,outer=TRUE,line=0,cex=.82,col=gray)
  if(s$cell %in% c('eosi','mono')){
   rect(min(p$age),y_limits[[s$cell]][1],max(p$age),y_limits[[s$cell]][2],border=gray,lty=3,lwd=1)
   old<-par(no.readonly=TRUE);par(fig=c(.57,.94,.47,.84),new=TRUE,mar=c(2.5,3,1.6,.45),mgp=c(1.6,.4,0),cex=.83,las=1)
   contour_layer(kd,color,range(p$age),y_limits[[s$cell]],labels=FALSE,main='Zoom: original graph limits',cexaxis=.8)
   lines(p$age,p$fitted_pp,col=navy,lwd=2);box(col='#B6C0C7');par(old)
  }
 }
}
for(key in keys){ob<-objects[[key]];render(paste0('Contour_',key),2400,1200,function()contour_plot(ob));render(paste0('DensityDots_',key),2400,1200,function()dots_plot(ob))}
render('Contour_All_Eight',4800,2400,function(){
 par(mfrow=c(2,4),oma=c(4,.3,3.8,.3),mar=c(4.5,4.8,3.1,.8),mgp=c(2.8,.7,0),family='sans',cex.axis=1.02,cex.lab=1.02,las=1,col.axis=navy,col.lab=navy)
 for(key in keys)contour_plot(objects[[key]],TRUE)
 mtext('Age and white-cell share: measurement-density contours',side=3,outer=TRUE,line=1.7,adj=.02,col=navy,font=2,cex=1.9)
 mtext('Linear axes; all [dataset-specific count] retained draws. The same bandwidth and limits are used for both sexes within each cell type.',side=3,outer=TRUE,line=.1,adj=.02,col=gray,cex=1)
 mtext('Contours: 10 to 90 percent of each panel peak, in 10 percent steps. These are density heights, not observation percentages or confidence levels.',side=1,outer=TRUE,line=1,adj=.02,col=navy,cex=.90)
 mtext('Dark lines: saved-model population mean at calendar time 2008.583, over central 90% of ages. Contours combine all measurement years.',side=1,outer=TRUE,line=2.5,adj=.02,col=gray,cex=.90)
})
render('DensityDots_All_Eight',4800,2400,function(){
 par(mfrow=c(2,4),oma=c(4,.3,3.8,.3),mar=c(4.5,4.8,3.1,.8),mgp=c(2.8,.7,0),family='sans',cex.axis=1.02,cex.lab=1.02,las=1,col.axis=navy,col.lab=navy)
 for(key in keys)dots_plot(objects[[key]],TRUE)
 mtext('Selected model curves with count-sized mean-bin dots',side=3,outer=TRUE,line=1.7,adj=.02,col=navy,font=2,cex=1.9)
 mtext('Same means, curves, bands and numeric axis limits as the original plots. Circle area is proportional to blood-draw count.',side=3,outer=TRUE,line=.1,adj=.02,col=gray,cex=1)
 mtext('Five-year bins within 0.5 years of calendar time 2008.583; at least 30 draws and 15 people per bin. Sizes share one scale across all panels.',side=1,outer=TRUE,line=1,adj=.02,col=navy,cex=.90)
 mtext('Mean confidence bands do not describe individual variation. Repeated visits contribute multiple draws. Age/cohort associations are not causal aging effects.',side=1,outer=TRUE,line=2.5,adj=.02,col=gray,cex=.90)
 par(fig=c(0,1,0,1),new=TRUE,mar=c(0,0,0,0),oma=c(0,0,0,0),cex=1)
 plot(NA,xlim=c(0,1),ylim=c(0,1),xaxs='i',yaxs='i',axes=FALSE,xlab='',ylab='')
 circle(c(.80,.86,.93),rep(.965,3),c(50,150,450),maxradius=.095)
 text(c(.812,.872,.942),rep(.965,3),c('50','150','450 draws'),adj=0,col=navy,cex=1)
})
guide<-data.frame(sex=selected$sex,cell=selected$cell,model_id=selected$model_id,fixed_age_degree=c(3,3,3,3,1,2,2,2),random_structure=selected$random_description,exact_lmer_call=selected$exact_lmer_call,contour_png=paste0('Contour_',keys,'.png'),dots_png=paste0('DensityDots_',keys,'.png'))
write.csv(guide,file.path(OUT,'figure_guide.csv'),row.names=FALSE)
writeLines(c('DENSITY FIGURE METHODS - 17 November 2026',
 'No model fitting. Selected objects and candidate results are supplied results; predictions, density estimates and graphics executed now in R.',
 'All axes are linear, using age in years and share of the four-cell total in percentage points. No log transform and no additional exclusions.',
 'Contours use all retained draws across measurement years. MASS::kde2d uses an axis-aligned Gaussian kernel on a 300 by 300 grid.',
 'Normal-reference bandwidths are calculated from pooled sexes for each outcome, then held common between female/male panels. MASS divides h by four internally; both argument and effective kernel SD are recorded.',
 'Contours use 0.1,0.2,...,0.9 times the panel maximum estimated density. These are density heights, not enclosed probability or confidence levels. Color intensity is also relative to the panel maximum.',
 'KDE is descriptive and draw-weighted. Repeated observations contribute repeatedly. Gaussian smoothing may spread density outside physical boundaries; this is not a model for impossible outcomes. Display axes cover all observed measurements.',
 'Eosinophil and monocyte individual panels include a labelled display-only inset using the original model-plot limits. The KDE and its bandwidth are unchanged for the inset.',
 'Dark lines on contours use the selected fixed-effect mean at reference calendar time 2008.583333 over sex-specific 5th-95th age percentiles. They are not a newly fitted smoothing line. Contours pool years; lines condition on reference time.',
 'Count-sized mean dots retain original five-year bins, time window +/-0.5 years, age support and minimum30draw/15person rules. Their centers/means, model curves, bands and numeric axis limits match the original.',
 'Circle radii are proportional to sqrt(draws/450), so physical circle area is proportional to draw count. All eight individual panels share a maximum radius of 0.12 inches; the overview uses 0.095 inches consistently across its panels. Legend counts are50,150,450.',
 'The 95% bands concern the fixed mean conditional on selection. Neither density nor confidence bands establish causal within-person aging. No participant IDs or row-level measurement data are exported.',
 sprintf('Maximum baseline curve difference: %.16g; maximum baseline bin difference: %.16g',curve_diff,bin_diff),
 'Exact selected calls:',selected$exact_lmer_call,'SESSION INFO',capture.output(sessionInfo())),file.path(OUT,'Density_Figure_Methods.txt'))
cat('Completed16individualplotsand2overviews, eachPNGandPDF. No refits.\n')
},warning=function(w){warnings_seen<<-c(warnings_seen,conditionMessage(w))})
writeLines(warnings_seen,file.path(RUN,'figure_warnings.txt'))
writeLines(capture.output(sessionInfo()),file.path(RUN,'figure_sessionInfo.txt'))
