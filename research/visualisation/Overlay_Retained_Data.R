# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Presentation revision only: retained observations plus naturally closed contours.
# Reuses saved percentage-density grids and saved mean curves. No model/KDE fits.
options(stringsAsFactors=FALSE,width=220,warn=1)
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
ROOT<-normalizePath(args[1],mustWork=TRUE);PROJECT<-normalizePath(args[2],mustWork=TRUE);RUN<-normalizePath(args[3],mustWork=TRUE)
OUT<-file.path(RUN,'figures');dir.create(OUT,showWarnings=FALSE)
sources<-c(file.path(PROJECT,'density_followup_2026-11-17/figures/aggregate_density_grids.rds'),
 file.path(PROJECT,'contour_boundary_final_2026-11-25/figures/selected_model_curves.csv'),
 file.path(ROOT,'Eight_Selected_Model_Definitions.csv'),file.path(ROOT,'master/expanded_lmer/results/analysis_data.rds'),
 file.path(PROJECT,'eosinophil_boundary_review_2026-11-25/Eosinophil_Contour_Review_2026-11-21_v2/reflected_aggregate_density_grids.rds'))
defs<-read.csv(sources[3]);model_paths<-file.path(ROOT,'master/expanded_lmer/models',paste0(defs$sex,'_',defs$cell,'_',defs$model_id,'.rds'))
sources<-c(sources,model_paths);stopifnot(all(file.exists(sources)));before<-tools::md5sum(sources)
warnings_seen<-character()
main<-function(){
 on.exit({writeLines(warnings_seen,file.path(RUN,'figure_warnings.txt'));writeLines(capture.output(sessionInfo()),file.path(RUN,'figure_sessionInfo.txt'))})
 kdes<-readRDS(sources[1]);curves<-read.csv(sources[2]);d<-readRDS(sources[4]);reflected<-readRDS(sources[5])
 frozen <- public_exclusions()
 stopifnot(nrow(d)==public_expected("baseline_records"),length(unique(d$id))==public_expected("baseline_people"),!any(as.character(d$id)%in%as.character(frozen)),all(is.finite(d$age)))
 cells<-c('eosi','lymp','mono','neut');keys<-c(paste('F',cells,sep='_'),paste('M',cells,sep='_'))
 names_full<-c(eosi='Eosinophils',lymp='Lymphocytes',mono='Monocytes',neut='Neutrophils');sex_names<-c(F='Female',M='Male')
 colors<-c(F='#A53678',M='#087F8C');navy<-'#17324D';gray<-'#75818B';candidate_levels<-seq(.1,.9,.1)
 limits<-list(eosi=c(.03,30),lymp=c(0,90),mono=c(.5,40),neut=c(0,95))
 ticks<-list(eosi=c(.03,.1,.3,1,3,10,30),lymp=c(0,20,40,60,80),mono=c(.5,1,2,5,10,20,40),neut=c(0,20,40,60,80))
 objects<-list();component_rows<-list();checks<-list();identities<-list();point_audit<-list();geometry<-list()
 for(key in keys){
  parts<-strsplit(key,'_',fixed=TRUE)[[1]];s<-parts[1];cell<-parts[2]
  definition<-defs[defs$sex==s&defs$cell==cell,,drop=FALSE];p<-curves[curves$sex==s&curves$cell==cell,,drop=FALSE]
  kd<-if(cell=='eosi')reflected[[s]] else kdes[[key]];dd<-d[d$sex==s,];values<-dd[[paste0(cell,'_pp')]];yl<-limits[[cell]]
  stopifnot(nrow(definition)==1L,all(p$model_id==definition$model_id),identical(kd$relative,kd$z/max(kd$z)),
   all(is.finite(values)),all(values>0),all(values>=yl[1]&values<=yl[2]),all(dd$age>=min(kd$x)&dd$age<=max(kd$x)),
   all(p$fitted_pp>=yl[1]&p$fitted_pp<=yl[2]))
  cl<-contourLines(kd$x,kd$y,kd$relative,levels=candidate_levels)
  meta<-do.call(rbind,lapply(seq_along(cl),function(j){
   z<-cl[[j]];closed<-abs(z$x[1]-tail(z$x,1))<1e-8&&abs(z$y[1]-tail(z$y,1))<1e-8
   data.frame(key=key,sex=s,cell=cell,component=j,level=z$level,vertices=length(z$x),closed=closed,
    min_pp=min(z$y),max_pp=max(z$y),retained_min_pp=min(values),retained_max_pp=max(values),
    above_retained_min=min(z$y)>=min(values),inside_display=all(z$y>=yl[1]&z$y<=yl[2]),
    safe=closed&&min(z$y)>=min(values)&&all(z$y>=yl[1]&z$y<=yl[2]))
  }))
  objects[[key]]<-list(sex=s,cell=cell,selected=definition,kd=kd,p=p,yl=yl,log_y=cell%in%c('eosi','mono'),
   original=cl,meta=meta,data=dd,values=values,n=nrow(dd),people=length(unique(dd$id)))
 }
 # Select a common sequence of existing levels for both sexes of each cell type.
 # Include EVERY component at every retained level. No vertex reshaping or clipping.
 selections<-list()
 for(cell in cells){
  obs<-objects[paste(c('F','M'),cell,sep='_')]
  safe_level<-vapply(candidate_levels,function(lev)all(vapply(obs,function(ob){
   mm<-ob$meta[abs(ob$meta$level-lev)<1e-8,,drop=FALSE];nrow(mm)>0L&&all(mm$safe)
  },logical(1))),logical(1))
  candidates<-which(vapply(seq_along(candidate_levels),function(i)all(safe_level[i:length(candidate_levels)]),logical(1)))
  stopifnot(length(candidates)>0L);first<-min(candidates);chosen<-candidate_levels[first:length(candidate_levels)]
  selections[[cell]]<-data.frame(cell=cell,lowest_level=min(chosen),highest_level=max(chosen),level_step=.1,
   retained_levels=paste(format(chosen,nsmall=1),collapse=';'),
   omitted_levels=if(first>1)paste(format(candidate_levels[seq_len(first-1)],nsmall=1),collapse=';') else 'none',
   rule='Lowest common threshold with all higher original levels closed, above sex-specific retained minimum and inside display')
  for(s in c('F','M')){
   key<-paste(s,cell,sep='_');ob<-objects[[key]];ob$levels<-chosen
   ob$meta$displayed<-ob$meta$level>=min(chosen)-1e-8
   ob$contours<-ob$original[ob$meta$displayed]
   stopifnot(length(ob$contours)>0,all(ob$meta$safe[ob$meta$displayed]))
   objects[[key]]<-ob;component_rows[[key]]<-ob$meta
  }
 }
 for(key in keys){
  ob<-objects[[key]];s<-ob$sex;cell<-ob$cell;vals<-unlist(lapply(ob$contours,`[[`,'y'))
  degree<-if(s=='F')3L else if(cell=='eosi')1L else 2L
  checks[[key]]<-data.frame(sex=s,cell=cell,model_id=ob$selected$model_id,draws=ob$n,people=ob$people,
   axis_scale=if(ob$log_y)'log10' else 'linear',display_y_min=ob$yl[1],display_y_max=ob$yl[2],
   observed_min_pp=min(ob$values),observed_max_pp=max(ob$values),displayed_contour_min_pp=min(vals),displayed_contour_max_pp=max(vals),
   lowest_level=min(ob$levels),highest_level=max(ob$levels),components_shown=length(ob$contours),components_omitted=sum(!ob$meta$displayed),
   all_displayed_paths_closed=TRUE,all_contours_above_retained_min=TRUE,all_points_within_view=TRUE,
   frozen_excluded_draws_present=0,new_exclusions=0,density_reestimated=FALSE,models_refitted=FALSE)
  identities[[key]]<-data.frame(sex=s,cell=cell,model_id=ob$selected$model_id,fixed_age_degree=degree,
   random_structure=ob$selected$random_description,exact_lmer_call=ob$selected$exact_lmer_call,
   density_space='percentage',axis_scale=if(ob$log_y)'log10' else 'linear',display_y_min=ob$yl[1],display_y_max=ob$yl[2],
   displayed_levels=paste(format(ob$levels,nsmall=1),collapse=';'),figure=paste0('Contour_',key,'.png'))
  trans<-if(ob$log_y)log10 else identity
  geometry[[key]]<-list(sex=s,cell=cell,log_y=ob$log_y,limits_pp=ob$yl,levels=ob$levels,
   original_contours=ob$original,displayed_contours=lapply(ob$contours,function(z)list(level=z$level,x=z$x,y_pp=z$y,y_display=trans(z$y))),
   source_component_indices=which(ob$meta$displayed),model_curve=ob$p,model_y_display=trans(ob$p$fitted_pp),
   retained_point_count=ob$n,retained_people_count=ob$people,retained_min_pp=min(ob$values),retained_max_pp=max(ob$values))
 }
 draw_panel<-function(ob,combined=FALSE){
  color<-colors[ob$sex];p<-ob$p;yl<-ob$yl;trans<-if(ob$log_y)log10 else identity;yt<-ticks[[ob$cell]]
  if(!combined)par(oma=c(3,0,1.8,0),mar=c(4.6,5.6,3.7,1.1),mgp=c(3,.75,0),family='sans',cex.axis=1.18,cex.lab=1.25,las=1,col.axis=navy,col.lab=navy)
  plot(NA,xlim=range(ob$kd$x),ylim=trans(yl),xaxs='i',yaxs='i',bty='n',axes=FALSE,xlab='',ylab='')
  abline(h=trans(yt),v=seq(10,100,10),col='#E6EAED',lwd=.55)
  # All retained draws, at their measured age and percentage; no jitter/subsampling.
  points(ob$data$age,trans(ob$values),pch=16,cex=if(combined).32 else .34,col=adjustcolor('#526578',alpha.f=.18))
  point_audit[[length(point_audit)+1L]]<<-data.frame(sex=ob$sex,cell=ob$cell,device=names(dev.cur()),overview=combined,
   retained_draws=ob$n,points_sent_to_device=length(ob$values),finite_points=sum(is.finite(ob$data$age)&is.finite(trans(ob$values))),
   points_inside_view=sum(ob$data$age>=min(ob$kd$x)&ob$data$age<=max(ob$kd$x)&ob$values>=yl[1]&ob$values<=yl[2]),
   frozen_excluded_draws_present=sum(as.character(ob$data$id)%in%as.character(frozen)),subsampled=FALSE,jittered=FALSE)
  for(cl in ob$contours)lines(cl$x,trans(cl$y),col=color,lwd=1.65)
  lines(p$age,trans(p$fitted_pp),col=navy,lwd=if(combined)2.5 else 3)
  axis(1,at=seq(10,100,10),col='#B6C0C7',col.axis=navy,cex.axis=if(combined)1 else 1.18)
  axis(2,at=trans(yt),labels=vapply(yt,function(z)format(z,trim=TRUE,scientific=FALSE),character(1)),col=NA,col.axis=navy,las=1,cex.axis=if(combined)1 else 1.18)
  title(xlab='Age at measurement (years)',ylab=if(ob$log_y)'Four-cell share (%; log scale)' else 'Share of four-cell total (%)')
  level_label<-paste0(round(100*min(ob$levels)),'-90% of peak')
  if(combined){
   title(main=paste(names_full[ob$cell],'|',sex_names[ob$sex]),adj=0,col.main=navy,cex.main=1.25,line=1.1)
   mtext(paste0(ob$selected$model_id,' | ',if(ob$log_y)'log Y' else 'linear Y',' | contours ',level_label),side=3,line=-.05,adj=0,cex=.68,col=gray)
  }else{
   mtext(paste(names_full[ob$cell],'|',sex_names[ob$sex]),side=3,outer=TRUE,line=.3,adj=.10,col=navy,cex=1.55,font=2)
   legend('top',inset=c(0,-.15),legend=c('Retained blood draws',paste0('Contours: ',level_label),paste0('Selected-model mean (',ob$selected$model_id,')')),
    col=c('#526578',color,navy),pch=c(16,NA,NA),pt.cex=.55,lty=c(NA,1,1),lwd=c(NA,1.65,3),bty='n',cex=.87,horiz=TRUE,xpd=NA,text.col=navy)
   mtext(sprintf('%s draws / %s people. All retained points shown; documented participant exclusions remain applied.',format(ob$n,big.mark=','),format(ob$people,big.mark=',')),side=1,outer=TRUE,line=.1,cex=.77,col=gray)
   mtext(sprintf('Shared female/male range: %s-%s%%. Naturally closed contours only; density estimates and model means unchanged.',format(yl[1],trim=TRUE),format(yl[2],trim=TRUE)),side=1,outer=TRUE,line=1.4,cex=.77,col=gray)
  }
 }
 render<-function(name,w,h,fun){
  png(file.path(OUT,paste0(name,'.png')),width=w,height=h,res=200,type='cairo',bg='white');fun();dev.off()
  pdf(file.path(OUT,paste0(name,'.pdf')),width=w/200,height=h/200,family='Helvetica',useDingbats=FALSE,bg='white');fun();dev.off()
 }
 for(key in keys)render(paste0('Contour_',key),2400,1200,function()draw_panel(objects[[key]]))
 render('Contour_All_Eight',4800,2400,function(){
  par(mfrow=c(2,4),oma=c(4,.3,3.8,.3),mar=c(4.5,5.1,3.1,.8),mgp=c(3,.7,0),family='sans',cex.axis=1.02,cex.lab=1.02,las=1,col.axis=navy,col.lab=navy)
  for(key in keys)draw_panel(objects[[key]],TRUE)
  mtext('Age and white-cell share: retained data and density contours',side=3,outer=TRUE,line=1.7,adj=.02,col=navy,font=2,cex=1.9)
  mtext('Log Y-axes: eosinophils and monocytes. Linear Y-axes: lymphocytes and neutrophils. Female/male ranges match for each cell type.',side=3,outer=TRUE,line=.1,adj=.02,col=gray,cex=1)
  mtext('Gray points: all [dataset-specific count] retained draws. Colored loops: naturally closed percentage-density contours. Dark lines: unchanged model means.',side=1,outer=TRUE,line=1,adj=.02,col=navy,cex=.90)
  mtext('Contour levels are fractions of each panel peak, not percentages of observations enclosed. All points and original estimates are retained.',side=1,outer=TRUE,line=2.5,adj=.02,col=gray,cex=.90)
 })
 stopifnot(identical(before,tools::md5sum(sources)))
 write.csv(do.call(rbind,selections),file.path(OUT,'displayed_contour_levels.csv'),row.names=FALSE)
 write.csv(do.call(rbind,component_rows),file.path(OUT,'contour_component_audit.csv'),row.names=FALSE)
 write.csv(do.call(rbind,checks),file.path(OUT,'axis_and_density_audit.csv'),row.names=FALSE)
 write.csv(do.call(rbind,identities),file.path(OUT,'figure_guide.csv'),row.names=FALSE)
 pa<-do.call(rbind,point_audit);stopifnot(nrow(pa)==32L,all(pa$retained_draws==pa$points_sent_to_device),all(pa$retained_draws==pa$points_inside_view),all(pa$frozen_excluded_draws_present==0))
 write.csv(pa,file.path(OUT,'point_overlay_audit.csv'),row.names=FALSE)
 saveRDS(geometry,file.path(OUT,'display_geometry.rds'))
 stopifnot(file.copy(sources[2],file.path(OUT,'selected_model_curves.csv'),overwrite=TRUE))
 write.csv(data.frame(path=sources,md5_before=as.character(before),md5_after=as.character(tools::md5sum(sources)),unchanged=as.character(before)==as.character(tools::md5sum(sources))),file.path(RUN,'source_integrity.csv'),row.names=FALSE)
 # This display run uses base R only. Read installed package metadata directly:
 # sandbox file.access may report -1 although the DESCRIPTION file is readable.
 installed_version<-function(pkg){
  pp<-file.path(.libPaths(),pkg,'DESCRIPTION');pp<-pp[file.exists(pp)]
  if(!length(pp))return('not found')
  unname(read.dcf(pp[1],fields='Version')[1,1])
 }
 write.csv(data.frame(package=c('R','lme4','Matrix','MASS'),
  version=c(as.character(getRversion()),vapply(c('lme4','Matrix','MASS'),installed_version,character(1))),
  source=c('active R runtime',rep('installed DESCRIPTION metadata; not loaded in this display-only run',3))),file.path(RUN,'package_versions.csv'),row.names=FALSE)
 writeLines(c('RETAINED DATA + NATURALLY CLOSED CONTOURS - 6 December 2026',
  'Display-only revision. All eight saved models and saved percentage-density grids are unchanged; no fitting or KDE estimation was executed.',
  'Gray points show every retained blood draw at its measured age and share. No subsampling, jitter, participant IDs or new exclusions.',
  'All [dataset-specific count] retained draws from [dataset-specific count] people are used. The frozen excluded participants are absent. Repeat blood draws remain separate points.',
  'Natural closure rule: of original levels 0.1,0.2,...,0.9, choose the lowest common threshold for each cell type such that every component at that and higher levels is closed, stays at/above each sex-specific retained minimum, and lies inside the displayed Y range.',
  'Both sexes use the same levels for each cell type. See displayed_contour_levels.csv for exact included/omitted levels and contour_component_audit.csv for every path.',
  'Every original component at every shown level is retained, with identical vertices. No contour is manually rounded, shifted, clipped, clamped, joined or smoothed.',
  'Omitted outer contour lines are not deleted observations. All retained draws still contribute to the unchanged saved KDE and appear as points. This display emphasizes naturally closed higher-density regions; it does not show the full low-density boundary.',
  'The lower retained measurement is a display-selection check, not a biological support boundary or new exclusion threshold. No claim is made that every local age cross-section has the same minimum.',
  'Levels are fractions of each panel peak density, not percentages of observations enclosed, confidence intervals or outlier flags.',
  'Density remains per percentage point; eosinophils retain reflection at zero. Density peaks and arithmetic model means answer different questions.',
  'Eosinophil axes are log10 0.03-30%; monocyte axes log10 0.5-40%; lymphocytes linear0-90%; neutrophils linear0-95%. Male/female ranges match within cell type.',
  'Log axes change spacing only. Models use the original percentage response. All retained points fall within the axes. No density heatmap is drawn behind the points.',
  'Saved model curves, exact formulas, fixed degrees and random structures are recorded in figure_guide.csv; direct-age and existing birth-year terms remain unchanged.',
  'Curves with birth-year terms use reference calendar time2008.583333; contours pool study years. Associations do not establish causal aging effects.',
  'Internal post-selection cross-validation is not independent validation. Existing residual spread/heavy-tail concerns and close model alternatives remain. This display revision does not test robustness.',
  'All outputs remain local and all earlier versions are preserved. No participant-level source table is exported.'),file.path(OUT,'Contour_Methods.txt'))
 print(do.call(rbind,selections),row.names=FALSE);print(do.call(rbind,checks),row.names=FALSE)
 cat('PASS: 9 PNG/PDF pairs; all retained points overlaid, frozen exclusions absent, all shown contours naturally closed and above retained minimum; inputs/models unchanged.\n')
}
withCallingHandlers(main(),warning=function(w){warnings_seen<<-c(warnings_seen,conditionMessage(w))})
