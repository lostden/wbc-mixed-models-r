# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Display-only revision requested by Manas, 6 December 2026.
# Read saved percentage-space densities and model curves; no fitting/estimation.
options(stringsAsFactors=FALSE,width=180,warn=1)
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
ROOT<-normalizePath(args[1],mustWork=TRUE);PROJECT<-normalizePath(args[2],mustWork=TRUE);RUN<-normalizePath(args[3],mustWork=TRUE)
OUT<-file.path(RUN,'figures');dir.create(OUT,showWarnings=FALSE)
PRIOR<-file.path(PROJECT,'density_followup_2026-11-17/figures')
CURRENT<-file.path(PROJECT,'contour_boundary_final_2026-11-25/figures')
sources<-c(file.path(PRIOR,'aggregate_density_grids.rds'),file.path(CURRENT,'selected_model_curves.csv'),
 file.path(ROOT,'Eight_Selected_Model_Definitions.csv'),file.path(ROOT,'master/expanded_lmer/results/analysis_data.rds'),
 file.path(PROJECT,'eosinophil_boundary_review_2026-11-25/Eosinophil_Contour_Review_2026-11-21_v2/reflected_aggregate_density_grids.rds'))
before<-tools::md5sum(sources);warnings_seen<-character()
main<-function(){
 on.exit({writeLines(warnings_seen,file.path(RUN,'figure_warnings.txt'));writeLines(capture.output(sessionInfo()),file.path(RUN,'figure_sessionInfo.txt'))})
 kdes<-readRDS(sources[1]);curves<-read.csv(sources[2]);defs<-read.csv(sources[3]);d<-readRDS(sources[4]);reflected<-readRDS(sources[5])
 frozen <- public_exclusions()
 stopifnot(nrow(d)==public_expected("baseline_records"),length(unique(d$id))==public_expected("baseline_people"),!any(as.character(d$id)%in%as.character(frozen)))
 cells<-c('eosi','lymp','mono','neut');keys<-c(paste('F',cells,sep='_'),paste('M',cells,sep='_'))
 names_full<-c(eosi='Eosinophils',lymp='Lymphocytes',mono='Monocytes',neut='Neutrophils');sex_names<-c(F='Female',M='Male')
 colors<-c(F='#A53678',M='#087F8C');navy<-'#17324D';gray<-'#75818B';levels<-seq(.1,.9,.1)
 limits<-list(eosi=c(.03,30),lymp=c(0,90),mono=c(.5,40),neut=c(0,95))
 ticks<-list(eosi=c(.03,.1,.3,1,3,10,30),lymp=c(0,20,40,60,80),mono=c(.5,1,2,5,10,20,40),neut=c(0,20,40,60,80))
 objects<-list();checks<-list();identities<-list();copies<-list();geometry<-list()
 edges<-function(v)c(v[1]-diff(v[1:2])/2,(head(v,-1)+tail(v,-1))/2,tail(v,1)+diff(tail(v,2))/2)
 # Clip line segments in original percentage coordinates BEFORE log mapping.
 # Never clamp individual contour vertices: that would create false flat lines.
 clip_y<-function(x,y,lo,hi){
  ox<-oy<-numeric();lastx<-lasty<-NA_real_
  for(j in seq_len(length(x)-1L)){
   dy<-y[j+1L]-y[j];dx<-x[j+1L]-x[j];t0<-0;t1<-1
   if(dy==0){if(y[j]<lo||y[j]>hi){lastx<-lasty<-NA_real_;next}}
   else {tt<-sort(c((lo-y[j])/dy,(hi-y[j])/dy));t0<-max(0,tt[1]);t1<-min(1,tt[2]);if(t0>t1){lastx<-lasty<-NA_real_;next}}
   xa<-x[j]+t0*dx;xb<-x[j]+t1*dx;ya<-max(lo,min(hi,y[j]+t0*dy));yb<-max(lo,min(hi,y[j]+t1*dy))
   if(is.na(lastx)||abs(xa-lastx)>1e-10||abs(ya-lasty)>1e-10){ox<-c(ox,NA_real_,xa);oy<-c(oy,NA_real_,ya)}
   ox<-c(ox,xb);oy<-c(oy,yb);lastx<-xb;lasty<-yb
  }
  list(x=ox,y=oy)
 }
 # Known crossing cases verify clipping without a fabricated boundary segment.
 test<-clip_y(c(0,1,2),c(1,-1,1),.1,10)
 stopifnot(isTRUE(all.equal(test$x,c(NA,0,.45,NA,1.55,2))),isTRUE(all.equal(test$y,c(NA,1,.1,NA,.1,1))))
 for(key in keys){
  parts<-strsplit(key,'_',fixed=TRUE)[[1]];s<-parts[1];cell<-parts[2];log_y<-cell%in%c('eosi','mono')
  definition<-defs[defs$sex==s & defs$cell==cell,,drop=FALSE];p<-curves[curves$sex==s & curves$cell==cell,,drop=FALSE]
  kd<-if(cell=='eosi')reflected[[s]] else kdes[[key]];dd<-d[d$sex==s,];yl<-limits[[cell]];values<-dd[[paste0(cell,'_pp')]]
  stopifnot(nrow(definition)==1L,all(p$model_id==definition$model_id),identical(kd$relative,kd$z/max(kd$z)))
  cl<-contourLines(kd$x,kd$y,kd$relative,levels=levels)
  shown<-lapply(cl,function(z)clip_y(z$x,z$y,yl[1],yl[2]));cy<-unlist(lapply(cl,`[[`,'y'));sy<-unlist(lapply(shown,`[[`,'y'));sy<-sy[is.finite(sy)]
  stopifnot(all(sy>=yl[1]&sy<=yl[2]),all(p$fitted_pp>=yl[1]&p$fitted_pp<=yl[2]),all(values>=yl[1]&values<=yl[2]))
  if(log_y)stopifnot(all(sy>0),all(p$fitted_pp>0),all(values>0))
  checks[[key]]<-data.frame(sex=s,cell=cell,model_id=definition$model_id,draws=nrow(dd),people=length(unique(dd$id)),
   density_space='percentage',boundary_correction=if(cell=='eosi')'reflection at zero' else 'original estimate',axis_scale=if(log_y)'log10' else 'linear',
   display_y_min=yl[1],display_y_max=yl[2],observed_min_pp=min(values),observed_max_pp=max(values),observations_outside_view=sum(values<yl[1]|values>yl[2]),
   contour_min_pp=min(cy),contour_max_pp=max(cy),contour_vertices_below_display=sum(cy<yl[1]),contour_vertices_above_display=sum(cy>yl[2]),
   displayed_contour_min_pp=min(sy),displayed_contour_max_pp=max(sy),new_exclusions=0,excluded_participant_draws_present=0,
   density_reestimated=FALSE,predictions_recomputed=FALSE,models_refitted=FALSE)
  degree<-if(s=='F')3L else if(cell=='eosi')1L else 2L
  identities[[key]]<-data.frame(sex=s,cell=cell,model_id=definition$model_id,fixed_age_degree=degree,
   random_structure=definition$random_description,exact_lmer_call=definition$exact_lmer_call,
   density_space='percentage',axis_scale=if(log_y)'log10' else 'linear',display_y_min=yl[1],display_y_max=yl[2],figure=paste0('Contour_',key,'.png'))
  objects[[key]]<-list(sex=s,cell=cell,selected=definition,kd=kd,p=p,yl=yl,log_y=log_y,contours=shown,n=nrow(dd),people=length(unique(dd$id)))
  geometry[[key]]<-data.frame(sex=s,cell=cell,model_id=definition$model_id,contour_components_original=length(cl),contour_components_displayed=sum(vapply(shown,function(z)any(is.finite(z$x)),logical(1))),
   transform_roundtrip_max_pp=if(log_y)max(abs(10^log10(sy)-sy)) else 0,
   model_transform_roundtrip_max_pp=if(log_y)max(abs(10^log10(p$fitted_pp)-p$fitted_pp)) else 0,
   source_density_values_unchanged=TRUE,source_curve_values_unchanged=TRUE,clip_before_log=TRUE)
 }
 for(cell in cells){aa<-checks[[paste0('F_',cell)]];bb<-checks[[paste0('M_',cell)]];stopifnot(aa$display_y_min==bb$display_y_min,aa$display_y_max==bb$display_y_max,aa$axis_scale==bb$axis_scale)}
 draw_panel<-function(ob,combined=FALSE){
  kd<-ob$kd;color<-colors[ob$sex];p<-ob$p;yl<-ob$yl;trans<-if(ob$log_y)log10 else identity;yt<-ticks[[ob$cell]]
  if(!combined)par(oma=c(3,0,1.8,0),mar=c(4.6,5.6,3.7,1.1),mgp=c(3,.75,0),family='sans',cex.axis=1.18,cex.lab=1.25,las=1,col.axis=navy,col.lab=navy)
  plot(NA,xlim=range(kd$x),ylim=trans(yl),xaxs='i',yaxs='i',bty='n',axes=FALSE,xlab='',ylab='')
  pal<-colorRampPalette(c('white',if(ob$sex=='F')'#F0DFE9' else '#DDEEF0'))(80)
  if(ob$log_y){
   ey<-edges(kd$y);keep<-which(head(ey,-1)<yl[2]&tail(ey,-1)>yl[1]);stopifnot(length(keep)>0,all(diff(keep)==1))
   yedge<-c(ey[keep],ey[tail(keep,1)+1L]);yedge<-pmax(yl[1],pmin(yl[2],yedge));stopifnot(all(diff(yedge)>0))
   # Transform cell EDGES; do not treat transformed centres as equally spaced.
   image(edges(kd$x),log10(yedge),kd$relative[,keep,drop=FALSE],zlim=c(0,1),col=pal,add=TRUE,useRaster=FALSE)
  }else image(kd$x,kd$y,kd$relative,zlim=c(0,1),col=pal,add=TRUE,useRaster=TRUE)
  abline(h=trans(yt),v=seq(10,100,10),col='#E6EAED',lwd=.55)
  for(cl in ob$contours)lines(cl$x,trans(cl$y),col=color,lwd=1.35)
  axis(1,at=seq(10,100,10),col='#B6C0C7',col.axis=navy,cex.axis=if(combined)1 else 1.18)
  axis(2,at=trans(yt),labels=vapply(yt,function(z)format(z,trim=TRUE,scientific=FALSE),character(1)),col=NA,col.axis=navy,las=1,cex.axis=if(combined)1 else 1.18)
  title(xlab='Age at measurement (years)',ylab=if(ob$log_y)'Four-cell share (%; log scale)' else 'Share of four-cell total (%)')
  lines(p$age,trans(p$fitted_pp),col=navy,lwd=if(combined)2.5 else 3)
  if(combined){
   title(main=paste(names_full[ob$cell],'|',sex_names[ob$sex]),adj=0,col.main=navy,cex.main=1.25,line=1.1)
   mtext(paste0(ob$selected$model_id,' | ',if(ob$log_y)'log Y-axis' else 'linear Y-axis'),side=3,line=-.05,adj=0,cex=.69,col=gray)
  }else{
   mtext(paste(names_full[ob$cell],'|',sex_names[ob$sex]),side=3,outer=TRUE,line=.3,adj=.10,col=navy,cex=1.55,font=2)
   legend('top',inset=c(0,-.15),legend=c('Contours: percentage density, 10-90% of peak',paste0('Selected-model mean (',ob$selected$model_id,')')),col=c(color,navy),lwd=c(1.5,3),bty='n',cex=.87,horiz=TRUE,xpd=NA,text.col=navy)
   mtext(sprintf('%s draws / %s people. Log Y-axis: equal vertical distances represent equal ratios; tick labels remain percentages.',format(ob$n,big.mark=','),format(ob$people,big.mark=',')),side=1,outer=TRUE,line=.1,cex=.77,col=gray)
   mtext(sprintf('Shared female/male range: %s-%s%%. All retained draws are within range. Models and percentage-density estimates unchanged.',format(yl[1],trim=TRUE),format(yl[2],trim=TRUE)),side=1,outer=TRUE,line=1.4,cex=.77,col=gray)
  }
 }
 render<-function(name,w,h,fun){
  png(file.path(OUT,paste0(name,'.png')),width=w,height=h,res=200,type='cairo',bg='white');fun();dev.off()
  pdf(file.path(OUT,paste0(name,'.pdf')),width=w/200,height=h/200,family='Helvetica',useDingbats=FALSE,bg='white');fun();dev.off()
 }
 for(key in keys){
  if(objects[[key]]$log_y)render(paste0('Contour_',key),2400,1200,function()draw_panel(objects[[key]])) else for(ext in c('png','pdf')){
   nm<-paste0('Contour_',key,'.',ext);src<-file.path(CURRENT,nm);dst<-file.path(OUT,nm)
   stopifnot(file.copy(src,dst,overwrite=TRUE),unname(tools::md5sum(src))==unname(tools::md5sum(dst)))
   copies[[nm]]<-data.frame(file=nm,source=src,source_md5=unname(tools::md5sum(src)),destination_md5=unname(tools::md5sum(dst)),unchanged=TRUE)
  }
 }
 render('Contour_All_Eight',4800,2400,function(){
  par(mfrow=c(2,4),oma=c(4,.3,3.8,.3),mar=c(4.5,5.1,3.1,.8),mgp=c(3,.7,0),family='sans',cex.axis=1.02,cex.lab=1.02,las=1,col.axis=navy,col.lab=navy)
  for(key in keys)draw_panel(objects[[key]],TRUE)
  mtext('Age and white-cell share: measurement-density contours',side=3,outer=TRUE,line=1.7,adj=.02,col=navy,font=2,cex=1.9)
  mtext('Log Y-axes: eosinophils and monocytes. Linear Y-axes: lymphocytes and neutrophils. Matching female/male ranges for each cell type.',side=3,outer=TRUE,line=.1,adj=.02,col=gray,cex=1)
  mtext('All [dataset-specific count] retained draws contribute and fall within the displayed ranges. Model means and percentage-space densities are unchanged.',side=1,outer=TRUE,line=1,adj=.02,col=navy,cex=.90)
  mtext('Contours: 10-90% of each panel peak, not enclosed percentages. Dark lines: selected-model means. Log axes cannot display zero.',side=1,outer=TRUE,line=2.5,adj=.02,col=gray,cex=.90)
 })
 write.csv(do.call(rbind,checks),file.path(OUT,'axis_and_density_audit.csv'),row.names=FALSE)
 write.csv(do.call(rbind,identities),file.path(OUT,'figure_guide.csv'),row.names=FALSE)
 write.csv(do.call(rbind,geometry),file.path(OUT,'display_transform_checks.csv'),row.names=FALSE)
 # Aggregate geometry only: enables an independent clip/mapping audit.
 geometry_objects<-lapply(objects,function(ob){
  kd<-ob$kd;yl<-ob$yl;trans<-if(ob$log_y)log10 else identity
  ey<-edges(kd$y);keep<-which(head(ey,-1)<yl[2]&tail(ey,-1)>yl[1]);ye<-pmax(yl[1],pmin(yl[2],c(ey[keep],ey[tail(keep,1)+1L])))
  list(sex=ob$sex,cell=ob$cell,log_y=ob$log_y,limits_pp=yl,
   original_contours=contourLines(kd$x,kd$y,kd$relative,levels=levels),
   displayed_contours=lapply(ob$contours,function(z)list(x=z$x,y_pp=z$y,y_display=trans(z$y))),
   heatmap_source_edges_pp=ey,heatmap_kept_columns=keep,heatmap_edges_pp=ye,heatmap_edges_display=trans(ye),
   heatmap_relative=kd$relative[,keep,drop=FALSE],model_curve=p<-ob$p,
   model_y_display=trans(ob$p$fitted_pp))
 })
 saveRDS(geometry_objects,file.path(OUT,'display_geometry.rds'))
 write.csv(do.call(rbind,copies),file.path(RUN,'four_linear_panels_unchanged.csv'),row.names=FALSE)
 stopifnot(file.copy(sources[2],file.path(OUT,'selected_model_curves.csv'),overwrite=TRUE),identical(before,tools::md5sum(sources)))
 write.csv(data.frame(path=sources,md5_before=as.character(before),md5_after=as.character(tools::md5sum(sources))),file.path(RUN,'source_integrity.csv'),row.names=FALSE)
 writeLines(c('CURRENT CONTOUR FIGURES - 6 December 2026',
  'Display-only revision: eosinophil Y-axes are logarithmic, range0.03-30%; monocyte Y-axes logarithmic, range0.5-40%.',
  'Lymphocyte Y-axes remain linear0-90%; neutrophil Y-axes linear0-95%. Both sexes use identical limits within every cell type.',
  'All axis tick labels denote original percentages. Equal log-axis distances represent equal ratios, not equal percentage-point increments.',
  'All retained observations lie within these axis ranges; no observations were removed or transformed for fitting.',
  'All density estimates remain per percentage point. Eosinophils reuse the verified zero-reflected grids; other cells retain their original grids.',
  'No log-space KDE was computed or adopted. Every contour retains its original level and location in percentage coordinates.',
  'Log axes cannot show zero. Contour segments are clipped at the positive display boundary in original percentage coordinates before log mapping.',
  'No contour coordinates are clamped to create artificial horizontal lines. No complete contour components are selectively hidden.',
  'Heatmap cell boundaries are transformed explicitly, preserving the source density values and avoiding grid-coordinate shifts.',
  'Four individual lymphocyte/neutrophil PNG/PDF pairs are copied byte-identically from the current November25 set.',
  'All eight saved model curves, identities, exact formulas and polynomial/random structures are unchanged; see figure_guide.csv.',
  'All34288 retained draws and7206 people, the frozen participant exclusions, direct-age centering and midyear age convention remain unchanged.',
  'No model fitting, prediction recalculation, new density estimation or new robustness analysis occurred.',
  'All prior scientific artifacts and sources are preserved. R commands, sessionInfo, warnings, source hashes and display checks are recorded.',
  'Density peaks and model means remain distinct summaries; the log display does not validate model assumptions.',
  'Existing residual/validation limitations remain; internal post-selection CV is not independent validation and associations do not establish causal aging.'),file.path(OUT,'Contour_Methods.txt'))
 print(do.call(rbind,checks),row.names=FALSE);cat('PASS: 9 PNG/PDF pairs, four log-axis panels, matching sex ranges, no observations outside view; no model or KDE changes.\n')
}
withCallingHandlers(main(),warning=function(w){warnings_seen<<-c(warnings_seen,conditionMessage(w))})
