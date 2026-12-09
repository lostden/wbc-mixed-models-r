# Portable R graphics companion. Every public image uses simulate_wbc() output.
cell_names <- c(eosi="Eosinophils", lymp="Lymphocytes", mono="Monocytes", neut="Neutrophils")
sex_colors <- c(F="#A53678", M="#087F8C")
navy <- "#17324D"

mean_prediction <- function(f, grid) {
  X <- model.matrix(delete.response(terms(lme4::nobars(formula(f)))),grid)
  X <- X[,names(lme4::fixef(f)),drop=FALSE]
  V <- as.matrix(vcov(f))
  mu <- drop(X %*% lme4::fixef(f))
  se <- sqrt(pmax(0,rowSums((X %*% V)*X)))
  data.frame(age=grid$age, mean=mu, lower=mu-qnorm(.975)*se, upper=mu+qnorm(.975)*se)
}

prediction_grid <- function(d, n=251L) {
  r <- quantile(d$age,c(.05,.95))
  g <- data.frame(age=seq(r[1],r[2],length.out=n))
  g$yob <- median(d$time)-g$age-.5
  g$a <- (g$age-50)/10; g$b <- (g$yob-1950)/10
  g
}

# Gaussian KDE in percentage coordinates, reflected at zero. Reflection repairs
# the lower support boundary; a log display does not transform the fitted model.
reflected_kde <- function(age, share, h, xlim, ylim, n=180L) {
  k <- MASS::kde2d(c(age,age),c(share,-share),h=h,n=n,lims=c(xlim,ylim))
  k$z <- 2*k$z
  k$relative <- k$z/max(k$z)
  k
}

closed_contours <- function(k, minimum) {
  z <- contourLines(k$x,k$y,k$relative,levels=seq(.1,.9,.1))
  # Selection of displayed lines is explicit; no points are removed or moved.
  Filter(function(a) length(a$x)>3L &&
    abs(a$x[1]-tail(a$x,1))<1e-7 && abs(a$y[1]-tail(a$y,1))<1e-7 &&
    min(a$y)>=minimum, z)
}

make_objects <- function(d,models) {
  objects <- list()
  defs <- read.csv("research/Eight_Selected_Model_Definitions.csv",stringsAsFactors=FALSE)
  for(cell in names(cell_names)) {
    v <- d[[paste0(cell,"_pp")]]
    xl <- range(d$age)+c(-2,2)
    log_y <- cell %in% c("eosi","mono")
    yl <- if(log_y) c(min(v)*.8,max(v)*1.1) else c(0,min(100,max(v)*1.08))
    h <- c(MASS::bandwidth.nrd(d$age),MASS::bandwidth.nrd(v))
    for(sex in c("F","M")) {
      key <- paste(sex,cell,sep="_"); dd <- d[d$sex==sex,]
      values <- dd[[paste0(cell,"_pp")]]
      k <- reflected_kde(dd$age,values,h,xl,c(0,yl[2]))
      cl <- closed_contours(k,min(values))
      stopifnot(length(cl)>0L)
      p <- mean_prediction(models[[key]],prediction_grid(dd))
      objects[[key]] <- list(sex=sex,cell=cell,d=dd,values=values,xl=xl,yl=yl,
        log_y=log_y,k=k,contours=cl,p=p,
        model_id=defs$model_id[defs$sex==sex & defs$cell==cell])
    }
  }
  objects
}

draw_contour <- function(ob,small=FALSE) {
  tr <- if(ob$log_y)log10 else identity
  col <- sex_colors[ob$sex]
  par(mar=c(4.2,4.4,3.1,1),mgp=c(2.7,.7,0),las=1,col.axis=navy,col.lab=navy)
  plot(NA,xlim=ob$xl,ylim=tr(ob$yl),axes=FALSE,xlab="Age (years)",
       ylab=if(ob$log_y)"Four-cell share (%; log axis)" else "Four-cell share (%)",bty="n")
  abline(v=seq(10,90,10),h=axTicks(2),col="#E9EEF1",lwd=.6)
  points(ob$d$age,tr(ob$values),pch=16,cex=if(small).32 else .42,col=adjustcolor("#627487",.15))
  for(z in ob$contours)lines(z$x,tr(z$y),col=col,lwd=if(small)1.3 else 1.8)
  good <- !ob$log_y | ob$p$mean>0
  lines(ob$p$age[good],tr(ob$p$mean[good]),col=navy,lwd=2.3)
  axis(1,col="#BFCAD2",col.axis=navy)
  if(ob$log_y) {
    ticks <- c(.1,.2,.5,1,2,5,10,20,50,100)
    ticks <- ticks[ticks>=ob$yl[1] & ticks<=ob$yl[2]]
    axis(2,at=tr(ticks),labels=ticks,col=NA,col.axis=navy)
  } else axis(2,col=NA,col.axis=navy)
  title(main=paste(cell_names[ob$cell],if(ob$sex=="F")"/ Female" else "/ Male",paste0("(",ob$model_id,")")),
        adj=0,col.main=navy,cex.main=if(small)1.05 else 1.2)
  mtext("Simulated observations and fitted mean",side=3,line=.15,adj=0,cex=.68,col="#657686")
}

render_public_figures <- function(d,models,out) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  objects <- make_objects(d,models)
  keys <- c(paste0("F_",names(cell_names)),paste0("M_",names(cell_names)))
  open_png <- function(name,w,h,res=140) {
    png(file.path(out,paste0(name,".png")),width=w,height=h,res=res,type="cairo",bg="white")
    par(family="sans")
  }
  for(key in keys) {
    open_png(paste0("contour_",key),1400,850)
    par(oma=c(2,0,0,0));draw_contour(objects[[key]])
    mtext("SYNTHETIC DATA - Demonstration only - No Generation Scotland participant data",1,outer=TRUE,line=.5,cex=.8,col=navy)
    dev.off()
  }
  open_png("contour_overview",2400,1300,160)
  par(mfrow=c(2,4),oma=c(3,0,3,0))
  for(key in keys)draw_contour(objects[[key]],TRUE)
  mtext("White blood cells: age, variation and density",3,outer=TRUE,line=1.2,adj=.02,cex=1.5,font=2,col=navy)
  mtext("SIMULATED DATA - Female/male ranges match by cell - Contour levels are density fractions, not coverage probabilities",1,outer=TRUE,line=1,cex=.85,col=navy)
  dev.off()
  # GitHub social preview dimensions. This is scientific R output, not AI artwork.
  open_png("cover",1280,640,110)
  par(mfrow=c(1,2),oma=c(2.3,0,4.6,0),cex=.86)
  draw_contour(objects$F_eosi);draw_contour(objects$M_eosi)
  mtext("White blood cell modelling in R",3,outer=TRUE,line=2.6,adj=.04,cex=1.9,font=2,col=navy)
  mtext("Mixed-effects models  /  Contour visualization  /  Sensitivity analysis",3,outer=TRUE,line=.9,adj=.04,cex=1.02,col="#526B7F")
  mtext("SIMULATED DATA - Public methods demonstration - Manas Agarwal",1,outer=TRUE,line=.6,adj=.04,cex=.94,font=2,col=navy)
  dev.off()
  # Eight fixed-effect mean curves with pointwise 95% Wald mean intervals.
  open_png("mean_curve_overview",2400,1300,160)
  par(mfrow=c(2,4),oma=c(3,0,3,0))
  for(key in keys) {
    ob<-objects[[key]];p<-ob$p;col<-sex_colors[ob$sex]
    both<-rbind(objects[[paste0("F_",ob$cell)]]$p,objects[[paste0("M_",ob$cell)]]$p)
    yl<-range(both$lower,both$upper);lg<-ob$log_y && yl[1]>0
    par(mar=c(4,4.4,3,1),mgp=c(2.7,.7,0),las=1)
    plot(p$age,p$mean,type="n",ylim=yl,log=if(lg)"y" else "",xlab="Age at reference time",ylab="Predicted share (%)",bty="n")
    polygon(c(p$age,rev(p$age)),c(p$lower,rev(p$upper)),col=adjustcolor(col,.17),border=NA)
    lines(p$age,p$mean,col=col,lwd=2.5)
    title(main=paste(cell_names[ob$cell],ob$sex,ob$model_id),adj=0,col.main=navy)
  }
  mtext("Eight model specifications: estimated mean curves",3,outer=TRUE,line=1.1,adj=.02,cex=1.5,font=2,col=navy)
  mtext("SIMULATED DATA - Bands show uncertainty in a mean, not individual prediction intervals - Associations are not causal effects",1,outer=TRUE,line=1,cex=.85,col=navy)
  dev.off()
  invisible(objects)
}
