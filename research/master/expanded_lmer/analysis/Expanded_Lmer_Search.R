# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Reproducible, bounded structural search with actual lme4::lmer.
# Run from the project root: Rscript master/expanded_lmer/analysis/Expanded_Lmer_Search.R prepare
# Then run separate groups: Rscript .../Expanded_Lmer_Search.R group F eosi
# Aggregate only after all eight workers complete: Rscript .../Expanded_Lmer_Search.R aggregate
options(stringsAsFactors=FALSE,width=180)
suppressPackageStartupMessages(library(lme4))
ROOT <- Sys.getenv("GS_PROJECT_ROOT", getwd())
OUT <- Sys.getenv("GS_LMER_OUTPUT",file.path(ROOT,"master/expanded_lmer"))
dir.create(file.path(OUT,"results/groups"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(OUT,"models"),recursive=TRUE,showWarnings=FALSE)
labels <- c(eosi="Eosinophils",lymp="Lymphocytes",mono="Monocytes",neut="Neutrophils")
fixed <- c(
  age_linear="a",
  age_quadratic="a + I(a^2)",
  age_cubic="a + I(a^2) + I(a^3)",
  age_yob_additive_linear="a + b",
  age_yob_interaction_linear="a * b",
  age_quadratic_yob_linear="a + I(a^2) + b",
  age_yob_additive_quadratic="a + I(a^2) + b + I(b^2)",
  age_quadratic_by_yob_linear="(a + I(a^2)) * b",
  age_cubic_yob_linear="a + I(a^2) + I(a^3) + b",
  age_yob_additive_cubic="a + I(a^2) + I(a^3) + b + I(b^2) + I(b^3)",
  age_cubic_by_yob_linear="(a + I(a^2) + I(a^3)) * b",
  age_quadratic_by_yob_quadratic="(a + I(a^2)) * (b + I(b^2))")
random <- c(
  id_RI="(1 | id)",
  id_centered_slope_only="(0 + a | id)",
  id_correlated_RI_RS="(1 + a | id)",
  id_uncorrelated_RI_RS="(1 + a || id)",
  id_raw_age_slope_only="(0 + a0 | id)",
  id_raw_age_uncorrelated_RI_RS="(1 + a0 || id)",
  cohort_RI_id_RI="(1 | yob_group) + (1 | id)",
  cohort_RI_id_correlated="(1 | yob_group) + (1 + a | id)",
  cohort_RI_id_uncorrelated="(1 | yob_group) + (1 + a || id)",
  cohort_correlated_id_correlated="(1 + a | yob_group) + (1 + a | id)",
  cohort_uncorrelated_id_correlated="(1 + a || yob_group) + (1 + a | id)",
  cohort_correlated_id_uncorrelated="(1 + a | yob_group) + (1 + a || id)",
  cohort_uncorrelated_id_uncorrelated="(1 + a || yob_group) + (1 + a || id)")
catalog <- expand.grid(fixed_id=names(fixed),random_id=names(random),stringsAsFactors=FALSE)
catalog$model_id <- sprintf("M%03d",seq_len(nrow(catalog)))
catalog$fixed_rhs <- unname(fixed[catalog$fixed_id])
catalog$random_rhs <- unname(random[catalog$random_id])
catalog$formula <- paste("response ~",catalog$fixed_rhs,"+",catalog$random_rhs)

write_csv <- function(x,p)write.csv(x,p,row.names=FALSE,na="")
save_rds_atomic <- function(x,p) {
  tmp<-paste0(p,".tmp-",Sys.getpid());saveRDS(x,tmp,compress="gzip")
  chk<-readRDS(tmp);stopifnot(identical(class(chk),class(x)))
  stopifnot(file.rename(tmp,p));invisible(p)
}
capture_fit <- function(formula,d,optimizer="nloptwrap") {
  warn<-character();msg<-character();err<-"";tm<-proc.time()[3]
  f<-tryCatch(withCallingHandlers(
    lmer(as.formula(formula),data=d,REML=FALSE,
      control=lmerControl(optimizer=optimizer,calc.derivs=TRUE,
        optCtrl=if(optimizer=="nloptwrap")list(maxeval=100000) else list(maxfun=200000))),
    warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")},
    message=function(m){msg<<-c(msg,conditionMessage(m));invokeRestart("muffleMessage")}),
    error=function(e){err<<-conditionMessage(e);NULL})
  list(fit=f,warnings=paste(unique(warn),collapse=" || "),messages=paste(unique(msg),collapse=" || "),
       error=err,elapsed=unname(proc.time()[3]-tm),optimizer=optimizer)
}
fit_row <- function(res,catrow,sex,cell,d) {
  f<-res$fit; ok<-!is.null(f)
  oi<-if(ok)f@optinfo else NULL
  optcode<-if(ok)paste(oi$conv$opt,collapse=",") else ""
  convmsg<-if(ok)paste(oi$conv$lme4$messages,collapse=" || ") else ""
  # Boundary singularity is reported independently of convergence.
  convbad<-if(ok)any(!grepl("boundary.*singular",oi$conv$lme4$messages)) else TRUE
  optgood<-ok && (length(oi$conv$opt)==0 || all(oi$conv$opt==0))
  dropped<-if(ok)attr(getME(f,"X"),"col.dropped") else NULL
  converged<-ok && optgood && !convbad && length(dropped)==0
  theta<-if(ok)getME(f,"theta") else numeric()
  grad<-if(ok)oi$derivs$gradient else NULL
  hess<-if(ok)oi$derivs$Hessian else NULL
  scaled_grad<-if(length(grad)>0 && !is.null(hess))tryCatch(max(abs(solve(chol(hess),grad))),error=function(e)NA_real_) else NA_real_
  ll<-if(ok)logLik(f) else NA_real_
  vc<-if(ok)as.data.frame(VarCorr(f)) else NULL
  data.frame(sex=sex,cell=cell,cell_label=unname(labels[cell]),model_id=catrow$model_id,
    fixed_id=catrow$fixed_id,random_id=catrow$random_id,formula=catrow$formula,
    fixed_rhs=catrow$fixed_rhs,random_rhs=catrow$random_rhs,n=nrow(d),participants=nlevels(d$id),
    yob_groups=nlevels(d$yob_group),fitted=ok,converged=converged,
    singular=if(ok)isSingular(f,tol=1e-4) else NA,
    fixed_rank_ok=length(dropped)==0,
    dropped_fixed_columns=paste(names(dropped),collapse="; "),
    logLik=if(ok)as.numeric(ll) else NA_real_,npar=if(ok)attr(ll,"df") else NA_integer_,
    fixed_npar=if(ok)length(fixef(f)) else NA_integer_,theta_npar=length(theta),
    AIC=if(ok)AIC(f) else NA_real_,BIC=if(ok)BIC(f) else NA_real_,
    residual_SD=if(ok)sigma(f) else NA_real_,optimizer=res$optimizer,optimizer_code=optcode,
    maximum_absolute_gradient=if(length(grad)>0)max(abs(grad)) else NA_real_,maximum_scaled_gradient=scaled_grad,
    theta=paste(sprintf("%s=%.10g",names(theta),theta),collapse="; "),
    variance_components=if(ok)paste(sprintf("%s:%s:%s=%.10g",vc$grp,vc$var1,ifelse(is.na(vc$var2),"",vc$var2),vc$vcov),collapse="; ") else "",
    convergence_messages=convmsg,warnings=res$warnings,messages=res$messages,error=res$error,elapsed_seconds=res$elapsed)
}
read_data <- function()readRDS(file.path(OUT,"results/analysis_data.rds"))
args<-commandArgs(trailingOnly=TRUE);mode<-if(Sys.getenv("GS_LMER_LIBRARY_ONLY")=="1")"functions" else if(length(args))args[1] else "prepare"
if(mode=="prepare") {
  x<-read.csv(Sys.getenv("GS_DATA_PATH",file.path(ROOT,"tmp/weekly2/data/dataset.csv")))
  cohort<-read.csv(Sys.getenv("GS_COHORT_PATH",file.path(ROOT,"upload/cohort[1].csv")))
  stopifnot(!anyDuplicated(cohort$id))
  j<-match(x$id,cohort$id);stopifnot(!anyNA(j))
  x$sex<-cohort$sex[j];x$yob<-cohort$yob[j]
  excluded <- public_exclusions()
  exclusions<-data.frame(id=excluded,draws_in_input=as.integer(table(factor(x$id,levels=excluded))))
  x<-x[!x$id %in% excluded,];x<-x[order(x$id,x$year,x$month),]
  x$time<-x$year+(x$month-1)/12;x$age<-x$time-(x$yob+.5)
  x$a<-(x$age-50)/10;x$b<-(x$yob-1950)/10;x$a0<-x$age/10
  x$id<-factor(x$id);x$yob_group<-factor(x$yob)
  stopifnot(nrow(x)==public_expected("baseline_records"),nlevels(x$id)==public_expected("baseline_people"),!anyNA(x),all(x$sex %in% c("F","M")))
  stopifnot(all(sapply(split(x$yob,x$id),function(z)length(unique(z)))==1))
  stopifnot(max(abs(rowSums(x[paste0(names(labels),"_ratio")])-1))<1e-10)
  for(cell in names(labels))x[[paste0(cell,"_pp")]]<-100*x[[paste0(cell,"_ratio")]]
  save_rds_atomic(x,file.path(OUT,"results/analysis_data.rds"));write_csv(catalog,file.path(OUT,"results/candidate_catalog.csv"))
  write_csv(exclusions,file.path(OUT,"results/exclusion_audit.csv"))
  sm<-do.call(rbind,lapply(c("F","M"),function(s){d<-droplevels(x[x$sex==s,]);data.frame(sex=s,draws=nrow(d),participants=nlevels(d$id),birth_years=nlevels(d$yob_group),min_age=min(d$age),max_age=max(d$age),min_yob=min(d$yob),max_yob=max(d$yob))}))
  write_csv(sm,file.path(OUT,"results/sample_audit.csv"))
  writeLines(c("Exact outcomes: response = 100 * cell_ratio (percentage points).",
    "time = year + (month - 1)/12; age = time - (yob + 0.5). No invented birth month.",
    "a = (age - 50)/10; b = (yob - 1950)/10; a0 = age/10.",
    "All models fitted with lme4::lmer and ML (REML=FALSE). Each sex/cell uses all identical complete rows.",
    "156 distinct candidates per group, 1248 core fits. This is a bounded prespecified search, not all imaginable lmer models.",
    "Primary operational selection: lowest BIC among converged, full-rank, nonsingular candidates. Literal BIC minimum and singular results retained separately.",
    "isSingular tolerance 1e-4. Singularity is not an optimizer failure; both are reported.",
    "All participants belong to exactly one birth year. (1|yob_group/id) is therefore equivalent to (1|yob_group)+(1|id).",
    "Sex random effects cannot be estimated within a sex stratum. Pooled sex random effects have only two groups and are supplementary, not primary.",
    capture.output(sessionInfo())),file.path(OUT,"results/methods_and_session.txt"))
  print(sm)
} else if(mode=="group") {
  sex<-args[2];cell<-args[3];group<-paste(sex,cell,sep="_")
  x<-read_data();d<-droplevels(x[x$sex==sex,]);d$response<-d[[paste0(cell,"_pp")]]
  path<-file.path(OUT,"results/groups",paste0(group,"_candidates.csv"))
  rows<-list();kept<-list()
  for(i in seq_len(nrow(catalog))) {
    cr<-catalog[i,];res<-capture_fit(cr$formula,d);row<-fit_row(res,cr,sex,cell,d);rows[[i]]<-row
    if(!is.null(res$fit))kept[[cr$model_id]]<-res$fit
    tab<-do.call(rbind,rows)
    rawtop<-head(tab$model_id[order(tab$BIC,na.last=NA)],3)
    eligible<-which(tab$converged & !is.na(tab$singular) & !tab$singular)
    goodtop<-head(tab$model_id[eligible[order(tab$BIC[eligible])]],3)
    kept<-kept[intersect(names(kept),union(rawtop,goodtop))]
    write_csv(tab,path)
    if(i%%5==0 || i==1)cat(format(Sys.time()),group,i,"/",nrow(catalog),cr$model_id,"BIC",round(row$BIC,3),"singular",row$singular,"converged",row$converged,"seconds",round(row$elapsed_seconds,1),"\n")
    flush.console()
  }
  write_csv(tab,file.path(OUT,"results/groups",paste0(group,"_primary_candidates.csv")))
  # Independently refit finalists using bobyqa; retain audited result if better or if it recovers convergence.
  checks<-list()
  for(k in seq_along(kept)) {
    mid<-names(kept)[k];ii<-match(mid,tab$model_id);cr<-catalog[match(mid,catalog$model_id),]
    old<-tab[ii,];rr<-capture_fit(cr$formula,d,"bobyqa");new<-fit_row(rr,cr,sex,cell,d)
    checks[[k]]<-data.frame(sex=sex,cell=cell,model_id=mid,primary_BIC=old$BIC,alternate_BIC=new$BIC,
      absolute_BIC_difference=abs(old$BIC-new$BIC),primary_converged=old$converged,alternate_converged=new$converged,
      primary_singular=old$singular,alternate_singular=new$singular,
      maximum_fixed_effect_difference=if(!is.null(rr$fit))max(abs(fixef(kept[[mid]])-fixef(rr$fit))) else NA_real_,
      alternate_messages=new$convergence_messages,alternate_warnings=new$warnings)
    if(new$converged && (!old$converged || new$BIC<old$BIC)) {tab[ii,]<-new;kept[[mid]]<-rr$fit}
    cat(format(Sys.time()),group,"alternate",mid,"BIC difference",new$BIC-old$BIC,"\n");flush.console()
  }
  tab$delta_BIC_literal<-tab$BIC-min(tab$BIC,na.rm=TRUE)
  elig<-which(tab$converged & !is.na(tab$singular) & !tab$singular)
  stopifnot(length(elig)>0)
  best<-elig[which.min(tab$BIC[elig])];raw<-which.min(tab$BIC)
  tab$delta_BIC_eligible<-tab$BIC-tab$BIC[best];tab$selected_eligible<-seq_len(nrow(tab))==best;tab$selected_literal<-seq_len(nrow(tab))==raw
  selected<-tab[best,];selected$runner_up_delta_BIC<-sort(tab$BIC[elig])[2]-selected$BIC
  selected$literal_model_id<-tab$model_id[raw];selected$literal_BIC<-tab$BIC[raw];selected$literal_singular<-tab$singular[raw];selected$literal_converged<-tab$converged[raw]
  selected$BIC_cost_of_eligibility<-selected$BIC-tab$BIC[raw]
  selected$exact_lmer_call<-paste0("lmer(",sub("response",paste0(cell,"_pp"),selected$formula,fixed=TRUE),", data = subset(dataset, sex == '",sex,"'), REML = FALSE)")
  write_csv(tab,path);write_csv(selected,file.path(OUT,"results/groups",paste0(group,"_selected.csv")))
  write_csv(do.call(rbind,checks),file.path(OUT,"results/groups",paste0(group,"_optimizer_checks.csv")))
  for(mid in unique(c(tab$model_id[best],tab$model_id[raw]))) {
    f<-kept[[mid]]
    if(is.null(f))f<-capture_fit(tab$formula[match(mid,tab$model_id)],d)$fit
    save_rds_atomic(f,file.path(OUT,"models",paste0(group,"_",mid,".rds")))
  }
  # Numerical equivalence audit using the selected fixed effects and id uncorrelated random intercept/slope.
  rr<-selected$fixed_rhs
  alias_forms<-c(double_bar=paste("response ~",rr,"+ (1 + a || id)"),
    explicit_independent=paste("response ~",rr,"+ (1 | id) + (0 + a | id)"),
    nested_cohort=paste("response ~",rr,"+ (1 | yob_group/id)"),
    additive_cohort=paste("response ~",rr,"+ (1 | yob_group) + (1 | id)"))
  af<-lapply(alias_forms,function(ff)capture_fit(ff,d)$fit)
  aliases<-do.call(rbind,lapply(list(c(1,2),c(3,4)),function(j){f1<-af[[j[1]]];f2<-af[[j[2]]];data.frame(sex=sex,cell=cell,
    formulation_1=alias_forms[j[1]],formulation_2=alias_forms[j[2]],
    logLik_difference=as.numeric(logLik(f1)-logLik(f2)),BIC_difference=BIC(f1)-BIC(f2),
    maximum_fitted_difference=max(abs(fitted(f1)-fitted(f2))))}))
  write_csv(aliases,file.path(OUT,"results/groups",paste0(group,"_alias_checks.csv")))
  cat("COMPLETE",group,"SELECTED",selected$model_id,selected$formula,"BIC",selected$BIC,"\n")
} else if(mode=="aggregate") {
  groups<-as.vector(outer(c("F","M"),names(labels),paste,sep="_"))
  for(suffix in c("candidates","selected","optimizer_checks","alias_checks")) {
    ps<-file.path(OUT,"results/groups",paste0(groups,"_",suffix,".csv"));stopifnot(all(file.exists(ps)))
    tab<-do.call(rbind,lapply(ps,read.csv,check.names=FALSE,colClasses=c(sex="character")))
    write_csv(tab,file.path(OUT,"results",paste0("all_",suffix,".csv")))
  }
  candidates<-read.csv(file.path(OUT,"results/all_candidates.csv"));selected<-read.csv(file.path(OUT,"results/all_selected.csv"))
  stopifnot(nrow(candidates)==1248,nrow(selected)==8)
  audit<-do.call(rbind,lapply(split(candidates,paste(candidates$sex,candidates$cell,sep="_")),function(z)data.frame(sex=z$sex[1],cell=z$cell[1],candidates=nrow(z),successful=sum(z$fitted),converged=sum(z$converged),singular=sum(z$singular,na.rm=TRUE),eligible=sum(z$converged & !z$singular,na.rm=TRUE),rank_deficient=sum(!z$fixed_rank_ok))))
  write_csv(audit,file.path(OUT,"results/search_audit.csv"))
  print(selected[,c("sex","cell","model_id","fixed_id","random_id","BIC","runner_up_delta_BIC","literal_model_id","literal_singular","BIC_cost_of_eligibility")]);print(audit)
} else if(mode=="functions") invisible(NULL) else stop("Unknown mode")
