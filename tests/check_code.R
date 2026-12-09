# Meaningful checks for the release's privacy boundary and mathematical plumbing.
files<-list.files(c("R","scripts","research","tests"),pattern="\\.[Rr]$",recursive=TRUE,full.names=TRUE)
for(p in files)parse(p)
source("R/synthetic_data.R");source("R/public_figures.R")
a<-simulate_wbc(80L,101L);b<-simulate_wbc(80L,101L)
stopifnot(identical(a,b),all(grepl("^SIM_",a$cohort$id)))
d<-prepare_synthetic(a)
stopifnot(all(abs(d$age-(d$year+(d$month-1)/12-d$yob-.5))<1e-12),
 all(abs(d$a-(d$age-50)/10)<1e-12),
 all(abs(d$b-(d$yob-1950)/10)<1e-12),
 max(abs(rowSums(d[paste0(names(cell_names),"_pp")])-100))<1e-10)
defs<-read.csv("research/Eight_Selected_Model_Definitions.csv")
stopifnot(nrow(defs)==8L,!anyDuplicated(paste(defs$sex,defs$cell)),
 !any(c("BIC","bic_cost","runner_up_delta_BIC")%in%names(defs)),
 !any(grepl("age_within|age_mean|person_mean_age",defs$exact_lmer_call)))
for(f in defs$exact_lmer_call)parse(text=f)
cat("PASS:",length(files),"R files parse; deterministic invented data, exact direct-age convention, shares and eight primary definitions verified.\n")
