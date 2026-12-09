# Rerender only an existing synthetic demo; never read private study artifacts.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop("Supply an existing runs/synthetic-* directory.")
source("R/synthetic_data.R");source("R/public_figures.R")
d<-prepare_synthetic(list(measurements=read.csv(file.path(args[1],"synthetic_measurements.csv")),
                         cohort=read.csv(file.path(args[1],"synthetic_cohort.csv"))))
stopifnot(all(grepl("^SIM_",as.character(d$id))))
models<-readRDS(file.path(args[1],"models/eight_selected_lmer_objects.rds"))
render_public_figures(d,models,"figures")
cat("PASS: rerendered synthetic figures from saved synthetic fits.\n")
