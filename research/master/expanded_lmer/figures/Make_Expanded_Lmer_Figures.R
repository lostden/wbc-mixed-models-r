# Public source copy: original R workflow with private inputs externalized.
# See docs/SOURCE_MAP.md for scope and runtime verification.
source(Sys.getenv("WBC_PUBLIC_CONFIG", file.path(getwd(), "R/release_config.R")))
# Native-R figures for the bounded, audited lme4 model search.
# Run from project root after the search's final recovery/aggregation step:
# Rscript master/expanded_lmer/figures/Make_Expanded_Lmer_Figures.R
# Required packages: lme4 (all graphics otherwise use base R).
# Reads the exact selected merMod objects; does not refit or reselect models.
options(stringsAsFactors = FALSE, width = 180)
suppressPackageStartupMessages(library(lme4))
ROOT <- Sys.getenv("GS_PROJECT_ROOT", getwd())
BASE <- Sys.getenv("GS_LMER_OUTPUT", file.path(ROOT, "master/expanded_lmer"))
OUT <- file.path(BASE, "figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(file.path(BASE, "results/all_selected.csv")))
d <- readRDS(file.path(BASE, "results/analysis_data.rds"))
selected <- read.csv(file.path(BASE, "results/all_selected.csv"), check.names = FALSE,
                     colClasses = c(sex = "character"))
candidates <- read.csv(file.path(BASE, "results/all_candidates.csv"), check.names = FALSE,
                       colClasses = c(sex = "character"))
cells <- c("eosi", "lymp", "mono", "neut")
cell_names <- c(eosi = "Eosinophils", lymp = "Lymphocytes", mono = "Monocytes", neut = "Neutrophils")
sex_names <- c(F = "Female", M = "Male")
sex_colors <- c(F = "#A53678", M = "#087F8C")
navy <- "#17324D"
gray <- "#75818B"
time_ref <- median(d$time)
selected <- selected[match(as.vector(t(outer(c("F", "M"), cells, paste, sep = "_"))),
                           paste(selected$sex, selected$cell, sep = "_")), ]
stopifnot(nrow(selected) == 8, !anyNA(selected$model_id), all(selected$converged), !any(selected$singular))

random_labels <- c(
  id_RI = "ID: intercept only",
  id_centered_slope_only = "ID: age-50 slope only",
  id_correlated_RI_RS = "ID: correlated intercept + slope",
  id_uncorrelated_RI_RS = "ID: uncorrelated, age 50 origin",
  id_raw_age_slope_only = "ID: age-0 slope only",
  id_raw_age_uncorrelated_RI_RS = "ID: uncorrelated, age 0 origin",
  cohort_RI_id_RI = "Cohort intercept + ID intercept",
  cohort_RI_id_correlated = "Cohort intercept + ID correlated",
  cohort_RI_id_uncorrelated = "Cohort intercept + ID uncorrelated",
  cohort_correlated_id_correlated = "Cohort correlated + ID correlated",
  cohort_uncorrelated_id_correlated = "Cohort uncorrelated + ID correlated",
  cohort_correlated_id_uncorrelated = "Cohort correlated + ID uncorrelated",
  cohort_uncorrelated_id_uncorrelated = "Cohort uncorrelated + ID uncorrelated"
)

render <- function(filename, width, height, draw) {
  png(file.path(OUT, paste0(filename, ".png")), width = width, height = height,
      res = 200, type = "cairo", bg = "white")
  draw(); dev.off()
  pdf(file.path(OUT, paste0(filename, ".pdf")), width = width / 200,
      height = height / 200, family = "Helvetica", useDingbats = FALSE, bg = "white")
  draw(); dev.off()
}

fixed_prediction <- function(f, grid) {
  tt <- delete.response(terms(nobars(formula(f))))
  X <- model.matrix(tt, grid)
  beta <- fixef(f)
  stopifnot(all(names(beta) %in% colnames(X)))
  X <- X[, names(beta), drop = FALSE]
  V <- as.matrix(vcov(f))[names(beta), names(beta), drop = FALSE]
  stopifnot(all(is.finite(V)))
  se2 <- rowSums((X %*% V) * X)
  stopifnot(min(se2) > -1e-8)
  mu <- as.vector(X %*% beta)
  se <- sqrt(pmax(se2, 0))
  data.frame(fitted_pp = mu, se_pp = se, lower_pp = mu - qnorm(.975) * se,
             upper_pp = mu + qnorm(.975) * se)
}

objects <- list(); curve_rows <- list(); bin_rows <- list(); guides <- list(); diagnostics <- list(); prediction_checks <- list()
for (i in seq_len(nrow(selected))) {
  s <- selected[i, ]; key <- paste(s$sex, s$cell, sep = "_")
  fit_path <- file.path(BASE, "models", paste0(key, "_", s$model_id, ".rds"))
  f <- readRDS(fit_path)
  dd <- droplevels(d[d$sex == s$sex, ])
  stopifnot(nobs(f) == nrow(dd), max(abs(model.response(model.frame(f)) - dd[[paste0(s$cell, "_pp")]])) < 1e-9)
  qs <- quantile(dd$age, c(.05, .95))
  age <- seq(qs[1], qs[2], length.out = 251)
  grid <- data.frame(age = age, yob = time_ref - age - .5)
  grid$a <- (grid$age - 50) / 10
  grid$b <- (grid$yob - 1950) / 10
  grid$a0 <- grid$age / 10
  pred <- cbind(data.frame(sex = s$sex, cell = s$cell, model_id = s$model_id,
                          time_ref = time_ref), grid, fixed_prediction(f, grid))
  check_grid <- grid
  check_grid$id <- rep(dd$id[1], nrow(check_grid))
  direct_prediction <- predict(f, newdata = check_grid, re.form = NA, allow.new.levels = TRUE)
  maximum_difference <- max(abs(direct_prediction - pred$fitted_pp))
  stopifnot(maximum_difference < 1e-10)
  prediction_checks[[key]] <- data.frame(sex = s$sex, cell = s$cell, model_id = s$model_id,
                                        maximum_difference_from_lme4_predict = maximum_difference)
  ref <- dd[abs(dd$time - time_ref) <= .5 & dd$age >= qs[1] & dd$age <= qs[2], ]
  ref$age_bin <- floor(ref$age / 5) * 5
  ref$response <- ref[[paste0(s$cell, "_pp")]]
  bins <- do.call(rbind, lapply(split(ref, ref$age_bin), function(z) {
    data.frame(age_bin = z$age_bin[1], age = mean(z$age), mean_pp = mean(z$response),
               draws = nrow(z), participants = length(unique(z$id)))
  }))
  bins <- bins[bins$draws >= 30 & bins$participants >= 15, , drop = FALSE]
  bins$sex <- s$sex; bins$cell <- s$cell
  fitted_cond <- fitted(f); residual_std <- resid(f) / sigma(f)
  keep <- unique(round(seq(1, nrow(dd), length.out = min(4000L, nrow(dd)))))
  same_id <- head(as.character(dd$id), -1L) == tail(as.character(dd$id), -1L)
  corr_adj <- cor(head(residual_std, -1L)[same_id], tail(residual_std, -1L)[same_id])
  fit_bins <- cut(fitted_cond, unique(quantile(fitted_cond, seq(0, 1, length.out = 21))), include.lowest = TRUE)
  residual_bins <- aggregate(cbind(fitted = fitted_cond, residual = residual_std), list(bin = fit_bins), mean)
  diagnostic_row <- data.frame(sex = s$sex, cell = s$cell, model_id = s$model_id,
    n = nrow(dd), residual_SD_pp = sigma(f), mean_standardized_residual = mean(residual_std),
    proportion_abs_standardized_residual_over_3 = mean(abs(residual_std) > 3),
    correlation_abs_residual_fitted = cor(abs(residual_std), fitted_cond),
    correlation_adjacent_within_id_residuals = corr_adj,
    fitted_conditional_min_pp = min(fitted_cond), fitted_conditional_max_pp = max(fitted_cond),
    population_curve_min_pp = min(pred$fitted_pp), population_curve_max_pp = max(pred$fitted_pp),
    population_curve_CI_min_pp = min(pred$lower_pp), population_curve_CI_max_pp = max(pred$upper_pp),
    population_curve_outside_0_100 = any(pred$fitted_pp < 0 | pred$fitted_pp > 100),
    population_curve_CI_outside_0_100 = any(pred$lower_pp < 0 | pred$upper_pp > 100))
  objects[[key]] <- list(selected = s, fit = f, data = dd, predictions = pred, bins = bins,
                        fitted = fitted_cond, residual_std = residual_std, sampled = keep,
                        residual_bins = residual_bins)
  curve_rows[[key]] <- pred; bin_rows[[key]] <- bins; diagnostics[[key]] <- diagnostic_row
  guides[[key]] <- data.frame(sex = s$sex, cell = s$cell, cell_name = unname(cell_names[s$cell]),
    model_id = s$model_id, png = paste0("Selected_", key, ".png"),
    pdf = paste0("Selected_", key, ".pdf"), exact_lmer_call = s$exact_lmer_call,
    random_structure_label = unname(random_labels[s$random_id]),
    BIC = s$BIC, runner_up_delta_BIC = s$runner_up_delta_BIC,
    time_reference = time_ref, age_min = min(age), age_max = max(age),
    line_meaning = "Fixed-effect population mean, with all random effects set to zero; age and birth year change together at fixed calendar time.",
    band_meaning = "Pointwise 95% Wald confidence interval for the mean, conditional on the selected model; not an individual prediction interval or a model-selection-adjusted interval.",
    dot_meaning = "Unadjusted draw-weighted mean in five-year age bins among draws within 0.5 years of the reference time; minimum 30 draws and 15 people per bin.",
    support = "Curve limited to the sex-specific 5th to 95th percentiles of observed age; interpolated fractional birth years enter the fixed-effect terms only.",
    caution = "The curve is a joint age/cohort association at one calendar time, not a causal within-person aging effect or a future forecast.")
}

all_curves <- do.call(rbind, curve_rows); all_bins <- do.call(rbind, bin_rows)
write.csv(all_curves, file.path(OUT, "selected_model_curves.csv"), row.names = FALSE)
write.csv(all_bins, file.path(OUT, "descriptive_reference_window_bins.csv"), row.names = FALSE)
write.csv(do.call(rbind, guides), file.path(OUT, "figure_guide.csv"), row.names = FALSE)
write.csv(do.call(rbind, diagnostics), file.path(OUT, "selected_model_diagnostics.csv"), row.names = FALSE)
write.csv(do.call(rbind, prediction_checks), file.path(OUT, "prediction_crosscheck.csv"), row.names = FALSE)

# One vertical range per cell keeps the female/male panels visually comparable.
y_limits <- setNames(lapply(cells, function(cell) {
  ps <- all_curves[all_curves$cell == cell, ]; bs <- all_bins[all_bins$cell == cell, ]
  r <- range(c(ps$lower_pp, ps$upper_pp, bs$mean_pp), finite = TRUE)
  pad <- max(diff(r) * .12, .05)
  c(r[1] - pad, r[2] + pad)
}), cells)

curve_plot <- function(ob, combined = FALSE) {
  s <- ob$selected; p <- ob$predictions; z <- ob$bins; color <- sex_colors[s$sex]
  if (!combined) par(oma = c(0, 0, 2.0, 0), mar = c(4.7, 5.6, 2.6, 1.0), mgp = c(3.0, .75, 0), family = "sans",
                     cex.axis = 1.22, cex.lab = 1.32, las = 1, col.axis = navy, col.lab = navy)
  plot(p$age, p$fitted_pp, type = "n", ylim = y_limits[[s$cell]], bty = "n", xaxt = "n",
       xlab = if (combined) "Age at reference time (years)" else "Age at reference time (years)",
       ylab = "Share of four-cell total (%)", xaxs = "i")
  axis(1, at = seq(20, 80, 10), col = "#B6C0C7", col.axis = navy)
  abline(h = axTicks(2), col = "#E6EAED", lwd = .8)
  polygon(c(p$age, rev(p$age)), c(p$lower_pp, rev(p$upper_pp)),
          col = adjustcolor(color, alpha.f = .16), border = NA)
  lines(p$age, p$fitted_pp, col = color, lwd = if (combined) 2.9 else 3.2)
  points(z$age, z$mean_pp, pch = 21, bg = "white", col = gray,
         cex = if (combined) .85 else 1.10, lwd = 1.6)
  if (combined) title(main = paste(cell_names[s$cell], "|", sex_names[s$sex]),
                      adj = 0, col.main = navy, cex.main = 1.20, line = 1.1)
  if (!combined) mtext(paste(cell_names[s$cell], "|", sex_names[s$sex]), side = 3,
                       outer = TRUE, line = .3, adj = .115, col = navy, cex = 1.65, font = 2)
  if (combined) mtext(paste0(s$model_id, "  |  ", sub("ID: ", "", random_labels[s$random_id], fixed = TRUE)),
                     side = 3, line = -.05, adj = 0, cex = .61, col = gray)
  if (!combined) {
    legend(x = par("usr")[1], y = par("usr")[4] + diff(par("usr")[3:4]) * .083,
           legend = c("Model mean", "95% confidence band", "Observed bin mean"),
           col = c(color, adjustcolor(color, alpha.f = .28), gray), lwd = c(3, 9, NA),
           pch = c(NA, NA, 21), pt.bg = "white", bty = "n", cex = .90,
           seg.len = 1.7, text.col = navy, y.intersp = 1.15, xpd = NA, horiz = TRUE)
  }
}

for (key in names(objects)) {
  ob <- objects[[key]]
  render(paste0("Selected_", key), 2000, 1125, function() curve_plot(ob))
}
render("Selected_All_Eight_Models", 4000, 2250, function() {
  par(mfrow = c(2, 4), oma = c(4.2, .1, 3.7, .1), mar = c(4.4, 4.6, 3.1, .8),
      mgp = c(2.9, .7, 0), family = "sans", cex.axis = 1.02, cex.lab = 1.02,
      las = 1, col.axis = navy, col.lab = navy)
  for (key in names(objects)) curve_plot(objects[[key]], combined = TRUE)
  mtext("Eight selected mixed-effects models", side = 3, outer = TRUE, line = 1.6,
        font = 2, cex = 1.9, adj = .02, col = navy)
  mtext("Same 156-candidate search per group | lowest BIC among converged, full-rank, nonsingular models", side = 3,
        outer = TRUE, line = .15, cex = 1.02, adj = .02, col = gray)
  mtext(sprintf("Lines: fixed-effect means at calendar time %.3f. Shading: pointwise 95%% confidence intervals. Open dots: descriptive age-bin means near that time.", time_ref),
        side = 1, outer = TRUE, line = 1.0, cex = .88, adj = .02, col = navy)
  mtext("Age and birth year vary together. These are population age/cohort patterns, not isolated within-person aging effects. Curves use the central 90% of observed ages.",
        side = 1, outer = TRUE, line = 2.45, cex = .88, adj = .02, col = navy)
})

# Profile each random-effects family over all 12 fixed-effect specifications.
# Only eligible candidates enter these minima; all excluded candidates remain in the full audit.
comparison <- do.call(rbind, lapply(split(candidates, paste(candidates$sex, candidates$cell, candidates$random_id, sep = "|")), function(z) {
  s <- selected[selected$sex == z$sex[1] & selected$cell == z$cell[1], ]
  good <- z[z$converged & !is.na(z$singular) & !z$singular & z$fixed_rank_ok, ]
  data.frame(sex = z$sex[1], cell = z$cell[1], random_id = z$random_id[1], eligible = nrow(good),
    minimum_BIC = if (nrow(good)) min(good$BIC) else NA_real_,
    delta_BIC = if (nrow(good)) min(good$BIC) - s$BIC else NA_real_,
    best_model_id = if (nrow(good)) good$model_id[which.min(good$BIC)] else "",
    selected_family = s$random_id == z$random_id[1])
}))
write.csv(comparison, file.path(OUT, "random_structure_comparison.csv"), row.names = FALSE)
render("Random_Structure_Comparison", 3600, 3300, function() {
  par(mfrow = c(4, 2), oma = c(4.0, .1, 4.4, .1), mar = c(3.2, 16.3, 2.7, 1.1),
      mgp = c(2.0, .55, 0), family = "sans", cex.axis = .95, cex.lab = 1.0, las = 1)
  for (cell in cells) for (sex in c("F", "M")) {
    z <- comparison[comparison$sex == sex & comparison$cell == cell, ]
    z <- z[match(names(random_labels), z$random_id), ]
    yy <- rev(seq_len(nrow(z)))
    xx <- log1p(pmax(z$delta_BIC, 0))
    max_delta <- max(c(100, z$delta_BIC), na.rm = TRUE)
    xmax <- log1p(max_delta) * 1.06
    plot(NA, xlim = c(0, xmax), ylim = c(.5, length(yy) + .5), bty = "n", yaxt = "n", xaxt = "n",
         xlab = "Best eligible BIC minus selected BIC", ylab = "", xaxs = "i")
    ticks <- c(0, 2, 10, 50, 200, 1000, 5000, 20000, 100000)
    ticks <- ticks[log1p(ticks) <= xmax]
    abline(v = log1p(ticks), col = "#E6EAED", lwd = .8)
    axis(1, at = log1p(ticks), labels = ticks, col = "#B6C0C7", col.axis = navy)
    axis(2, at = yy, labels = unname(random_labels[z$random_id]), tick = FALSE, cex.axis = .88, col.axis = navy)
    valid <- is.finite(xx)
    segments(0, yy[valid], xx[valid], yy[valid], col = "#B6C0C7", lwd = 1.8)
    points(xx[valid], yy[valid], pch = ifelse(z$selected_family[valid], 18, 16),
           col = ifelse(z$selected_family[valid], sex_colors[sex], gray),
           cex = ifelse(z$selected_family[valid], 1.6, .95))
    if (any(!valid)) text(rep(xmax * .04, sum(!valid)), yy[!valid], "No eligible fit", adj = 0,
                         cex = .75, col = "#A04444")
    title(main = paste(cell_names[cell], "|", sex_names[sex]), adj = 0, col.main = navy, cex.main = 1.28, line = 1)
  }
  mtext("Which random-effects structures survive the broader search?", side = 3, outer = TRUE,
        adj = .02, line = 2.1, cex = 1.7, font = 2, col = navy)
  mtext("Each dot is the lowest BIC among 12 fixed-effect specifications in that random-effects family. Colored diamonds mark the selected family.",
        side = 3, outer = TRUE, adj = .02, line = .7, cex = .95, col = navy)
  mtext("Horizontal spacing uses log(1 + delta BIC); lower is better. Comparisons apply within each sex and cell type only.", side = 1,
        outer = TRUE, adj = .02, line = 1.0, cex = .95, col = navy)
  mtext("No eligible fit = all candidates in that family were singular, had convergence warnings, or had rank problems. Singular fits remain in the complete audit.", side = 1,
        outer = TRUE, adj = .02, line = 2.35, cex = .95, col = navy)
})

diagnostic_page <- function(ob) {
  s <- ob$selected; color <- sex_colors[s$sex]; k <- ob$sampled
  par(mfrow = c(1, 2), oma = c(3.1, .1, 3.1, .1), mar = c(4.8, 4.8, 2.0, 1.0),
      family = "sans", las = 1, mgp = c(3, .7, 0), cex.lab = 1.02, cex.axis = .97)
  plot(ob$fitted[k], ob$residual_std[k], pch = 16, cex = .32, col = adjustcolor(color, alpha.f = .22),
       xlab = "Conditional fitted share (%)", ylab = "Standardized conditional residual", bty = "n")
  abline(h = 0, col = navy, lty = 2, lwd = 1.5)
  lines(ob$residual_bins$fitted, ob$residual_bins$residual, col = navy, lwd = 2.3)
  title(main = "Residuals versus fitted", col.main = navy, adj = 0, cex.main = 1.15)
  qqnorm(ob$residual_std, pch = 16, cex = .23, col = adjustcolor(color, alpha.f = .28),
         main = "", xlab = "Normal theoretical quantile", ylab = "Standardized conditional residual", bty = "n")
  qqline(ob$residual_std, col = navy, lwd = 2)
  title(main = "Residual normal-quantile plot", col.main = navy, adj = 0, cex.main = 1.15)
  mtext(paste(cell_names[s$cell], "|", sex_names[s$sex], "|", s$model_id, "diagnostics"),
        side = 3, outer = TRUE, line = 1.0, adj = .02, font = 2, cex = 1.4, col = navy)
  mtext("Left: up to 4,000 evenly indexed observations for display; navy curve uses all draws. Right: all conditional residuals.",
        side = 1, outer = TRUE, line = .7, adj = .02, cex = .85, col = navy)
  mtext("Patterns diagnose model limitations; normality is not established by a high fitted R-squared. These plots are not formal independence tests.",
        side = 1, outer = TRUE, line = 2.0, adj = .02, cex = .85, col = navy)
}
pdf(file.path(OUT, "Selected_Model_Diagnostics.pdf"), width = 12, height = 6.75,
    family = "Helvetica", useDingbats = FALSE, onefile = TRUE)
for (key in names(objects)) diagnostic_page(objects[[key]])
dev.off()
for (key in names(objects)) {
  png(file.path(OUT, paste0("Diagnostics_", key, ".png")), width = 2400, height = 1350,
      res = 200, type = "cairo", bg = "white")
  diagnostic_page(objects[[key]]); dev.off()
}

# Explicit check of composition: separately fitted means need not sum to 100%.
composition <- do.call(rbind, lapply(c("F", "M"), function(sex) {
  ps <- lapply(cells, function(cell) objects[[paste(sex, cell, sep = "_")]]$predictions)
  stopifnot(all(vapply(ps, function(p) identical(p$age, ps[[1]]$age), logical(1))))
  total <- Reduce(`+`, lapply(ps, `[[`, "fitted_pp"))
  data.frame(sex = sex, age = ps[[1]]$age, sum_fitted_shares_pp = total, departure_from_100_pp = total - 100)
}))
write.csv(composition, file.path(OUT, "fitted_share_sum_check.csv"), row.names = FALSE)

writeLines(c(
  "EXPANDED LMER FIGURE GUIDE",
  "All graphs were executed in native R from the exact selected lme4::lmer model objects; no model refitting occurs in this figure script.",
  sprintf("Reference calendar time: %.10f (the median measurement time).", time_ref),
  "Age = year + (month - 1)/12 - (birth year + 0.5). This is a midyear convention, not an assigned biological birth month.",
  "On each plotted curve, birth year = reference calendar time - age - 0.5. All random effects are set to zero.",
  "Therefore the displayed curve is a population age/cohort pattern at one calendar time, not an isolated age effect or future forecast.",
  "a = (age - 50)/10; b = (birth year - 1950)/10; a0 = age/10. Responses are 100 times the corresponding four-cell ratio.",
  "Shading is a pointwise 95% Wald confidence band for the fixed-effect mean, conditional on the selected model. It does not include individual variability or model-selection uncertainty.",
  "Open dots are unadjusted, draw-weighted five-year age-bin means among draws within 0.5 years of the reference time. They are descriptive, not covariate-adjusted predictions.",
  "Each curve is limited to the sex-specific 5th to 95th percentiles of observed age. Female and male curves for the same cell share the same y-axis limits.",
  "Each selected model is the lowest BIC among converged, full-rank, nonsingular models in a bounded 156-candidate search. The complete audit retains singular and nonconverged fits.",
  "Random_Structure_Comparison profiles each random-effects family over all 12 fixed-effect specifications. Delta BIC is defined within sex and cell only; its axis is log(1 + delta BIC).",
  "Selected_Model_Diagnostics.pdf has eight pages, one per group; residual diagnostics use the exact selected ML model.",
  "The adjacent-residual correlation in selected_model_diagnostics.csv is descriptive: successive measurements have irregular time gaps, and residuals are conditional on estimated random effects.",
  "Separate Gaussian models for four shares do not enforce a total of 100%. fitted_share_sum_check.csv reports the discrepancy explicitly; no post-hoc renormalization is performed.",
  "The script writes selected_model_curves.csv, figure_guide.csv, descriptive bins, boundary and diagnostic checks, random-structure comparisons, and a composition check.",
  "", "EXACT SELECTED MODEL CALLS", unlist(lapply(seq_len(nrow(selected)), function(i) {
    s <- selected[i, ]; c(paste(s$sex, cell_names[s$cell], s$model_id, sep = " | "), s$exact_lmer_call)
  })), "", capture.output(sessionInfo())
), file.path(OUT, "Figure_Methods_and_Exact_Formulas.txt"))
cat("Created", length(objects), "individual curve graphs, one eight-panel overview, random-structure comparison, diagnostics, and CSV audit in", OUT, "\n")
