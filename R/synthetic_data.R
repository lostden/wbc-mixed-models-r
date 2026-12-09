# Entirely invented observations: no private data or fitted coefficients are read.
simulate_wbc <- function(people = 400L, seed = 81821L) {
  stopifnot(people >= 40L, people %% 2L == 0L)
  set.seed(seed)
  cohort <- data.frame(id = sprintf("SIM_%05d", seq_len(people)),
                       sex = rep(c("F", "M"), each = people / 2L),
                       yob = sample(1928:1982, people, replace = TRUE))
  person_intercept <- matrix(rnorm(people * 4L, 0, .22), people, 4L)
  person_slope <- matrix(rnorm(people * 4L, 0, .055), people, 4L)
  rows <- lapply(seq_len(people), function(i) {
    visit <- sort(sample(0:95, sample(4:7, 1L)))
    year <- 2004L + visit %/% 12L
    month <- 1L + visit %% 12L
    age <- year + (month - 1) / 12 - (cohort$yob[i] + .5)
    a <- (age - 50) / 10
    male <- cohort$sex[i] == "M"
    # Arbitrary illustrative log-weights, not estimated study parameters.
    eta <- cbind(log(2.4) + .075*a + .045*male,
                 log(31) - .025*a - .035*male,
                 log(7.5) + .045*a + .055*male,
                 log(59) + .012*a)
    eta <- sweep(eta, 2, person_intercept[i, ], "+") + outer(a, person_slope[i, ])
    eta <- eta + matrix(rnorm(length(eta)), nrow(eta), 4L) %*% diag(c(.48,.16,.20,.13))
    w <- exp(eta)
    proportions <- w / rowSums(w)
    colnames(proportions) <- paste0(c("eosi","lymp","mono","neut"), "_ratio")
    data.frame(id = cohort$id[i], year = year, month = month, proportions)
  })
  measurements <- do.call(rbind, rows)
  stopifnot(all(abs(rowSums(measurements[paste0(c("eosi","lymp","mono","neut"),"_ratio")])-1)<1e-12))
  list(cohort=cohort, measurements=measurements, seed=seed)
}

prepare_synthetic <- function(sim) {
  d <- sim$measurements
  j <- match(d$id, sim$cohort$id)
  d$sex <- sim$cohort$sex[j]; d$yob <- sim$cohort$yob[j]
  d$time <- d$year + (d$month-1)/12
  d$age <- d$time - (d$yob+.5)
  d$a <- (d$age-50)/10; d$b <- (d$yob-1950)/10; d$a0 <- d$age/10
  d$id <- factor(d$id); d$yob_group <- factor(d$yob)
  for(cell in c("eosi","lymp","mono","neut")) d[[paste0(cell,"_pp")]] <- 100*d[[paste0(cell,"_ratio")]]
  d[order(d$id,d$year,d$month),]
}
