# The simulated HIV cohort that runs through the book
# ----------------------------------------------------
# Source this file in any chapter that needs the cohort:
#   source("_data/simulate-haart-cohort.R")
#
# The cohort follows the design of the `haartdat` cohort in the ipw package
# (van der Wal and Geskus, 2011): people living with HIV followed from
# seroconversion, with CD4 counts, the start of HAART, death, and dropout
# (loss to follow-up). Here each patient is followed for up to five years,
# with a visit every six months (visits 0 to 9). At each visit the CD4 count
# is measured and then the decision to start HAART is made. HAART is never
# stopped once started. Death and dropout can happen in the six months after
# a visit. Mortality is set higher than in real cohorts, so that the
# estimators have enough deaths to work with.
#
# The data come from a known model, so the true value of an estimand can be
# computed with true_risk() at the end of this file.
#
# Two versions of the cohort are built, with 2,000 patients each.
#
# haart_baseline: one row per patient, used in Part II. HAART is decided once,
# at seroconversion, and nobody drops out.
#   patient            patient identifier
#   age                age in years at seroconversion
#   sex                1 = female, 0 = male
#   cd4_baseline       CD4 count (cells/uL) at seroconversion
#   cd4_sqrt_baseline  square root of cd4_baseline
#   haart              1 = started HAART at seroconversion, 0 = never started
#   died               1 = died within five years (by day 1825)
#   fup_days           days from seroconversion to death, or 1825
#
# haart_long: one row per patient per visit, used in Part III. HAART can start
# at any visit, and patients can drop out.
#   patient, age, sex  as above
#   visit              0 to 9; visit k is 6k months after seroconversion
#   cd4                CD4 count (cells/uL) measured at the visit
#   haart              1 = on HAART from this visit on
#   dropout            1 = lost to follow-up in the six months after the visit
#   died               1 = died in the six months after the visit (0 if dropout)

n_visits <- 10           # visits 0 to 9
days_per_visit <- 182.5  # the tenth interval ends at day 1825

# Age, sex, and CD4 count at seroconversion
draw_baseline <- function(n) {
  data.frame(
    age = pmin(70, pmax(18, round(rnorm(n, 34, 8)))),
    sex = rbinom(n, 1, 0.2),
    cd4 = pmax(5, rnorm(n, 22.5, 4))^2
  )
}

# CD4 count at the next visit. On the square-root scale it falls by about 1.1
# every six months without HAART (faster at older ages) and rises by 1.5 on HAART.
next_cd4 <- function(cd4, haart, age) {
  step <- haart * 1.5 + (1 - haart) * (-1.1 - 0.02 * (age - 34))
  pmin(1600, pmax(5, (sqrt(cd4) + step + rnorm(length(cd4), 0, 1.2))^2))
}

# Probability of death in the six months after a visit. It rises steeply as
# CD4 falls below 350 and with age, and it is lower on HAART.
p_death <- function(cd4, haart, age, sex) {
  plogis(-5.4 + 0.012 * pmax(0, 350 - cd4) + 0.05 * (age - 34) -
           0.2 * sex - 0.8 * haart)
}

# Probability of starting HAART at seroconversion (haart_baseline)
p_haart_baseline <- function(cd4, age, sex) {
  plogis(-1.6 + 1.6 * (cd4 < 450) + 1.4 * (cd4 < 300) + 0.04 * (age - 34) -
           0.3 * sex)
}

# Probability of starting HAART at a visit, among patients not yet on it (haart_long)
p_haart_visit <- function(cd4, age) {
  plogis(-3.3 + 2.2 * (cd4 < 350) + 0.5 * (cd4 < 200) + 0.02 * (age - 34))
}

# Probability of dropout in the six months after a visit (haart_long)
p_dropout <- function(cd4, haart) {
  plogis(-3.8 + 0.6 * (cd4 < 200) - 0.3 * haart)
}

# Simulate the cohort visit by visit, one row per patient per visit
simulate_cohort <- function(n, version = c("baseline", "time-varying")) {
  version <- match.arg(version)
  w <- draw_baseline(n)
  cd4 <- w$cd4
  haart <- if (version == "baseline") {
    rbinom(n, 1, p_haart_baseline(cd4, w$age, w$sex))
  } else {
    rep(0, n)
  }
  in_follow_up <- rep(TRUE, n)
  visits <- vector("list", n_visits)
  for (k in seq_len(n_visits) - 1) {
    if (version == "time-varying") {
      haart <- pmax(haart, rbinom(n, 1, p_haart_visit(cd4, w$age)))
      dropout <- rbinom(n, 1, p_dropout(cd4, haart))
    } else {
      dropout <- rep(0, n)
    }
    died <- rbinom(n, 1, p_death(cd4, haart, w$age, w$sex)) * (1 - dropout)
    visits[[k + 1]] <- data.frame(
      patient = seq_len(n), visit = k, age = w$age, sex = w$sex,
      cd4 = round(cd4), haart = haart, dropout = dropout, died = died
    )[in_follow_up, ]
    in_follow_up <- in_follow_up & dropout == 0 & died == 0
    cd4 <- next_cd4(cd4, haart, w$age)
  }
  long <- do.call(rbind, visits)
  long <- long[order(long$patient, long$visit), ]
  rownames(long) <- NULL
  long
}

# Part II version: collapse to one row per patient
set.seed(2026)
cohort_rows <- simulate_cohort(2000, "baseline")
first_row <- cohort_rows[cohort_rows$visit == 0, ]
last_row <- cohort_rows[!duplicated(cohort_rows$patient, fromLast = TRUE), ]
haart_baseline <- data.frame(
  patient = first_row$patient,
  age = first_row$age,
  sex = first_row$sex,
  cd4_baseline = first_row$cd4,
  cd4_sqrt_baseline = sqrt(first_row$cd4),
  haart = first_row$haart,
  died = last_row$died,
  fup_days = ifelse(last_row$died == 1,
                    round((last_row$visit + runif(nrow(last_row))) * days_per_visit),
                    n_visits * days_per_visit)
)

# Part III version
set.seed(2027)
haart_long <- simulate_cohort(2000, "time-varying")
rm(cohort_rows, first_row, last_row)

# Treatment strategies: each takes the current CD4 count and HAART status and
# returns HAART (1) or no HAART (0) for the next six months
always_haart <- function(cd4, haart) rep(1, length(cd4))
never_haart <- function(cd4, haart) rep(0, length(cd4))
haart_below <- function(threshold) {
  # start at the first visit with CD4 below the threshold, then continue
  function(cd4, haart) as.numeric(haart == 1 | cd4 < threshold)
}

# True risk of death within five years under a strategy, averaged over a
# population of a million patients simulated from the model above. With
# among_treated = TRUE the average is over the patients who would start HAART
# at seroconversion in haart_baseline, which gives the effect in the treated.
true_risk <- function(strategy, among_treated = FALSE, N = 1e6) {
  set.seed(1)  # the same population for every strategy
  w <- draw_baseline(N)
  treated <- rbinom(N, 1, p_haart_baseline(w$cd4, w$age, w$sex)) == 1
  cd4 <- w$cd4
  haart <- rep(0, N)
  survival <- rep(1, N)
  for (k in seq_len(n_visits) - 1) {
    haart <- strategy(cd4, haart)
    survival <- survival * (1 - p_death(cd4, haart, w$age, w$sex))
    cd4 <- next_cd4(cd4, haart, w$age)
  }
  risk <- 1 - survival
  if (among_treated) mean(risk[treated]) else mean(risk)
}
