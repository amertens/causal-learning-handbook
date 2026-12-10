library(dplyr)

# The book's simulated HIV cohort: haart_long has one row per patient per visit
source("_data/simulate-haart-cohort.R")

# One row per patient. Treatment A is HAART started at seroconversion (visit 0),
# whatever happened later. Time is counted in six-month intervals: a patient
# who died in the six months after visit k died in interval k + 1, a patient
# lost to follow-up after visit k was last known alive at the end of interval
# k, and survivors are censored at the end of interval 10 (day 1825).
haart_surv <- haart_long |>
  group_by(patient) |>
  summarise(
    age = first(age),
    sex = first(sex),
    cd4_sqrt_bl = sqrt(first(cd4)),   # square root of CD4 at seroconversion
    A = first(haart),                 # 1 = HAART started at seroconversion
    died = last(died),                # 1 = died within five years
    dropout = last(dropout),          # 1 = lost to follow-up
    interval = last(visit) + 1 - last(dropout),
    .groups = "drop"
  ) |>
  mutate(
    days = interval * 182.5,          # end of the last interval, in days
    exit = case_when(died == 1 ~ "died",
                     dropout == 1 ~ "lost to follow-up",
                     TRUE ~ "alive at five years")
  ) |>
  # Patients lost in the first six months have no follow-up time to analyze
  filter(interval > 0)

cat("Patients with follow-up:", nrow(haart_surv), "\n")
table(HAART_at_seroconversion = haart_surv$A, exit = haart_surv$exit) |>
  addmargins() |>
  print()
