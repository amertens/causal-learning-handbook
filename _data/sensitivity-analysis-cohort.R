library(tidyverse)

set.seed(2026)
n_sa <- 3000

# Measured confounders
age_sa    <- rnorm(n_sa, 65, 10)
cvd_sa    <- rbinom(n_sa, 1, plogis(-1.5 + 0.03 * (age_sa - 60)))
statin_sa <- rbinom(n_sa, 1, 0.4)

# Unmeasured confounder (frailty) - simulated but "unobserved"
frailty_sa <- rnorm(n_sa, 0, 1)

# Treatment model (affected by both measured and unmeasured confounders)
A_sa <- rbinom(n_sa, 1, plogis(-0.5 + 0.02 * (age_sa - 60) + 0.5 * cvd_sa +
                                 0.3 * statin_sa + 0.4 * frailty_sa))

# Outcome model (also affected by unmeasured confounder)
Y_sa <- rbinom(n_sa, 1, plogis(-2.5 + 0.3 * A_sa + 0.04 * (age_sa - 60) +
                                 0.6 * cvd_sa + 0.2 * statin_sa +
                                 0.5 * frailty_sa))

dat_sa <- tibble(age = age_sa, cvd = cvd_sa, statin = statin_sa,
                 frailty = frailty_sa, A = A_sa, Y = Y_sa)

# Analysis ignoring frailty (what the analyst would actually do)
ps_sa  <- glm(A ~ age + cvd + statin, family = binomial, data = dat_sa)
out_sa <- glm(Y ~ A + age + cvd + statin, family = binomial, data = dat_sa)

dat1_sa <- dat_sa %>% mutate(A = 1)
dat0_sa <- dat_sa %>% mutate(A = 0)
p1_sa <- predict(out_sa, newdata = dat1_sa, type = "response")
p0_sa <- predict(out_sa, newdata = dat0_sa, type = "response")
naive_ate_sa <- mean(p1_sa - p0_sa)

cat("Estimated ATE (ignoring frailty):", round(naive_ate_sa, 4), "\n")
