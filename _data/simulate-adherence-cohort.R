# Longitudinal DGP for the adherence-forgiveness simulation (K = 3 blocks).
# Causal structure:  W0 -> A0;  W0, L_{t-1}, PDC_{t-1} -> L_t;  A0, W0, L_{t-1} -> PDC_t;  A0, W0, L_t, PDC_t -> Y_t,
# with feedback  PDC_{t-1} -> L_t -> PDC_{t+1}  (time-varying confounding).
# Parameters and equations follow the source study's data-generating code at its defaults.
simulate_adherence_data <- function(n = 2000, K = 3, seed = 123, kappaW = 1.0) {
  set.seed(seed)

  # --- Parameters (source study defaults) ------------------------------------
  # Adherence (PDC) on the logit scale
  alpha0 <- 1.30    # intercept; plogis(1.30) is about 0.79
  alphaA <- -0.35   # Drug A shifts adherence slightly lower
  alphaW <- -0.20   # worse baseline severity -> lower adherence
  alphaL <- -0.30   # worse interim health -> lower next-block adherence
  sigma_u <- 0.30   # between-person adherence-trait SD
  sigma_e <- 0.65   # within-person per-block noise SD (i.i.d.; source study default rho = 0)

  # Time-varying health confounder L_t
  beta0   <- 0.00
  betaW   <- 0.30   # baseline severity -> worse health
  betaLag <- 0.35   # health persistence
  betaP   <- 0.80   # prior non-adherence -> worse health (the feedback arrow)
  sigma_L <- 0.50

  # Virologic-failure hazard (logit)
  gamma0  <- -3.80  # low baseline hazard
  gammaL  <- 0.50   # sicker -> higher failure hazard
  gammaW  <- 0.30   # baseline severity -> higher hazard
  gammaP  <- 2.50   # poor adherence -> higher hazard
  gammaA  <- 0.00   # no main drug effect (drugs equal at perfect adherence)
  gammaAP <- -1.20  # Drug A x poor-adherence: protective => Drug A is MORE FORGIVING

  cut_low  <- 0.60; cut_high <- 0.80   # adherence-band cutpoints (low/mid/high)

  # --- Baseline --------------------------------------------------------------
  W0  <- rnorm(n)                              # baseline severity
  # Confounding by indication: sicker patients channeled to Drug A.
  # kappaW = 0 reproduces a randomized trial (A0 ~ Bernoulli(0.5)).
  A0  <- rbinom(n, 1, plogis(kappaW * W0))     # 1 = Drug A, 0 = Drug B
  u_i <- rnorm(n, 0, sigma_u)                  # persistent adherence trait (unmeasured)

  # --- Storage (rows = patients, cols = blocks) ------------------------------
  L   <- PDC <- matrix(NA_real_, n, K)
  Y   <- matrix(0L, n, K)
  failed <- rep(FALSE, n)                      # absorbing failure flag

  for (t in 1:K) {
    # Time-varying health L_t
    if (t == 1) {
      L[, t] <- beta0 + betaW * W0 + rnorm(n, 0, sigma_L)
    } else {
      L[, t] <- beta0 + betaW * W0 +
                betaLag * L[, t - 1] +
                betaP   * (1 - PDC[, t - 1]) +     # prior non-adherence worsens health
                rnorm(n, 0, sigma_L)
    }

    # Adherence PDC_t in (0, 1)
    eta <- alpha0 + alphaA * A0 + alphaW * W0 + u_i + rnorm(n, 0, sigma_e)
    if (t > 1) eta <- eta + alphaL * L[, t - 1]    # interim health feeds back into adherence
    PDC[, t] <- plogis(eta)

    # Virologic failure (absorbing): poor adherence raises hazard, less so on Drug A
    at_risk <- !failed
    lp <- gamma0 +
          gammaL  * L[at_risk, t] +
          gammaW  * W0[at_risk] +
          gammaP  * (1 - PDC[at_risk, t]) +
          gammaA  * A0[at_risk] +
          gammaAP * A0[at_risk] * (1 - PDC[at_risk, t])
    new_fail <- rbinom(sum(at_risk), 1, plogis(lp)) == 1L
    idx <- which(at_risk)
    Y[idx[new_fail], t] <- 1L
    failed[idx[new_fail]] <- TRUE
    if (t > 1) Y[Y[, t - 1] == 1L, t] <- 1L        # carry failure forward (absorbing)
  }

  # --- Assemble wide data frame ---------------------------------------------
  dat <- data.frame(id = 1:n, W0 = W0, A0 = A0)
  for (t in 1:K) {
    dat[[paste0("L_",   t)]] <- L[, t]
    dat[[paste0("PDC_", t)]] <- PDC[, t]
    dat[[paste0("Y_",   t)]] <- Y[, t]
    dat[[paste0("PDC_cat_", t)]] <- cut(PDC[, t],
                                        breaks = c(-Inf, cut_low, cut_high, Inf),
                                        labels = c("low", "mid", "high"))
  }
  dat$Y_final <- as.integer(rowSums(Y) > 0)        # failed by end of follow-up
  attr(dat, "K") <- K
  dat
}

dat <- simulate_adherence_data(n = 2000, K = 3, seed = 123, kappaW = 1.0)
