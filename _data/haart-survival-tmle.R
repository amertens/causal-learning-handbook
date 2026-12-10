library(survtmle)
set.seed(2027)   # cross-validated Super Learner nuisance fits; seed for reproducibility

# survtmle counts time in intervals 1, 2, 3, ... Here they are the six-month
# intervals of the cohort, so the end of interval 10 is day 1825 (five years).
fit_tmle <- survtmle(
  ftime      = haart_surv$interval,
  ftype      = haart_surv$died,       # 1 = death, 0 = censored
  trt        = haart_surv$A,
  adjustVars = as.data.frame(haart_surv[, c("age", "sex", "cd4_sqrt_bl")]),
  t0         = 10,
  SL.ftime   = c("SL.glm", "SL.mean"),
  SL.ctime   = c("SL.glm", "SL.mean"),
  SL.trt     = c("SL.glm", "SL.mean"),
  method     = "hazard"
)

# Extract marginal risks and risk difference
risk_A0 <- fit_tmle$est[1]
risk_A1 <- fit_tmle$est[2]
RD <- risk_A1 - risk_A0

cat(sprintf("Risk under A=0 (no HAART at seroconversion): %.4f\n", risk_A0))
cat(sprintf("Risk under A=1 (HAART at seroconversion):    %.4f\n", risk_A1))
cat(sprintf("Risk difference (A=1 - A=0): %.4f\n", RD))
cat(sprintf("Risk ratio: %.3f\n", risk_A1 / risk_A0))
