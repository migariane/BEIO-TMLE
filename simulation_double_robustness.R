# ============================================================================
#  Monte Carlo simulation: double robustness of TMLE
#
#  Demonstrates that TMLE is consistent (zero bias) whenever EITHER the outcome
#  model Q or the propensity model g is correctly specified, and is biased only
#  when BOTH are misspecified. This is the numerical counterpart of the
#  vanishing perturbation-interaction (second-order) term derived in the paper.
#
#  Manual TMLE (continuous outcome, logistic fluctuation with [0,1] rescaling).
# ============================================================================
set.seed(20261219)

n       <- 1000   # sample size per replicate
B       <- 500    # number of Monte Carlo replicates
true_ATE <- 2     # Y = 1 + 2 A + W1 + W2 + e  ->  true ATE = 2

# ---------------------------------------------------------------------------
# Data-generating process (DGP)
#   W1, W2 ~ N(0,1)
#   A ~ Bernoulli( logit = -0.5 + 0.8 W1 + 0.8 W2 )
#   Y ~ N( 1 + 2 A + W1 + W2 , 1 )
# ---------------------------------------------------------------------------
gen_data <- function(n) {
  W1 <- rnorm(n)
  W2 <- rnorm(n)
  A  <- rbinom(n, 1, plogis(-0.5 + 0.8*W1 + 0.8*W2))
  Y  <- 1 + 2*A + W1 + W2 + rnorm(n)
  data.frame(W1 = W1, W2 = W2, A = A, Y = Y)
}

# ---------------------------------------------------------------------------
# Manual TMLE for the ATE (continuous outcome).
#   Q_correct / g_correct: whether the corresponding nuisance model uses the
#   full confounder set (W1, W2) or the misspecified one (W1 only).
# ---------------------------------------------------------------------------
manual_tmle <- function(d, Q_correct, g_correct) {
  W <- d[, c("W1", "W2")]
  WQ <- if (Q_correct) W else d[, "W1", drop = FALSE]
  Wg <- if (g_correct) W else d[, "W1", drop = FALSE]

  # 1) Outcome model Q(A,W) = E[Y | A, W]
  Qdat <- data.frame(Y = d$Y, A = d$A, WQ)
  Qmod <- glm(Y ~ ., data = Qdat)
  Q1 <- predict(Qmod, newdata = data.frame(A = 1, WQ), type = "response")
  Q0 <- predict(Qmod, newdata = data.frame(A = 0, WQ), type = "response")
  QA <- ifelse(d$A == 1, Q1, Q0)

  # 2) Propensity model g(W) = P(A=1 | W)
  gdat <- data.frame(A = d$A, Wg)
  gmod <- glm(A ~ ., data = gdat, family = binomial())
  g <- predict(gmod, type = "response")
  g <- pmin(pmax(g, 0.025), 0.975)

  # 3) Clever covariate and logistic fluctuation (Y rescaled to [0,1])
  H  <- d$A/g - (1 - d$A)/(1 - g)
  lo <- min(d$Y); hi <- max(d$Y)
  Ys <- (d$Y - lo) / (hi - lo)
  QAs <- (QA - lo) / (hi - lo)
  QAs <- pmin(pmax(QAs, 1e-5), 1 - 1e-5)
  eps_fit <- glm(Ys ~ -1 + H + offset(qlogis(QAs)), family = binomial())
  eps <- coef(eps_fit)["H"]

  # 4) Updated Q* and plug-in ATE
  Q1s <- pmin(pmax((Q1 - lo)/(hi - lo), 1e-5), 1 - 1e-5)
  Q0s <- pmin(pmax((Q0 - lo)/(hi - lo), 1e-5), 1 - 1e-5)
  Q1s_upd <- plogis(qlogis(Q1s) + eps * (1/g))
  Q0s_upd <- plogis(qlogis(Q0s) - eps * (1/(1 - g)))
  Q1f <- Q1s_upd * (hi - lo) + lo
  Q0f <- Q0s_upd * (hi - lo) + lo

  # 5) Influence-curve-based standard error (for coverage)
  D <- (d$A/g - (1 - d$A)/(1 - g)) * (d$Y - QA) + Q1f - Q0f - mean(Q1f - Q0f)
  se <- sqrt(var(D) / nrow(d))

  c(ATE = mean(Q1f - Q0f), SE = se)
}

# ---------------------------------------------------------------------------
# Run the simulation over 4 scenarios
# ---------------------------------------------------------------------------
scen <- data.frame(
  name = c("Q correct, g correct",
           "Q correct, g misspecified",
           "Q misspecified, g correct",
           "Q misspecified, g misspecified"),
  Q = c(TRUE, TRUE, FALSE, FALSE),
  g = c(TRUE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

res <- vector("list", nrow(scen))
for (s in seq_len(nrow(scen))) {
  est <- matrix(NA, nrow = B, ncol = 2, dimnames = list(NULL, c("ATE", "SE")))
  for (b in seq_len(B)) {
    d <- gen_data(n)
    est[b, ] <- manual_tmle(d, scen$Q[s], scen$g[s])
  }
  res[[s]] <- est
}

# ---------------------------------------------------------------------------
# Summarise: bias, Monte Carlo SD, mean SE, and 95% coverage
# ---------------------------------------------------------------------------
summ <- do.call(rbind, lapply(seq_len(nrow(scen)), function(s) {
  e <- res[[s]]
  ate <- e[, "ATE"]
  se  <- e[, "SE"]
  data.frame(
    scenario        = scen$name[s],
    mean_ATE        = round(mean(ate), 4),
    bias            = round(mean(ate) - true_ATE, 4),
    MC_SD           = round(sd(ate), 4),
    MC_SE           = round(sd(ate) / sqrt(B), 4),
    mean_SE         = round(mean(se), 4),
    coverage_95     = round(mean((ate - 1.96*se < true_ATE) & (ate + 1.96*se > true_ATE)), 4)
  )
}))

cat("True ATE =", true_ATE, "\n\n")
print(summ, row.names = FALSE)

# Save table
write.csv(summ, file = "simulation_results.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# Figure: point estimate (mean +/- MC SE) by scenario
# ---------------------------------------------------------------------------
pdf("simulation_double_robustness.pdf", width = 7, height = 4.5)
par(mar = c(6, 4, 2, 1))
x <- seq_len(nrow(summ))
plot(x, summ$mean_ATE, pch = 19, cex = 1.2, ylim = range(c(summ$mean_ATE - summ$MC_SE, summ$mean_ATE + summ$MC_SE, true_ATE)),
     xaxt = "n", xlab = "", ylab = "Estimated ATE",
     main = "Double robustness of TMLE (Monte Carlo)")
arrows(x, summ$mean_ATE - summ$MC_SE, x, summ$mean_ATE + summ$MC_SE, angle = 90, code = 3, length = 0.06)
abline(h = true_ATE, lty = 2, col = "grey40")
text(x, summ$mean_ATE + summ$MC_SE + 0.02, labels = paste0("bias = ", summ$bias), cex = 0.8)
axis(1, at = x, labels = summ$scenario, las = 2, cex.axis = 0.75)
dev.off()

cat("\nSaved: simulation_results.csv and simulation_double_robustness.pdf\n")
