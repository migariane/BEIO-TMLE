# TMLE: risk ratio and odds ratio for a BINARY outcome (NHEFS).
# Y = 1 if weight gain 1971-1982 was 10 kg or more. Same covariates, seed and
# libraries as tmle_analysis.R. No rescaling of the outcome is involved.
suppressMessages({ library(tmle); library(SuperLearner); library(causaldata) })
set.seed(20261219)
d <- causaldata::nhefs_complete
W <- c("sex","race","age","school","smokeintensity",
       "smokeyrs","exercise","active","wt71")
Y <- as.integer(d$wt82_71 >= 10); A <- d$qsmk; n <- length(Y)
sl <- c("SL.mean","SL.glm","SL.glmnet","SL.ranger")
cat("Crude risks:", mean(Y[A == 1]), mean(Y[A == 0]),
    "ratio", mean(Y[A == 1]) / mean(Y[A == 0]), "\n")
fit <- tmle(Y = Y, A = A, W = d[, W], Q.SL.library = sl, g.SL.library = sl,
            gbound = 0.025, family = "binomial")
# Influence functions by hand
g1 <- fit$g$g1W; Q0 <- fit$Qstar[, 1]; Q1 <- fit$Qstar[, 2]
p1 <- mean(Q1); p0 <- mean(Q0)
D1 <- A / g1 * (Y - Q1) + Q1 - p1
D0 <- (1 - A) / (1 - g1) * (Y - Q0) + Q0 - p0
cat("n =", n, " psi1 =", p1, " psi0 =", p0, "\n")
cat("mean D1, D0 (should be 0):", mean(D1), mean(D0), "\n")
out <- function(est, D, log = TRUE) {
  se <- sqrt(var(D) / n); z <- qnorm(0.975)
  if (log) c(est = exp(est), theta = est, se = se, lo = exp(est - z * se), hi = exp(est + z * se))
  else c(est = est, theta = est, se = se, lo = est - z * se, hi = est + z * se)
}
res <- rbind(
  RD = out(p1 - p0, D1 - D0, log = FALSE),
  RR = out(log(p1 / p0), D1 / p1 - D0 / p0),
  OR = out(qlogis(p1) - qlogis(p0), D1 / (p1 * (1 - p1)) - D0 / (p0 * (1 - p0))))
print(round(res, 4))
cat("\n--- tmle package ---\n")
for (m in c("ATE", "RR", "OR"))
  cat(m, round(fit$estimates[[m]]$psi, 4), round(fit$estimates[[m]]$CI, 4), "\n")
# E-value for the RR: point estimate and CI limit closest to the null
evalue <- function(rr) rr + sqrt(rr * (rr - 1))
cat("\nE-value RR:", round(evalue(res["RR", "est"]), 2),
    " CI limit:", round(evalue(res["RR", "lo"]), 2), "\n")
dir.create("output", showWarnings = FALSE)
write.csv(round(res, 5), file.path("output", "results_RR_OR_binary.csv"))
