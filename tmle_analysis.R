# ============================================================================
#  Reproducible analysis: TMLE + Super Learner for the average treatment effect
#  (ATE), risk ratio (RR) and odds ratio (OR) of smoking cessation (qsmk) on
#  weight change (wt82_71), NHEFS.
#
#  Replication code for the article:
#  "The mathematics behind targeted maximum likelihood estimation for
#   epidemiological research: double robustness, Super Learner and relative
#   effect measures with R and Stata".
#  Miguel Angel Luque-Fernandez.
#
#  Data: causaldata::nhefs_complete (NHANES I Epidemiologic Follow-up Study).
#  Public and free (causaldata package, CRAN).
#
#  Target parameters: ATE = E[Y(1) - Y(0)] (kg); RR and OR on the outcome
#  rescaled to [0,1] (as eltmle does).
#  Identifying assumptions: consistency, positivity, conditional
#  exchangeability (no unmeasured confounding), no interference.
#
#  Estimator: TMLE with Super Learner for the outcome (Q) and propensity (g)
#  models; doubly robust and locally efficient.
# ============================================================================

suppressMessages({
  library(tmle)
  library(SuperLearner)
  library(causaldata)
})

set.seed(20261219)               # fixed seed -> reproducibility

# ---------------------------------------------------------------------------
# 1. Data and variables
# ---------------------------------------------------------------------------
d <- causaldata::nhefs_complete

# A: qsmk     (1 = quit smoking, 0 = kept smoking)
# Y: wt82_71  (weight change 1971-1982, in kg)
# W: baseline confounders (measured before treatment)
Wvars <- c("sex", "race", "age", "school",
           "smokeintensity", "smokeyrs", "exercise", "active", "wt71")

n <- nrow(d)
cat("N =", n, "\n")
cat("Exposure qsmk (1 = quit smoking):\n")
print(table(Exposure = d$qsmk))

# Descriptive statistics of the outcome, overall and by exposure group
cat("\nOutcome wt82_71 (kg) overall: mean =", round(mean(d$wt82_71), 3),
    " SD =", round(sd(d$wt82_71), 3), "\n")
cat("\nWeight change by exposure group:\n")
print(tapply(d$wt82_71, d$qsmk,
             function(x) c(n = length(x), mean = mean(x), sd = sd(x))))

crude <- mean(d$wt82_71[d$qsmk == 1]) - mean(d$wt82_71[d$qsmk == 0])
cat("\nCrude (unadjusted) difference:", round(crude, 3), "kg\n")

# ---------------------------------------------------------------------------
# 2. Super Learner: ensemble of candidate algorithms
# ---------------------------------------------------------------------------
# SL.mean     -> overall mean (null/intercept model): ALWAYS include it, as it
#                keeps the ensemble well-defined when the CV risk is identical
#                across the other candidates.
# SL.glm      -> linear/logistic regression (parametric model).
# SL.glmnet   -> penalised regression (lasso/ridge, elastic net).
# SL.ranger   -> random forest (flexible machine learning).
sl_lib <- c("SL.mean", "SL.glm", "SL.glmnet", "SL.ranger")

# ---------------------------------------------------------------------------
# 3. TMLE estimation (Q and g fitted with Super Learner)
# ---------------------------------------------------------------------------
fit <- tmle(Y        = d$wt82_71,          # continuous outcome
            A        = d$qsmk,             # binary exposure
            W        = d[, Wvars, drop = FALSE],
            Q.SL.library = sl_lib,         # outcome model Q
            g.SL.library = sl_lib,         # propensity model g
            gbound   = 0.025)              # truncates g to [0.025, 0.975]

# ---------------------------------------------------------------------------
# 4. Results
# ---------------------------------------------------------------------------
psi <- fit$estimates$ATE$psi              # ATE (mean difference)
se  <- sqrt(fit$estimates$ATE$var.psi)    # standard error (influence function)
ci  <- fit$estimates$ATE$CI               # 95% CI

cat("\n================= TMLE RESULTS =================\n")
cat("ATE (psi)      =", round(psi, 3), "kg\n")
cat("Standard error =", round(se, 3), "kg\n")
cat("95% CI         = [", round(ci[1], 3), ",", round(ci[2], 3), "] kg\n")

# ---------------------------------------------------------------------------
# 5. Positivity check (distribution of the estimated propensity score)
# ---------------------------------------------------------------------------
g <- fit$g$g1W
cat("\nPropensity P(A=1|W): min =", round(min(g), 4),
    " max =", round(max(g), 4), " mean =", round(mean(g), 4), "\n")
cat("Fraction with g < 0.025 (after truncation):", round(mean(g < 0.025), 4), "\n")
cat("(extreme values of g produce huge weights and unstable variance)\n")

# ---------------------------------------------------------------------------
# 6. Super Learner ensemble weights (justification of Super Learner)
# ---------------------------------------------------------------------------
cat("\nSuper Learner weights for the outcome model (Q):\n")
print(round(fit$Qinit$coef, 4))
cat("\nSuper Learner weights for the propensity model (g):\n")
print(round(fit$g$coef, 4))

# ---------------------------------------------------------------------------
# 7. Sensitivity analysis: E-value (unmeasured confounding)
# ---------------------------------------------------------------------------
# Approximation for a continuous outcome: d = ATE / SD(outcome);
# RR ~ exp(0.91 * d)  (Chinn 2000; Mathur & VanderWeele; Linden et al. 2020)
# E-value = RR + sqrt(RR * (RR - 1))   (VanderWeele & Ding 2017)
evalue <- function(rr) rr + sqrt(rr * (rr - 1))

sd_y   <- sd(d$wt82_71)
d_pt   <- psi / sd_y
rr_pt  <- exp(0.91 * d_pt)
e_pt   <- evalue(rr_pt)

d_ci   <- ci[1] / sd_y          # CI bound closest to the null
rr_ci  <- exp(0.91 * d_ci)
e_ci   <- evalue(rr_ci)

cat("\n================= SENSITIVITY ANALYSIS =================\n")
cat("Cohen d (standardised) =", round(d_pt, 3), "\n")
cat("E-value (point estimate):", round(e_pt, 2), "\n")
cat("E-value (CI bound closest to null):", round(e_ci, 2), "\n")
cat("Interpretation: an unmeasured confounder would need to be associated with\n")
cat("both the exposure and the outcome by a risk ratio of ~", round(e_pt, 2),
    "\n(each, conditional on the measured covariates) to fully explain away the effect.\n")

# ---------------------------------------------------------------------------
# 8. Relative measures: seed reset and outcome rescaled to [0,1]
# ---------------------------------------------------------------------------
# Y^s = (Y - a) / (b - a). The seed is reset so this block gives the same
# results when run on its own.
set.seed(20261219)

a <- min(d$wt82_71); b <- max(d$wt82_71)
Ys <- (d$wt82_71 - a) / (b - a)
cat("\nOutcome range [", a, ",", b, "]\n")

# ---------------------------------------------------------------------------
# 9. TMLE fit on the scaled outcome and package-native RR and OR
# ---------------------------------------------------------------------------
fit_s <- tmle(Y = Ys, A = d$qsmk, W = d[, Wvars, drop = FALSE],
              Q.SL.library = sl_lib, g.SL.library = sl_lib,
              gbound = 0.025, family = "gaussian")   # same fit as the ATE
cat("\n--- tmle package (scaled outcome), ATE in kg ---\n")
print(fit_s$estimates$ATE$psi * (b - a))

# Package-native RR/OR need a [0,1] outcome declared as binomial
fit_b <- tmle(Y = Ys, A = d$qsmk, W = d[, Wvars, drop = FALSE],
              Q.SL.library = sl_lib, g.SL.library = sl_lib,
              gbound = 0.025, family = "binomial")
cat("\n--- tmle package, family = binomial ---\n")
for (m in c("RR", "OR")) {
  e <- fit_b$estimates[[m]]
  cat(m, ":", round(e$psi, 4), " CI", round(e$CI, 4),
      " SE(log) =", round(sqrt(e$var.log.psi), 5), "\n")
}

# ---------------------------------------------------------------------------
# 10. Efficient influence function by hand: potential-outcome means
# ---------------------------------------------------------------------------
A  <- d$qsmk
g1 <- fit_s$g$g1W
Q  <- fit_s$Qstar                     # columns: Q(0,W), Q(1,W) (targeted)
Q0 <- Q[, 1]; Q1 <- Q[, 2]
Qa <- ifelse(A == 1, Q1, Q0)
D1 <- A / g1 * (Ys - Qa) + Q1 - mean(Q1)
D0 <- (1 - A) / (1 - g1) * (Ys - Qa) + Q0 - mean(Q0)
p1 <- mean(Q1); p0 <- mean(Q0)

# ---------------------------------------------------------------------------
# 11. RR and OR: influence functions on the log scale and 95% CI
# ---------------------------------------------------------------------------
# Step 1-2: estimates and log-scale point estimates
RR <- p1 / p0; OR <- (p1 / (1 - p1)) / (p0 / (1 - p0))
# Step 3: influence function on the log scale (delta method)
Dlrr <- D1 / p1 - D0 / p0
Dlor <- D1 / (p1 * (1 - p1)) - D0 / (p0 * (1 - p0))
# Step 4: SE on the log scale
se_lrr <- sqrt(var(Dlrr) / n); se_lor <- sqrt(var(Dlor) / n)
# Steps 5-6: CI on the log scale, then back-transform
ci_log <- function(est, se) exp(log(est) + c(-1, 1) * qnorm(0.975) * se)
res_rel <- rbind(
  RR = c(est = RR, log_est = log(RR), se_log = se_lrr, ci_log(RR, se_lrr)),
  OR = c(est = OR, log_est = log(OR), se_log = se_lor, ci_log(OR, se_lor)))
colnames(res_rel)[4:5] <- c("lo", "hi")
cat("\n--- manual EIF / delta method ---\n")
cat("psi1 =", p1, " psi0 =", p0, " ATE(scaled) =", p1 - p0,
    " ATE(kg) =", (p1 - p0) * (b - a), "\n")
print(round(res_rel, 4))

# ---------------------------------------------------------------------------
# 12. Save results and environment
# ---------------------------------------------------------------------------
outdir <- "output"
if (!dir.exists(outdir)) dir.create(outdir)

res <- data.frame(
  parameter      = "ATE (qsmk on wt82_71)",
  N              = n,
  n_exposed      = sum(d$qsmk == 1),
  n_unexposed    = sum(d$qsmk == 0),
  crude_kg       = round(crude, 4),
  ATE_kg         = round(psi, 4),
  SE_kg          = round(se, 4),
  CI_lower       = round(ci[1], 4),
  CI_upper       = round(ci[2], 4),
  g_min          = round(min(g), 4),
  g_max          = round(max(g), 4),
  cohen_d        = round(d_pt, 4),
  Evalue_point   = round(e_pt, 4),
  Evalue_CI      = round(e_ci, 4)
)
write.csv(res, file = file.path(outdir, "results_TMLE.csv"), row.names = FALSE)

sink(file = file.path(outdir, "results_TMLE.txt"))
cat("TMLE + Super Learner: ATE of quitting smoking on weight change (NHEFS)\n")
cat("===========================================================================\n")
cat("N =", n, "\n")
cat("ATE =", round(psi, 3), "kg; SE =", round(se, 3),
    "; 95% CI = [", round(ci[1], 3), ",", round(ci[2], 3), "] kg\n")
cat("Crude difference =", round(crude, 3), "kg\n")
cat("Propensity g: min =", round(min(g), 4), " max =", round(max(g), 4), "\n")
cat("Weights Q:", paste(names(fit$Qinit$coef), round(fit$Qinit$coef, 4),
                      sep = "=", collapse = "  "), "\n")
cat("Weights g:", paste(names(fit$g$coef), round(fit$g$coef, 4),
                      sep = "=", collapse = "  "), "\n")
cat("E-value (point) =", round(e_pt, 2), "; E-value (CI) =", round(e_ci, 2), "\n")
sink()

write.csv(data.frame(measure = rownames(res_rel), round(res_rel, 5)),
          file.path(outdir, "resultados_RR_OR.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()),
           file.path(outdir, "sessionInfo.txt"))

cat("\nResults saved in", outdir, "\n")
