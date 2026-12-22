# ============================================================================
#  Reproducible analysis: TMLE + Super Learner for the average treatment effect
#  (ATE) of smoking cessation (qsmk) on weight change (wt82_71), NHEFS.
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
#  Target parameter: ATE = E[Y(1) - Y(0)] (kg). For the risk ratio and the
#  odds ratio see tmle_rr_binary_example.R.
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
# 8. The [0,1] rescaling of a bounded continuous outcome (ATE only)
# ---------------------------------------------------------------------------
# Y^s = (Y - a) / (b - a). The ATE and its SE return to kg when multiplied by
# (b - a). The seed is reset so that the fit matches section 3.
# RR and OR are estimated for a binary outcome in tmle_rr_binary_example.R.
set.seed(20261219)
a <- min(d$wt82_71); b <- max(d$wt82_71)
Ys <- (d$wt82_71 - a) / (b - a)
fit_s <- tmle(Y = Ys, A = d$qsmk, W = d[, Wvars, drop = FALSE],
              Q.SL.library = sl_lib, g.SL.library = sl_lib,
              gbound = 0.025, family = "gaussian")
psi_s <- fit_s$estimates$ATE$psi
se_s  <- sqrt(fit_s$estimates$ATE$var.psi)
cat("\nOutcome range [", a, ",", b, "]\n")
cat("Scaled ATE =", round(psi_s, 5), " SE =", round(se_s, 5), "\n")
cat("Back in kg: ATE =", round(psi_s * (b - a), 3),
    " SE =", round(se_s * (b - a), 3), "\n")

# ---------------------------------------------------------------------------
# 9. Save results and environment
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

writeLines(capture.output(sessionInfo()),
           file.path(outdir, "sessionInfo.txt"))

cat("\nResults saved in", outdir, "\n")
