# tmle_checks.R: two supporting calculations quoted in the article
# =============================================================================
#   Part A : large-sample SE/SD ratio of TMLE when the outcome model omits W2
#            and the propensity model is correct and fitted by maximum likelihood.
#            The influence-function SE uses Var(D); the true variance is that of
#            D minus its projection on the scores of the propensity model.
#   Part B : ATE of the NHEFS example by covariate coding (factor or numeric),
#            Super Learner library (R or eltmle default) and seed.
#
# Usage: Rscript tmle_checks.R     (a few minutes; part B uses 5 cores)
# =============================================================================
suppressMessages({library(tmle); library(SuperLearner); library(causaldata)})
out_dir <- "_outputs"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Part A. Large-sample SE/SD
# ---------------------------------------------------------------------------
set.seed(20261222)
n  <- 1e6
W1 <- rnorm(n); W2 <- rnorm(n)
g  <- plogis(-0.5 + 0.8 * W1 + 0.8 * W2)
A  <- rbinom(n, 1, g)
gt <- pmin(pmax(g, 0.025), 0.975)
scores <- cbind(1, W1, W2) * (A - g)         # scores of the propensity model
se_sd  <- function(D) sqrt(var(D) / var(lm.fit(cbind(1, scores), D)$residuals))

# continuous outcome (tmle_simulation.R), one-parameter fluctuation
ratio_ate <- function(b_w2) {
  Y  <- 1 + 2 * A + W1 + b_w2 * W2 + rnorm(n)
  # bounds: average sample range at n = 1000, the size used in the simulation
  rg <- rowMeans(replicate(200, range(sample(Y, 1000)))); lo <- rg[1]; k <- diff(rg)
  sc <- function(q) qlogis(pmin(pmax((q - lo) / k, 1e-5), 1 - 1e-5))
  b  <- lm.fit(cbind(1, A, W1), Y)$coefficients
  q1 <- sc(b[1] + b[2] + b[3] * W1); q0 <- sc(b[1] + b[3] * W1)
  H  <- A / gt - (1 - A) / (1 - gt)
  e  <- suppressWarnings(glm.fit(cbind(H), pmin(pmax((Y - lo) / k, 0), 1),
                                 offset = ifelse(A == 1, q1, q0),
                                 family = binomial()))$coefficients
  Q1 <- plogis(q1 + e / gt) * k + lo; Q0 <- plogis(q0 - e / (1 - gt)) * k + lo
  se_sd(H * (Y - ifelse(A == 1, Q1, Q0)) + Q1 - Q0)
}

# binary outcome (tmle_simulation_binary.R), two-parameter fluctuation
ratio_bin <- function(b_w) {
  Y  <- rbinom(n, 1, plogis(-2.6 + 1.3 * A + b_w * (W1 + W2)))
  b  <- glm.fit(cbind(1, A, W1), Y, family = binomial())$coefficients
  q1 <- b[1] + b[2] + b[3] * W1; q0 <- b[1] + b[3] * W1
  e  <- glm.fit(cbind(A / gt, (1 - A) / (1 - gt)), Y,
                offset = ifelse(A == 1, q1, q0), family = binomial())$coefficients
  Q1 <- plogis(q1 + e[1] / gt); Q0 <- plogis(q0 + e[2] / (1 - gt))
  p1 <- mean(Q1); p0 <- mean(Q0)
  D1 <- A / gt * (Y - Q1) + Q1 - p1
  D0 <- (1 - A) / (1 - gt) * (Y - Q0) + Q0 - p0
  c(RD = se_sd(D1 - D0), logRR = se_sd(D1 / p1 - D0 / p0),
    logOR = se_sd(D1 / (p1 * (1 - p1)) - D0 / (p0 * (1 - p0))))
}

cat("\n--- Large-sample SE/SD, outcome model without W2, g correct ---\n")
for (b in c(1, 0.5, 0.25)) cat(sprintf("Continuous, coefficient of W2 = %.2f: ATE %.3f\n", b, ratio_ate(b)))
for (b in c(0.6, 3)) { r <- ratio_bin(b)
  cat(sprintf("Binary, coefficients of W1 and W2 = %.1f: RD %.3f, log RR %.3f, log OR %.3f\n", b, r[1], r[2], r[3])) }

# ---------------------------------------------------------------------------
# Part B. Covariate coding, library and seed
# ---------------------------------------------------------------------------
d <- causaldata::nhefs_complete
W_fac <- as.data.frame(d[, c("sex", "race", "age", "school", "smokeintensity",
                             "smokeyrs", "exercise", "active", "wt71")])
W_num <- W_fac
for (v in c("exercise", "active")) W_num[[v]] <- as.numeric(as.character(W_num[[v]]))
libs <- list(R      = c("SL.mean", "SL.glm", "SL.glmnet", "SL.ranger"),
             eltmle = c("SL.glm", "SL.step", "SL.glm.interaction"))

grid <- expand.grid(seed = c(20261219, 1:4), coding = c("factor", "numeric"),
                    library = names(libs), stringsAsFactors = FALSE)
one_fit <- function(i) {
  set.seed(grid$seed[i])
  lib <- libs[[grid$library[i]]]
  f <- suppressWarnings(tmle(Y = d$wt82_71, A = d$qsmk,
                             W = if (grid$coding[i] == "factor") W_fac else W_num,
                             Q.SL.library = lib, g.SL.library = lib, gbound = 0.025))
  c(ate = f$estimates$ATE$psi, se = sqrt(f$estimates$ATE$var.psi))
}
cores <- if (.Platform$OS.type == "windows") 1L else 5L
res <- cbind(grid, do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), one_fit,
             mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)))
cat("\n--- NHEFS ATE (kg) by coding, library and seed ---\n")
print(res, digits = 4, row.names = FALSE)
cat("\nMean over seeds:\n")
print(aggregate(ate ~ coding + library, res, mean), digits = 4, row.names = FALSE)
write.csv(res, file.path(out_dir, "checks_coding_seed.csv"), row.names = FALSE)
