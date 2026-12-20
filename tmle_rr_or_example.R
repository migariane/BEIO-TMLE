# TMLE: relative-scale parameters (RR, OR) with log-scale 95% CI from the
# efficient influence function. NHEFS, same data/seed/library as
# tmle_nhefs_example.R. Outcome rescaled to [0,1] (as eltmle does).
# ---------------------------------------------------------------------------
# 1. Setup: packages, seed and data
# ---------------------------------------------------------------------------
suppressMessages({ library(tmle); library(SuperLearner); library(causaldata) })
set.seed(20261219)

d <- causaldata::nhefs_complete
Wvars <- c("sex","race","age","school","smokeintensity",
           "smokeyrs","exercise","active","wt71")
sl_lib <- c("SL.mean","SL.glm","SL.glmnet","SL.ranger")
n <- nrow(d)


# ---------------------------------------------------------------------------
# 2. Rescale the outcome to [0,1]: Y^s = (Y - a) / (b - a)
# ---------------------------------------------------------------------------
a <- min(d$wt82_71); b <- max(d$wt82_71)
Ys <- (d$wt82_71 - a) / (b - a)
cat("Outcome range [", a, ",", b, "]\n")


# ---------------------------------------------------------------------------
# 3. TMLE fit: same model as the ATE in the paper
# ---------------------------------------------------------------------------
fit <- tmle(Y = Ys, A = d$qsmk, W = d[, Wvars, drop = FALSE],
            Q.SL.library = sl_lib, g.SL.library = sl_lib,
            gbound = 0.025, family = "gaussian")   # same fit as the ATE in the paper
cat("\n--- tmle package (scaled outcome) ---\n")
print(fit$estimates$ATE$psi * (b - a))


# ---------------------------------------------------------------------------
# 4. Package-native RR and OR: tmle with a binomial family
# ---------------------------------------------------------------------------
# Package-native RR/OR need a [0,1] outcome declared as binomial
fitb <- tmle(Y = Ys, A = d$qsmk, W = d[, Wvars, drop = FALSE],
             Q.SL.library = sl_lib, g.SL.library = sl_lib,
             gbound = 0.025, family = "binomial")
cat("\n--- tmle package, family = binomial ---\n")
for (m in c("RR", "OR")) {
  e <- fitb$estimates[[m]]
  cat(m, ":", round(e$psi, 4), " CI", round(e$CI, 4),
      " SE(log) =", round(sqrt(e$var.log.psi), 5), "\n")
}


# ---------------------------------------------------------------------------
# 5. Efficient influence function by hand: potential-outcome means
# ---------------------------------------------------------------------------
A  <- d$qsmk
g1 <- fit$g$g1W
Q  <- fit$Qstar                       # columns: Q(0,W), Q(1,W) (targeted)
Q0 <- Q[, 1]; Q1 <- Q[, 2]
Qa <- ifelse(A == 1, Q1, Q0)
D1 <- A / g1 * (Ys - Qa) + Q1 - mean(Q1)
D0 <- (1 - A) / (1 - g1) * (Ys - Qa) + Q0 - mean(Q0)
p1 <- mean(Q1); p0 <- mean(Q0)


# ---------------------------------------------------------------------------
# 6. RR and OR: influence functions on the log scale and 95% CI
# ---------------------------------------------------------------------------
# Step 1-2: estimates and log-scale point estimates
RR <- p1 / p0; OR <- (p1 / (1 - p1)) / (p0 / (1 - p0))
# Step 3: influence function on the log scale (delta method)
Dlrr <- D1 / p1 - D0 / p0
Dlor <- D1 / (p1 * (1 - p1)) - D0 / (p0 * (1 - p0))
# Step 4: SE on the log scale
se_lrr <- sqrt(var(Dlrr) / n); se_lor <- sqrt(var(Dlor) / n)
# Steps 5-6: CI on the log scale, then back-transform
ci <- function(est, se) exp(log(est) + c(-1, 1) * qnorm(0.975) * se)
res <- rbind(
  RR = c(est = RR, log_est = log(RR), se_log = se_lrr, ci(RR, se_lrr)),
  OR = c(est = OR, log_est = log(OR), se_log = se_lor, ci(OR, se_lor)))
colnames(res)[4:5] <- c("lo", "hi")
cat("\n--- manual EIF / delta method ---\n")
cat("psi1 =", p1, " psi0 =", p0, " ATE(scaled) =", p1 - p0,
    " ATE(kg) =", (p1 - p0) * (b - a), "\n")
print(round(res, 4))


# ---------------------------------------------------------------------------
# 7. Save results
# ---------------------------------------------------------------------------
outdir <- "output"; if (!dir.exists(outdir)) dir.create(outdir)
write.csv(data.frame(measure = rownames(res), round(res, 5)),
          file.path(outdir, "resultados_RR_OR.csv"), row.names = FALSE)
