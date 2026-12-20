# BEIO-TMLE

Replication code for the article

> **Doubly robust estimation of the average treatment effect with Targeted
> Maximum Likelihood Estimation (TMLE) and Super Learner: a mathematical and
> applied introduction**

by Miguel Ángel Luque-Fernández (Universidad de Granada), submitted to the
*Boletín de Estadística e Investigación Operativa* (BEIO).

This repository exists for **reproducibility**: it contains the complete code
and data needed to regenerate every empirical result reported in the article.

## Contents

| File | Description |
| --- | --- |
| `tmle_nhefs_example.R` | R analysis with the `tmle` package and Super Learner |
| `tmle_rr_or_example.R` | Risk ratio and odds ratio: outcome rescaled to [0,1], influence function by hand, log-scale 95% CI |
| `eltmle_nhefs.do` | Stata analysis with the `eltmle` module |
| `simulation_double_robustness.R` | Monte Carlo simulation of TMLE double robustness |
| `simulation_double_robustness.pdf` | Figure from the simulation (bias by scenario) |
| `simulation_results.csv` | Simulation results (bias, Monte Carlo SE, coverage) |
| `nhefs.dta` | NHEFS data, complete cases (n = 1,566) |

## Data

The data are the NHEFS (NHANES I Epidemiologic Follow-up Study) cohort, public
and distributed with the `causaldata` package. The scripts download them
automatically:

- **R:** `causaldata::nhefs_complete`
- **Stata:** `ssc install causaldata` and `causaldata nhefs_complete, use clear download`

`nhefs.dta` is included so the Stata script also runs offline.

## Software requirements

- **R:** `tmle`, `SuperLearner`, `causaldata` (all on CRAN).
- **Stata:** `eltmle` (≥ 4.0.4, `github install migariane/eltmle`) and
  `causaldata` (`ssc install causaldata`).

## Reproduce

R:

```r
source("tmle_nhefs_example.R")
```

Relative measures (RR and OR, Section 5 of the article):

```r
source("tmle_rr_or_example.R")
```

Stata:

```stata
do eltmle_nhefs.do
```

Simulation:

```r
source("simulation_double_robustness.R")
```

## Main result

The average treatment effect (ATE) of quitting smoking on weight change is
approximately **3.4 kg** (95% CI 2.4–4.3 kg) across the R and Stata
implementations, matching the article.

## Relative measures (RR and OR)

`tmle_rr_or_example.R` rescales the outcome to [0,1], fits TMLE, builds the
efficient influence functions of the potential-outcome means, applies the delta
method to get the influence functions of log RR and log OR, and forms 95% CIs on
the log scale that are then exponentiated. On the range-scaled outcome
(not kg) it gives RR = 1.078 (1.058, 1.099) and OR = 1.162 (1.118, 1.208),
in agreement with `eltmle` (CRR 1.08, MOR 1.16) and the `tmle` package.

## Simulation

`simulation_double_robustness.R` runs a Monte Carlo study (n = 1000,
B = 1000 replications) with a population ATE of 2 (computed by g-computation
over a population of 10⁶), estimated by TMLE under four combinations of
nuisance-model specification (Q and g each correct, or misspecified by dropping
one confounder):

| Scenario | Bias | 95% coverage |
| --- | --- | --- |
| Q correct, g correct | ≈ 0 | 0.96 |
| Q correct, g misspecified | ≈ 0 | 0.93 |
| Q misspecified, g correct | ≈ 0 | 0.98 |
| Q misspecified, g misspecified | 0.71 | 0.00 |

The bias stays at zero whenever at least one of the two models is correct, and
the estimator only breaks when both are wrong — the numerical counterpart of the
vanishing perturbation-interaction term.

![Double robustness of TMLE](simulation_double_robustness.pdf)

## License

[MIT](LICENSE).

## Author

Miguel Ángel Luque-Fernández — [@migariane](https://github.com/migariane)
