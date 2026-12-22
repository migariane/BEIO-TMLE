# BEIO-TMLE

Replication code for the article

> **The mathematics behind targeted maximum likelihood estimation for
> epidemiological research: double robustness, Super Learner and relative
> effect measures with R and Stata**

by Miguel Ángel Luque-Fernández (Universidad de Granada).

This repository has the code and data to reproduce every result in the article.

## Contents

| File | Description |
| --- | --- |
| `tmle_analysis.R` | R analysis with the `tmle` package and Super Learner: ATE, positivity, E-value and the [0,1] rescaling |
| `tmle_rr_binary_example.R` | R: risk ratio and odds ratio for a weight gain of 10 kg or more, with the influence functions by hand |
| `eltmle_nhefs.do` | Stata: ATE with the `eltmle` module |
| `eltmle_rr_binary.do` | Stata: risk ratio and odds ratio with `eltmle` |
| `tmle_simulation.R` | Monte Carlo simulation of TMLE double robustness |
| `simulation_double_robustness.pdf` | Figure from the simulation (bias by scenario) |
| `simulation_summary.csv` | Simulation results (bias, Monte Carlo SE, coverage) |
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
source("tmle_analysis.R")            # ATE
source("tmle_rr_binary_example.R")   # RR and OR
```

Stata:

```stata
do eltmle_rr_binary.do
do eltmle_nhefs.do
```

The first script gives the RR and OR and the second the ATE. Run them in this order,
because `eltmle_nhefs.do` closes Stata when it finishes.

Simulation:

```r
source("tmle_simulation.R")
```

## Main result

The average treatment effect (ATE) of quitting smoking on weight change is
about **3.4 kg** (95% CI 2.4 to 4.3) in both R and Stata, as in the article.

## Relative measures (RR and OR)

`tmle_rr_binary_example.R` and `eltmle_rr_binary.do` estimate the risk ratio and
the odds ratio for a binary outcome: a weight gain of 10 kg or more. The R script
also computes the influence functions of log RR and log OR by hand and builds the
95% CI on the log scale.

| Implementation | Risk if all quit | Risk if none quit | RR (95% CI) | OR (95% CI) |
| --- | --- | --- | --- | --- |
| R (`tmle`, and by hand) | 0.268 | 0.092 | 2.91 (2.31, 3.67) | 3.61 (2.72, 4.79) |
| Stata (`eltmle`, default) | 0.269 | 0.093 | 2.90 (2.27, 3.72) | 3.60 (2.65, 4.90) |
| Stata (`eltmle`, `tmleglsrf`) | 0.267 | 0.094 | 2.85 (2.29, 3.54) | 3.52 (2.70, 4.59) |

## Simulation

`tmle_simulation.R` is a Monte Carlo study (n = 1000, B = 1000)
with a true ATE of 2, computed by g-computation on 10⁶ observations. TMLE is run
under four settings: Q and g each correct, or wrong because one confounder is
dropped.

| Scenario | Bias | 95% coverage |
| --- | --- | --- |
| Q correct, g correct | 0 | 0.96 |
| Q correct, g misspecified | 0 | 0.93 |
| Q misspecified, g correct | 0 | 0.98 |
| Q misspecified, g misspecified | 0.71 | 0.00 |

Bias is zero when at least one model is correct. It appears only when both are wrong.

![Double robustness of TMLE](simulation_double_robustness.pdf)

## License

[MIT](LICENSE).

## Author

Miguel Ángel Luque-Fernández, [@migariane](https://github.com/migariane)
