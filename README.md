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
| `tmle_nhefs_example.R` | R analysis with the `tmle` package and Super Learner |
| `tmle_rr_or_example.R` | Risk ratio and odds ratio: outcome rescaled to [0,1], influence function by hand, log-scale 95% CI |
| `eltmle_nhefs.do` | Stata analysis with the `eltmle` module |
| `simulation_double_robustness.R` | Monte Carlo simulation of TMLE double robustness |
| `simulation_double_robustness.pdf` | Figure from the simulation (bias by scenario) |
| `simulation_summary.csv` | Simulation results (bias, Monte Carlo SE, coverage) |
| `paper/arXiv_TMLE.tex`, `paper/arXiv_TMLE.bib` | LaTeX source and bibliography of the article |
| `paper/arXiv_TMLE.pdf` | Compiled article |
| `paper/eltmle_bal.pdf`, `paper/simulation_double_robustness.pdf` | Figures used in the article |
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
about **3.4 kg** (95% CI 2.4 to 4.3) in both R and Stata, as in the article.

## Relative measures (RR and OR)

`tmle_rr_or_example.R` rescales the outcome to [0,1] and fits TMLE. It then
computes the influence functions of log RR and log OR and builds the 95% CI on
the log scale. The limits are exponentiated at the end.

On the rescaled outcome (not kg): RR = 1.078 (1.058, 1.099) and
OR = 1.162 (1.118, 1.208). `eltmle` gives CRR 1.08 and MOR 1.16.

## Simulation

`simulation_double_robustness.R` is a Monte Carlo study (n = 1000, B = 1000)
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
