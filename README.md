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
| `eltmle_nhefs.do` | Stata analysis with the `eltmle` module |
| `simulation_double_robustness.R` | Monte Carlo simulation of TMLE double robustness |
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

Stata:

```stata
do eltmle_nhefs.do
```

## Main result

The average treatment effect (ATE) of quitting smoking on weight change is
approximately **3.4 kg** (95% CI 2.4–4.3 kg) across the R and Stata
implementations, matching the article.

## License

[MIT](LICENSE).

## Author

Miguel Ángel Luque-Fernández — [@migariane](https://github.com/migariane)
