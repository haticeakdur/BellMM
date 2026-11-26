# Bolus application — BellMM manuscript (R2)

This repository script reproduces the clinical bolus applicationused in the revised Bell mixed-effects models manuscript. It is separate from the Monte Carlo simulation scripts for Sections 3.1 and 3.2.

## Main script

`bolus_application.R`

The script uses the publicly available `bolus` dataset supplied by the R package `cold`. No manual data file is required.

## Requirements

Install the R packages `glmmTMB`, `cold`, `dplyr`, `ggplot2`, and `knitr`. The `glmmTMB` installation must include the `bell()` family. Older versions lacking Bell support cannot run this analysis. For legacy versions without native Bell/generalized-Poisson Dunn–Smyth residuals, the script's fallback implementations additionally require `bellreg` and `LambertW` for Bell residuals; these packages are not needed when native support is available.

```r
install.packages(c("glmmTMB", "cold", "dplyr", "ggplot2", "knitr"))
# Confirm availability in your R session:
"bell" %in% getNamespaceExports("glmmTMB")
```


## Model definitions

All competing mixed-effect models use `y ~ group * time + (1 + time | id)`, with the 1-mg group as reference:

- PoissonMM: `poisson(link="log")`
- NB1MM: `nbinom1(link="log")`
- NB2MM: `nbinom2(link="log")`
- GPMM: `genpois(link="log")`
- BellMM: `bell(link="log")`

Bell-model comparisons are:

- `M1`: `y ~ group * time + (1 + time | id)`
- `M2`: `y ~ time + (1 + time | id)`
- `M3`: `y ~ group * time`
- `M4`: `y ~ time`

All four are fitted using `family = bell(link="log")` and the original `nlminb` controls (`iter.max = eval.max = 10000`). The application code deliberately does **not** introduce the restart/selection protocol used in the revised simulations; this keeps the empirical analysis aligned with the reported application estimates.

## Main outputs

| Output | Contents |
|---|---|
| `results/bolus_fit_diagnostics.csv` | convergence, positive-definite Hessian, maximum absolute gradient |
| `results/bolus_fixed_effects.csv` | estimates, standard errors, individual Wald p-values for five mixed models |
| `results/bolus_model_fit_comparison.csv` | Delta AIC, Delta BIC and Delta log-likelihood |
| `results/bolus_bell_M1_M4_summary.csv` | AIC/BIC/log-likelihood and numerical diagnostics for the four Bell fits |
| **`results/M3_group_and_interaction_coefficients_AE10.csv`** | **M3 individual coefficients including `group2mg` and `group2mg:time` (AE Comment 10)** |
| `results/M3_vs_M1_treatment_coefficients_R2.csv` | M3 vs M1 group and interaction coefficients, SEs and individual Wald p-values |
| `results/bolus_Bell_M1_M4_LR_statistics.csv` | LR tests for the M1–M4 comparisons |
| `results/bolus_bell_random_effect_CI.csv` | BellMM random-effect SDs and correlation with 95% Wald CIs |
| `results/bolus_RQR_values.csv`, `results/bolus_RQR_summary.csv` | randomized quantile residuals and summaries |
| `worm.pdf`, `worm.png`, `bolus_RQR_QQ.pdf` | diagnostic figures |
| `results/sessionInfo_bolus.txt` | software versions for reproducibility |

The `confint(M1, parm="theta_", level=0.95, method="wald")` calculation is the Wald/delta-method procedure described in the revised manuscript. For random effects, `glmmTMB` reports these intervals on the standard-deviation/correlation scales (see [glmmTMB documentation](https://glmmtmb.github.io/glmmTMB/reference/confint.glmmTMB.html)).


This source code has been statically inspected. A full execution under the author's R / Bell-enabled `glmmTMB` environment is still required before public release; compare the resulting application tables against the final manuscript.


- File:scripts/bolus_RQR_analysis.R`
- Dataset: `bolus` (from the `cold` R package)
- Environment:R ≥ 4.3, glmmTMB ≥ 1.1.8
- Author:Hatice Tül Kübra Akdur
- Collaborator: Prof. Ben Bolker
