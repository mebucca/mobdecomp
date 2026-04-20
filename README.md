# mobdecomp

An R package implementing the unified framework for intergenerational income
mobility developed in:

> Bucca, M. (2026). *Linking Absolute and Relative Mobility: A Tractable
> Framework, a Decomposition Method, and an Application to Black–White Mobility
> Differences.*

The framework embeds **absolute** and **relative** mobility within a single,
explicitly specified income-generating process and provides tools to compute
mobility probabilities, decompose group differences through counterfactual
parameter swaps, estimate the model by MLE or Bayesian MCMC, and produce
publication-ready figures.

---

## Installation

```r
# install.packages("devtools")
devtools::install("path/to/mobdecomp")
```

Requires R ≥ 4.1 and the packages **ggplot2** and **tidyr**.  
Bayesian estimation additionally requires **rstan** ≥ 2.21.

---

## The model

The core income-generating process is

$$y \mid x, g \;\sim\; \mathcal{N}\!\left(\alpha_g + \beta_g\, x,\; e^{\gamma_g + \lambda_g\, x}\right)$$

where $y$ and $x$ are child and parental **log-income**, and $g$ indexes a
group. The four structural parameters are:

| Parameter | Interpretation |
|-----------|----------------|
| $\alpha$ | Income floor — expected child log-income at the parental income floor |
| $\beta$ | Intergenerational elasticity (IGE) — relative immobility / persistence |
| $\gamma$ | Log-dispersion intercept — baseline transmission uncertainty |
| $\lambda$ | Log-dispersion slope — how uncertainty varies with parental income |

Absolute mobility outcomes are defined by a symmetric log-threshold $\delta$
(default $\log(1.15)$, i.e. a ±15% band in levels):

- **Upward**: $y - x > \delta$
- **Downward**: $y - x < -\delta$
- **Immobile**: $|y - x| \leq \delta$

---

## Quick start

```r
library(mobdecomp)

# Parameters from the paper's Monte Carlo experiment (Section 7)
params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10)
params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
```

### Mobility probabilities

```r
x_grid <- seq(0, 5, length.out = 200)
probs  <- mobility_probs(params_A$alpha, params_A$beta,
                         params_A$gamma, params_A$lambda,
                         x = x_grid)
head(probs)
```

### Visualise

```r
# Theory figure (Figure 1 style): conditional distributions + immobility band
plot_mobility_theory(list("Group A" = params_A, "Group B" = params_B))

# Probability curves across parental income
plot_mobility_probs(list("Group A" = params_A, "Group B" = params_B))
```

### Analytical derivatives

```r
# Partial derivatives of P(up), P(down), P(imm) w.r.t. alpha, beta, sigma, x
d <- mobility_derivatives(params_A$alpha, params_A$beta,
                           params_A$gamma, params_A$lambda,
                           x = x_grid)
```

### Simulate data

```r
dat <- simulate_ige_data(n = 500, params_A = params_A,
                         params_B = params_B, seed = 42)
dat$mobility <- classify_mobility(dat$x, dat$y)
table(dat$group, dat$mobility)
```

### Estimate parameters (MLE)

```r
fits <- estimate_ige_mle(dat, group_var = "group")
fits$A$params   # compare to true params_A
fits$B$params   # compare to true params_B
```

### Counterfactual decomposition

```r
x_A <- dat$x[dat$group == "A"]
x_B <- dat$x[dat$group == "B"]

# Full decomposition: alpha, beta, sigma, and composition effects
decomp <- decompose_mobility(params_A, params_B, x_A, x_B)
print(decomp)

# Pointwise effects across parental income
effs <- do.call(rbind, lapply(c("alpha", "beta", "sigma"), function(sw)
  cbind(group = "A",
        pointwise_effects(params_A, params_B, x_grid, swap = sw))))

# Plots
plot_pointwise_effects(effs)
plot_aggregated_effects(decomp)
```

### Bayesian estimation (requires rstan)

```r
fit <- fit_ige_stan(data      = dat_level,   # child/parent income in levels
                    child_var = "y_level",
                    parent_var = "x_level",
                    group_var  = "group",
                    chains = 4, iter = 3000)

post <- extract_posterior_mobility(fit, x_new, group_new)
```

---

## Function reference

| Function | Description |
|----------|-------------|
| `mobility_probs()` | Closed-form upward / downward / immobile probabilities |
| `mobility_derivatives()` | Analytical partial derivatives w.r.t. α, β, σ, x |
| `simulate_ige_data()` | Generate synthetic data from the model |
| `classify_mobility()` | Assign observed mobility types |
| `estimate_ige_mle()` | Maximum-likelihood estimation |
| `counterfactual_probs()` | Mobility probabilities under a single parameter swap |
| `pointwise_effects()` | Counterfactual − observed at each x |
| `aggregate_structural()` | Parental-income-weighted average structural effect |
| `composition_effect()` | Effect of swapping the parental income distribution |
| `decompose_mobility()` | Full decomposition for two groups |
| `plot_mobility_theory()` | Figure 1 style: conditional densities + immobility band |
| `plot_mobility_probs()` | Probability curves by group and parental income |
| `plot_pointwise_effects()` | Pointwise counterfactual effects with optional CI ribbons |
| `plot_aggregated_effects()` | Bar chart of population-level decomposition |
| `fit_ige_stan()` | Bayesian estimation via Stan (requires rstan) |
| `extract_posterior_mobility()` | Extract posterior mobility summaries from a Stan fit |

---

## Notes

- All R functions work on the **log-income** scale. The Stan model takes income
  in **levels** (lognormal likelihood) and handles the log transformation
  internally.
- The decomposition is **descriptive**, not causal: each parameter is treated
  as freely varying, abstracting from equilibrium feedbacks.
- A note on the paper: the formula for $\partial\Pr(M^0)/\partial\alpha$ in the
  main text reads $(f(z^\uparrow) - f(z^\downarrow))/\sigma$ but should be
  $(f(z^\downarrow) - f(z^\uparrow))/\sigma$. The correct sign is implemented
  here (verified by the sum-to-zero constraint).

---

## Citation

```
Bucca, M. (2026). Linking Absolute and Relative Mobility: A Tractable
Framework, a Decomposition Method, and an Application to Black–White
Mobility Differences.
```
