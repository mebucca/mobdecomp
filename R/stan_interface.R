# =============================================================================
# stan_interface.R — Bayesian estimation via Stan (requires rstan)
# =============================================================================
# Full model specification matches Appendix B of the paper.
# rstan is listed under Suggests, so the package can be installed and used
# without Stan; only these two functions require it.
# =============================================================================


#' Fit the IGE model via Bayesian MCMC (requires rstan)
#'
#' Estimates the heteroskedastic intergenerational income model described in
#' Section 6 / Appendix B of Bucca (2026) using Hamiltonian Monte Carlo with
#' the No-U-Turn Sampler, as implemented in **Stan** via the **rstan** package.
#'
#' The function reads the bundled Stan program from
#' `inst/stan/ige_model.stan`, prepares the data list, runs sampling, and
#' returns the raw `stanfit` object.  Posterior mobility summaries can be
#' extracted with [extract_posterior_mobility()].
#'
#' @section Stan model overview:
#' * Lognormal likelihood for child income in **levels** (i.e. `y_level`).
#' * Hierarchical priors with non-centred parameterisation.
#' * `generated quantities` block computes observed and counterfactual mobility
#'   probabilities (alpha-, beta-, sigma-swaps) at a prediction grid.
#'
#' @param data         `data.frame`.
#' @param child_var    Name of the child income column **on the level scale**
#'   (positive values). Default `"y_level"`.
#' @param parent_var   Name of the parent income column **on the level scale**.
#'   Default `"x_level"`.
#' @param group_var    Name of a binary (0/1) group indicator column.
#'   Default `"group"`.
#' @param x_ref        Reference parental income for centering (level scale).
#'   Default: 1st percentile of `parent_var`.
#' @param delta        Immobility threshold (log scale). Default `log(1.15)`.
#' @param n_pred       Number of prediction grid points per group. Default `50`.
#' @param chains       MCMC chains. Default `4`.
#' @param iter         Total iterations per chain. Default `3000`.
#' @param warmup       Warmup iterations per chain. Default `1000`.
#' @param adapt_delta  Target acceptance rate. Default `0.95`.
#' @param max_treedepth Maximum NUTS tree depth. Default `12`.
#' @param ...          Additional arguments passed to `rstan::sampling()`.
#'
#' @return A `stanfit` object.
#'
#' @seealso [extract_posterior_mobility()]
#'
#' @export
fit_ige_stan <- function(data,
                         child_var     = "y_level",
                         parent_var    = "x_level",
                         group_var     = "group",
                         x_ref         = NULL,
                         delta         = log(1.15),
                         n_pred        = 50,
                         chains        = 4,
                         iter          = 3000,
                         warmup        = 1000,
                         adapt_delta   = 0.95,
                         max_treedepth = 12,
                         ...) {

  if (!requireNamespace("rstan", quietly = TRUE))
    stop("Package 'rstan' is required for Bayesian estimation.\n",
         "Install it with: install.packages('rstan')")

  y <- data[[child_var]]
  x <- data[[parent_var]]
  g <- as.integer(data[[group_var]])

  if (any(is.na(c(y, x, g))))
    stop("Missing values found in child_var, parent_var, or group_var.")
  if (!all(g %in% c(0L, 1L)))
    stop("group_var must be a binary 0/1 indicator.")
  if (any(c(y, x) <= 0))
    stop("child_var and parent_var must be strictly positive (level scale).")

  if (is.null(x_ref))
    x_ref <- as.numeric(quantile(x, 0.01))

  # Prediction grid: n_pred points per group across the observed range
  x_grid  <- seq(min(x), max(x), length.out = n_pred)
  x_new   <- c(x_grid, x_grid)
  g_new   <- c(rep(0L, n_pred), rep(1L, n_pred))

  stan_data <- list(
    N           = nrow(data),
    y           = y,
    x           = x,
    group       = g,
    x_ref_log   = log(x_ref),
    epsilon     = delta,
    n_pred      = length(x_new),
    x_new       = x_new,
    group_new   = g_new
  )

  stan_file <- system.file("stan", "ige_model.stan", package = "mobdecomp")
  if (!file.exists(stan_file))
    stop("Stan model file not found. Please reinstall the mobdecomp package.")

  model <- rstan::stan_model(stan_file, auto_write = TRUE)
  rstan::sampling(
    model,
    data    = stan_data,
    chains  = chains,
    iter    = iter,
    warmup  = warmup,
    control = list(adapt_delta   = adapt_delta,
                   max_treedepth = max_treedepth),
    ...
  )
}


#' Extract posterior mobility summaries from a Stan fit
#'
#' Extracts posterior means and credible intervals for the observed and
#' counterfactual mobility probabilities stored in the `generated quantities`
#' block of the Stan model fitted by [fit_ige_stan()].
#'
#' @param fit        A `stanfit` object from [fit_ige_stan()].
#' @param x_new      Numeric vector of parental income values (**level scale**)
#'   used as the prediction grid during fitting.  Must match the values supplied
#'   to [fit_ige_stan()].
#' @param group_new  Integer vector of group labels (0/1) for `x_new`.
#' @param delta      Immobility threshold used for labelling. Default `log(1.15)`.
#' @param probs      Credible-interval tail probabilities.
#'   Default `c(0.025, 0.975)` (95 % CI).
#'
#' @return A named list of `data.frame`s:
#'   \describe{
#'     \item{observed}{Observed (factual) mobility probabilities.}
#'     \item{alpha_swap}{Counterfactual with income floors swapped.}
#'     \item{beta_swap}{Counterfactual with persistence swapped.}
#'     \item{sigma_swap}{Counterfactual with dispersion function swapped.}
#'   }
#'   Each `data.frame` has columns `x_level`, `group`, `mobility`
#'   (`"up"`, `"down"`, `"imm"`), `mean`, `lo`, `hi`.
#'
#' @seealso [fit_ige_stan()]
#'
#' @export
extract_posterior_mobility <- function(fit, x_new, group_new,
                                       delta = log(1.15),
                                       probs = c(0.025, 0.975)) {
  if (!requireNamespace("rstan", quietly = TRUE))
    stop("Package 'rstan' is required.")

  .summ <- function(prefix) {
    do.call(rbind, lapply(c("up", "down", "imm"), function(mob) {
      pname <- paste0(mob, "_", prefix)
      mat   <- rstan::extract(fit, pars = pname)[[1]]
      data.frame(
        x_level  = x_new,
        group    = group_new,
        mobility = mob,
        mean     = colMeans(mat),
        lo       = apply(mat, 2, quantile, probs[1]),
        hi       = apply(mat, 2, quantile, probs[2]),
        stringsAsFactors = FALSE
      )
    }))
  }

  list(
    observed   = .summ("obs"),
    alpha_swap = .summ("alpha"),
    beta_swap  = .summ("beta"),
    sigma_swap = .summ("sigma")
  )
}
