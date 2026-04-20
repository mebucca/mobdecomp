# =============================================================================
# estimate.R — maximum-likelihood estimation of the heteroskedastic IGE model
# =============================================================================
# The log-likelihood is:
#   sum_i  log phi( (y_i - alpha - beta*x_i) / exp(gamma + lambda*x_i) )
#            - log( exp(gamma + lambda*x_i) )
#
# Optimised via BFGS.  For the full Bayesian version see stan_interface.R.
# =============================================================================


#' Estimate the IGE model by maximum likelihood
#'
#' Fits the heteroskedastic intergenerational income model
#' \deqn{y \mid x \;\sim\; \mathcal{N}\!\bigl(\alpha + \beta x,\;
#'   e^{\gamma + \lambda x}\bigr)}
#' by maximising the Gaussian log-likelihood using `stats::optim` with the
#' BFGS algorithm.
#'
#' @param data       A `data.frame`.
#' @param child_var  Character. Name of the **child log-income** column.
#'   Default `"y"`.
#' @param parent_var Character. Name of the **parental log-income** column.
#'   Default `"x"`.
#' @param group_var  Character or `NULL`.  If supplied, the model is estimated
#'   **separately** for each unique value of this column and a named list of
#'   results is returned.
#' @param delta      Immobility threshold used when computing predicted mobility
#'   probabilities in the returned object. Default `log(1.15)`.
#' @param init       Optional named numeric vector `c(alpha, beta, gamma,
#'   lambda)` of starting values.  Reasonable defaults are used if `NULL`.
#' @param ...        Additional arguments forwarded to `stats::optim`.
#'
#' @return If `group_var` is `NULL`:
#' \describe{
#'   \item{params}{Named list `alpha, beta, gamma, lambda`.}
#'   \item{loglik}{Maximised log-likelihood value.}
#'   \item{convergence}{`optim` convergence code (0 = success).}
#'   \item{mobility}{`data.frame` of predicted mobility probabilities on a
#'     200-point grid over the observed `x` range.}
#' }
#' If `group_var` is supplied, a named list of the above, one element per group.
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.60, gamma = 0.3, lambda = 0)
#' dat <- simulate_ige_data(n = 400, params_A = params_A, seed = 42)
#'
#' fit <- estimate_ige_mle(dat)
#' fit$params          # compare to true values
#' fit$convergence     # 0 = converged
#'
#' # Two-group estimation
#' params_B <- list(alpha = 2.0, beta = 0.40, gamma = -0.2, lambda = 0.05)
#' dat2 <- simulate_ige_data(n = 400, params_A = params_A,
#'                            params_B = params_B, seed = 7)
#' fits <- estimate_ige_mle(dat2, group_var = "group")
#' fits$A$params
#' fits$B$params
#'
#' @export
estimate_ige_mle <- function(data, child_var = "y", parent_var = "x",
                             group_var = NULL, delta = log(1.15),
                             init = NULL, ...) {

  .fit_one <- function(df) {
    y <- df[[child_var]]
    x <- df[[parent_var]]

    neg_ll <- function(par) {
      mu    <- par[1] + par[2] * x
      sigma <- exp(par[3] + par[4] * x)
      -sum(dnorm(y, mu, sigma, log = TRUE))
    }

    init0 <- if (is.null(init)) {
      c(alpha  = mean(y) - 0.5 * mean(x),
        beta   = 0.5,
        gamma  = log(sd(y)),
        lambda = 0)
    } else {
      init
    }

    opt <- optim(init0, neg_ll, method = "BFGS",
                 control = list(maxit = 10000, reltol = 1e-10),
                 hessian = FALSE, ...)

    par <- opt$par
    names(par) <- c("alpha", "beta", "gamma", "lambda")

    x_grid <- seq(min(x), max(x), length.out = 200)
    list(
      params      = as.list(par),
      loglik      = -opt$value,
      convergence = opt$convergence,
      mobility    = mobility_probs(par[["alpha"]], par[["beta"]],
                                   par[["gamma"]], par[["lambda"]],
                                   x_grid, delta)
    )
  }

  if (is.null(group_var)) {
    .fit_one(data)
  } else {
    groups <- unique(data[[group_var]])
    res    <- lapply(groups, function(g) .fit_one(data[data[[group_var]] == g, ]))
    names(res) <- as.character(groups)
    res
  }
}
