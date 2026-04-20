# =============================================================================
# simulate.R — synthetic data generation and mobility classification
# =============================================================================


#' Simulate intergenerational income data
#'
#' Generates synthetic data from the heteroskedastic IGE model for one or two
#' groups.  All quantities are on the **log-income** scale, consistent with the
#' main-text formulas.
#'
#' The data-generating process is:
#' \deqn{x_i \sim \mathrm{Uniform}(x_{\min},\, x_{\max}),}
#' \deqn{\log\sigma_{ig} = \gamma_g + \lambda_g x_i + \epsilon_{ig},
#'       \quad \epsilon_{ig} \sim \mathcal{N}(0, \sigma_{\mathrm{disp}}),}
#' \deqn{y_i \mid x_i \sim \mathcal{N}(\alpha_g + \beta_g x_i,\; \sigma_{ig}).}
#'
#' Setting `sigma_disp = 0` (default) gives a purely heteroskedastic model
#' without individual-level noise in the dispersion.  The Monte Carlo experiment
#' in Section 7 of the paper uses `sigma_disp > 0`.
#'
#' @param n          Integer. Number of observations **per group**.
#' @param params_A   Named list with `alpha`, `beta`, `gamma`, `lambda` for
#'   group A.
#' @param params_B   Named list (optional) for group B.  If `NULL`, only group
#'   A is simulated.
#' @param x_min      Minimum parental log-income. Default `0`.
#' @param x_max      Maximum parental log-income. Default `5`.
#' @param sigma_disp Numeric. SD of individual-level shocks to `log(sigma)`.
#'   Default `0`.
#' @param seed       Optional integer random seed for reproducibility.
#'
#' @return A `data.frame` with columns:
#'   \describe{
#'     \item{group}{Group label (`"A"` or `"B"`).}
#'     \item{x}{Parental log-income (drawn from Uniform).}
#'     \item{y}{Child log-income (drawn from Normal).}
#'     \item{mu}{True conditional mean used to generate `y`.}
#'     \item{sigma}{True conditional SD used to generate `y`.}
#'   }
#'
#' @examples
#' # Parameters from the paper's Monte Carlo experiment (Section 7)
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
#'
#' dat <- simulate_ige_data(n = 500, params_A = params_A,
#'                          params_B = params_B, seed = 42)
#' head(dat)
#' table(dat$group)
#'
#' @export
simulate_ige_data <- function(n, params_A, params_B = NULL,
                              x_min = 0, x_max = 5,
                              sigma_disp = 0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  .sim_one <- function(p, label) {
    x         <- runif(n, x_min, x_max)
    mu        <- p$alpha + p$beta  * x
    log_sigma <- p$gamma + p$lambda * x + rnorm(n, 0, sigma_disp)
    sigma     <- exp(log_sigma)
    y         <- rnorm(n, mu, sigma)
    data.frame(group = label, x = x, y = y, mu = mu, sigma = sigma,
               stringsAsFactors = FALSE)
  }

  out <- .sim_one(params_A, "A")
  if (!is.null(params_B)) out <- rbind(out, .sim_one(params_B, "B"))
  out
}


#' Classify observed mobility types
#'
#' Assigns each individual to an absolute mobility category based on the
#' comparison of child and parental log-income, using the same threshold
#' `delta` as the rest of the framework.
#'
#' @param x     Numeric vector. Parental log-income.
#' @param y     Numeric vector. Child log-income.  Must be the same length
#'   as `x`.
#' @param delta Numeric scalar. Immobility threshold (log scale).
#'   Default `log(1.15)`.
#'
#' @return Character vector of length `length(x)` with values `"up"`,
#'   `"down"`, or `"immobile"`.
#'
#' @examples
#' set.seed(1)
#' x <- runif(200, 0, 5)
#' y <- 1.5 + 0.5 * x + rnorm(200, 0, 0.8)
#' mob <- classify_mobility(x, y)
#' table(mob)
#'
#' @export
classify_mobility <- function(x, y, delta = log(1.15)) {
  diff <- y - x
  ifelse(diff >  delta, "up",
  ifelse(diff < -delta, "down", "immobile"))
}
