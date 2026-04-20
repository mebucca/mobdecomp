# =============================================================================
# core.R — closed-form mobility probabilities and analytical derivatives
# =============================================================================
# Reference: Bucca (2026), Sections 4 and Appendix A.
#
# Model:   y | x, g  ~  Normal( alpha_g + beta_g * x,  exp(gamma_g + lambda_g * x) )
#
# where y = child log-income, x = parental log-income (de-floored so x = 0
# corresponds to the bottom of the parental income distribution), and g indexes
# a group.  All probabilities use the standard-normal CDF/PDF.
# =============================================================================


#' Compute absolute mobility probabilities
#'
#' Core function of the **mobdecomp** framework.  Given the structural
#' parameters of the intergenerational income-generating process and a vector
#' of parental log-income values, returns the probability that a child
#' experiences upward, downward, or immobile absolute mobility at each point
#' of the parental income distribution.
#'
#' The model is
#' \deqn{y \mid x \;\sim\; \mathcal{N}\!\left(\alpha + \beta x,\;
#'   e^{\gamma + \lambda x}\right),}
#' and the three mobility events are defined by
#' \deqn{M^\uparrow : y - x > \delta, \quad
#'       M^\downarrow : y - x < -\delta, \quad
#'       M^0 : |y - x| \le \delta.}
#'
#' @param alpha  Numeric scalar. Intercept of the conditional mean — the
#'   expected child log-income when parental income is at the reference
#'   (floor) point.
#' @param beta   Numeric scalar. Slope of the conditional mean (intergenerational
#'   elasticity / persistence).  Larger values = stronger transmission = lower
#'   relative mobility.
#' @param gamma  Numeric scalar. Intercept of the log-dispersion function.
#'   `exp(gamma)` is the conditional SD at the parental income floor.
#' @param lambda Numeric scalar. Slope of the log-dispersion function.
#'   Positive values imply increasing uncertainty as parental income rises;
#'   negative values imply decreasing uncertainty.
#' @param x      Numeric vector. Parental log-income values at which to
#'   evaluate the probabilities.
#' @param delta  Numeric scalar. Immobility threshold on the **log** scale.
#'   Default `log(1.15)`, corresponding to a ±15 % band around parental income
#'   in levels.  Set `delta = 0` for the knife-edge case.
#'
#' @return A `data.frame` with one row per element of `x` and columns:
#'   \describe{
#'     \item{x}{Parental log-income}
#'     \item{mu}{Conditional mean of child log-income}
#'     \item{sigma}{Conditional SD of child log-income}
#'     \item{z_up, z_down}{Standardised distances to the upper/lower thresholds}
#'     \item{p_up}{Probability of upward mobility}
#'     \item{p_down}{Probability of downward mobility}
#'     \item{p_imm}{Probability of immobility}
#'   }
#'
#' @examples
#' x_grid <- seq(0, 5, length.out = 100)
#' probs <- mobility_probs(alpha = 1.5, beta = 0.7,
#'                         gamma = 0.7, lambda = -0.1,
#'                         x = x_grid)
#' head(probs)
#' # Probabilities sum to 1 at every point
#' all.equal(probs$p_up + probs$p_down + probs$p_imm, rep(1, nrow(probs)))
#'
#' @export
mobility_probs <- function(alpha, beta, gamma, lambda, x, delta = log(1.15)) {
  mu     <- alpha + beta * x
  sigma  <- exp(gamma + lambda * x)
  z_up   <- (x + delta - mu) / sigma
  z_down <- (x - delta - mu) / sigma
  data.frame(
    x      = x,
    mu     = mu,
    sigma  = sigma,
    z_up   = z_up,
    z_down = z_down,
    p_up   = 1 - pnorm(z_up),
    p_down = pnorm(z_down),
    p_imm  = pnorm(z_up) - pnorm(z_down)
  )
}


#' Analytical partial derivatives of mobility probabilities
#'
#' Computes the exact partial derivatives of the upward, downward, and
#' immobile mobility probabilities with respect to `alpha`, `beta`,
#' `sigma = exp(gamma + lambda*x)`, and parental income `x`.
#' Derivations follow Appendix A of Bucca (2026).
#'
#' These derivatives describe local sensitivity: how a marginal increase in
#' each structural parameter shifts the likelihood of each mobility outcome
#' at a given parental income level.
#'
#' **Signs and intuition** (under typical 0 < beta < 1 and positive density):
#' * `d_up_alpha`, `d_up_beta` > 0 — higher floor or stronger persistence
#'   raises expected child income, increasing upward mobility.
#' * `d_down_alpha`, `d_down_beta` < 0 — symmetric reduction in downward risk.
#' * `d_up_sigma` — sign governed by `z_up`: positive when expected outcome
#'   lies well below the threshold (uncertainty creates lottery tickets);
#'   negative when already near or above the threshold.
#' * `d_up_x` < 0 — as parental income rises, surpassing it becomes harder.
#' * `d_down_x` > 0 — higher parental income increases the scope for downward
#'   movement.
#'
#' @inheritParams mobility_probs
#'
#' @return A `data.frame` with one row per element of `x` and 13 columns:
#'   `x` plus three derivatives (for up, down, imm) for each of
#'   `alpha`, `beta`, `sigma`, and `x`.
#'
#' @examples
#' x_grid <- seq(0.5, 5, by = 0.5)
#' d <- mobility_derivatives(alpha = 1.5, beta = 0.7,
#'                            gamma = 0.7, lambda = -0.1,
#'                            x = x_grid)
#' # Derivatives w.r.t. alpha sum to zero (probabilities are constant-sum)
#' all.equal(d$d_up_alpha + d$d_down_alpha + d$d_imm_alpha,
#'           rep(0, nrow(d)))
#'
#' @export
mobility_derivatives <- function(alpha, beta, gamma, lambda,
                                 x, delta = log(1.15)) {
  pr <- mobility_probs(alpha, beta, gamma, lambda, x, delta)
  s  <- pr$sigma
  zu <- pr$z_up
  zd <- pr$z_down
  fu <- dnorm(zu)
  fd <- dnorm(zd)

  data.frame(
    x = x,
    # ── alpha ──────────────────────────────────────────────────────────────
    d_up_alpha   =  fu / s,
    d_down_alpha = -fd / s,
    d_imm_alpha  = (fd - fu) / s,   # note: (fd - fu), not (fu - fd)
    # ── beta ───────────────────────────────────────────────────────────────
    d_up_beta    =  x * fu / s,
    d_down_beta  = -x * fd / s,
    d_imm_beta   =  x * (fd - fu) / s,
    # ── sigma (= exp(gamma + lambda*x)) ────────────────────────────────────
    d_up_sigma   =  zu * fu / s,
    d_down_sigma = -zd * fd / s,
    d_imm_sigma  = (-zu * fu + zd * fd) / s,
    # ── x ──────────────────────────────────────────────────────────────────
    d_up_x   = (beta - 1) / s * fu,
    d_down_x = (1 - beta) / s * fd,
    d_imm_x  = (1 - beta) / s * (fu - fd)
  )
}
