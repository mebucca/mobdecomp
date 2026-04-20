# =============================================================================
# counterfactual.R — parameter-swap decomposition (Section 5 of the paper)
# =============================================================================
# The decomposition proceeds in three steps:
#
#   1. counterfactual_probs()   — compute P(M^k | x) under a single swap
#   2. pointwise_effects()      — counterfactual minus observed at each x
#   3. aggregate_structural()   — weighted average over group g's x distribution
#      composition_effect()     — swap the x distribution, hold params fixed
#   4. decompose_mobility()     — full decomposition for both groups
# =============================================================================


#' Counterfactual mobility probabilities via a single parameter swap
#'
#' Replaces one structural parameter of the **focal** group `g` with the
#' corresponding value from a **comparison** group `g_bar`, while holding all
#' other parameters fixed at their group-`g` values.
#'
#' Available swaps:
#' * `"alpha"` — replace the income floor.
#' * `"beta"`  — replace the intergenerational persistence.
#' * `"sigma"` — replace both `gamma` and `lambda` (the full dispersion
#'   function).
#'
#' @param params_g    Named list with elements `alpha`, `beta`, `gamma`,
#'   `lambda` for the focal group.
#' @param params_gbar Named list with the same elements for the comparison
#'   group.
#' @param x           Numeric vector of parental log-income values.
#' @param delta       Immobility threshold (log scale). Default `log(1.15)`.
#' @param swap        Character. Which parameter to replace.
#'
#' @return `data.frame` with the same structure as [mobility_probs()], but
#'   computed under the counterfactual parameter set.
#'
#' @seealso [pointwise_effects()], [decompose_mobility()]
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.1)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.1)
#' x_grid   <- seq(0, 5, length.out = 50)
#'
#' # What would group A's mobility look like with group B's income floor?
#' cf <- counterfactual_probs(params_A, params_B, x_grid, swap = "alpha")
#' head(cf)
#'
#' @export
counterfactual_probs <- function(params_g, params_gbar, x,
                                 delta = log(1.15),
                                 swap  = c("alpha", "beta", "sigma")) {
  swap <- match.arg(swap)
  p    <- params_g                          # start with focal-group params
  if (swap == "alpha")  p$alpha  <- params_gbar$alpha
  if (swap == "beta")   p$beta   <- params_gbar$beta
  if (swap == "sigma") {
    p$gamma  <- params_gbar$gamma
    p$lambda <- params_gbar$lambda
  }
  mobility_probs(p$alpha, p$beta, p$gamma, p$lambda, x, delta)
}


#' Pointwise counterfactual effect of a parameter swap
#'
#' Returns the **difference** (counterfactual − observed) in each mobility
#' probability at every value of parental income `x`.
#'
#' @inheritParams counterfactual_probs
#'
#' @return `data.frame` with columns `x`, `swap`, `delta_up`, `delta_down`,
#'   `delta_imm`.  Positive values mean the counterfactual scenario increases
#'   that type of mobility.
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.1)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.1)
#' x_grid   <- seq(0, 5, length.out = 100)
#'
#' eff <- pointwise_effects(params_A, params_B, x_grid, swap = "alpha")
#' head(eff)
#'
#' @export
pointwise_effects <- function(params_g, params_gbar, x,
                              delta = log(1.15),
                              swap  = c("alpha", "beta", "sigma")) {
  swap <- match.arg(swap)
  obs  <- mobility_probs(params_g$alpha, params_g$beta,
                         params_g$gamma, params_g$lambda, x, delta)
  cf   <- counterfactual_probs(params_g, params_gbar, x, delta, swap)
  data.frame(
    x          = x,
    swap       = swap,
    delta_up   = cf$p_up   - obs$p_up,
    delta_down = cf$p_down - obs$p_down,
    delta_imm  = cf$p_imm  - obs$p_imm
  )
}


#' Population-level structural counterfactual effect (aggregation)
#'
#' Averages the pointwise effects from [pointwise_effects()] over the empirical
#' parental income distribution of the **focal** group (Equation 7 in the
#' paper).  This answers: *"On average, how would group g's mobility change if
#' it adopted parameter \eqn{\theta} from group \eqn{\bar{g}}, keeping
#' everything else constant?"*
#'
#' @param params_g    Parameters of the focal group.
#' @param params_gbar Parameters of the comparison group.
#' @param x_g         Empirical parental log-income vector for the focal group.
#'   Each observation contributes equally as a weight (i.e., the sample
#'   distribution of `x_g` serves as the weighting distribution).
#' @param delta       Immobility threshold. Default `log(1.15)`.
#' @param swap        Parameter to swap: `"alpha"`, `"beta"`, or `"sigma"`.
#'
#' @return Named numeric vector with elements `delta_up`, `delta_down`,
#'   `delta_imm` (average percentage-point changes).
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.1)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.1)
#' set.seed(1)
#' x_A <- runif(1000, 0, 5)
#'
#' aggregate_structural(params_A, params_B, x_A, swap = "alpha")
#'
#' @export
aggregate_structural <- function(params_g, params_gbar, x_g,
                                 delta = log(1.15),
                                 swap  = c("alpha", "beta", "sigma")) {
  swap <- match.arg(swap)
  pw   <- pointwise_effects(params_g, params_gbar, x_g, delta, swap)
  c(delta_up   = mean(pw$delta_up),
    delta_down = mean(pw$delta_down),
    delta_imm  = mean(pw$delta_imm))
}


#' Composition counterfactual effect
#'
#' Measures how aggregate mobility in group `g` would change if its
#' **parental income distribution** were replaced by that of group `g_bar`,
#' while **all structural parameters** of group `g` are held fixed
#' (Equation 8 in the paper).
#'
#' This isolates the purely mechanical contribution of differences in where
#' families are located in the parental income distribution, net of any
#' structural differences in the transmission process.
#'
#' @param params_g  Parameters of the focal group.
#' @param x_g       Empirical parental log-income vector for group `g`.
#' @param x_gbar    Empirical parental log-income vector for group `g_bar`.
#' @param delta     Immobility threshold. Default `log(1.15)`.
#'
#' @return Named numeric vector with elements `delta_up`, `delta_down`,
#'   `delta_imm`.
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.1)
#' set.seed(1)
#' x_A <- runif(500, 0, 5)
#' x_B <- runif(500, 1, 5)   # B has higher parental incomes on average
#'
#' composition_effect(params_A, x_A, x_B)
#'
#' @export
composition_effect <- function(params_g, x_g, x_gbar, delta = log(1.15)) {
  pr_own   <- mobility_probs(params_g$alpha, params_g$beta,
                             params_g$gamma, params_g$lambda, x_g,    delta)
  pr_other <- mobility_probs(params_g$alpha, params_g$beta,
                             params_g$gamma, params_g$lambda, x_gbar, delta)
  c(delta_up   = mean(pr_other$p_up)   - mean(pr_own$p_up),
    delta_down = mean(pr_other$p_down) - mean(pr_own$p_down),
    delta_imm  = mean(pr_other$p_imm)  - mean(pr_own$p_imm))
}


#' Full counterfactual decomposition of mobility differences
#'
#' Performs the complete parameter-swap decomposition of mobility differences
#' between two groups, covering all structural components (income floor `alpha`,
#' persistence `beta`, dispersion `sigma`) and the compositional component
#' (parental income distribution).
#'
#' For each swap, the function computes the **population-level average change**
#' in mobility probabilities that would result from replacing that parameter
#' (or distribution) in the focal group with the corresponding quantity from the
#' comparison group, holding all else fixed.
#'
#' @param params_A Named list of parameters for group A.
#' @param params_B Named list of parameters for group B.
#' @param x_A      Empirical parental log-income vector for group A.
#' @param x_B      Empirical parental log-income vector for group B.
#' @param delta    Immobility threshold. Default `log(1.15)`.
#' @param direction Character.  `"AtoB"` replaces A's parameters/distribution
#'   with B's; `"BtoA"` does the reverse; `"both"` (default) runs both
#'   directions.
#'
#' @return `data.frame` with columns `group` (focal group), `swap` (which
#'   parameter was replaced), `delta_up`, `delta_down`, `delta_imm`.
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
#' set.seed(42)
#' x_A <- runif(1000, 0, 5)
#' x_B <- runif(1000, 0, 5)
#'
#' decomp <- decompose_mobility(params_A, params_B, x_A, x_B)
#' print(decomp)
#'
#' @export
decompose_mobility <- function(params_A, params_B, x_A, x_B,
                               delta = log(1.15), direction = "both") {
  .row <- function(group, swap, vals) {
    data.frame(group = group, swap = swap,
               delta_up   = vals[["delta_up"]],
               delta_down = vals[["delta_down"]],
               delta_imm  = vals[["delta_imm"]],
               row.names  = NULL)
  }

  rows <- list()

  if (direction %in% c("AtoB", "both")) {
    for (sw in c("alpha", "beta", "sigma"))
      rows[[paste0("A_", sw)]] <- .row(
        "A", sw, aggregate_structural(params_A, params_B, x_A, delta, sw))
    rows[["A_composition"]] <- .row(
      "A", "composition", composition_effect(params_A, x_A, x_B, delta))
  }

  if (direction %in% c("BtoA", "both")) {
    for (sw in c("alpha", "beta", "sigma"))
      rows[[paste0("B_", sw)]] <- .row(
        "B", sw, aggregate_structural(params_B, params_A, x_B, delta, sw))
    rows[["B_composition"]] <- .row(
      "B", "composition", composition_effect(params_B, x_B, x_A, delta))
  }

  do.call(rbind, rows)
}
