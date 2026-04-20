# =============================================================================
# plot.R — ggplot2 visualisations reproducing the paper's figures
# =============================================================================
# Four main plot functions:
#   plot_mobility_theory()    — Figure 1 style: conditional distributions,
#                               45° line, immobility band, sideways densities
#   plot_mobility_probs()     — Panel A: smooth probability curves by group
#   plot_pointwise_effects()  — Panel B: counterfactual - observed per swap
#   plot_aggregated_effects() — Figure 3 style: bar chart of aggregate effects
# =============================================================================

# Internal colour palette (consistent across all plots)
.mob_colors <- c(up       = "#4575b4",
                 down     = "#d73027",
                 immobile = "#1a9850")

# Internal: build closed polygon data for a sideways normal slice
# Returns a data.frame with columns px, py, mobility (factor)
.density_segment_poly <- function(x0, mu0, sigma0, delta, scale) {
  y_lo  <- mu0 - 4.5 * sigma0
  y_hi  <- mu0 + 4.5 * sigma0
  y_pts <- seq(y_lo, y_hi, length.out = 600)
  dens  <- dnorm(y_pts, mu0, sigma0)

  thr_up   <- x0 + delta
  thr_down <- x0 - delta

  # Build closed polygon for one contiguous segment of y values
  .poly <- function(ys, ds) {
    if (length(ys) < 2) return(NULL)
    data.frame(
      px = c(x0, x0 + ds * scale, x0),
      py = c(ys[1], ys,              ys[length(ys)])
    )
  }

  # Helper: interpolate density at a threshold boundary
  .interp_d <- function(thr) {
    approx(y_pts, dens, thr, rule = 2)$y
  }

  out <- list()

  # ── UP region (y > thr_up) ────────────────────────────────────────────────
  idx <- which(y_pts > thr_up)
  if (length(idx) > 1) {
    ys <- c(thr_up,         y_pts[idx])
    ds <- c(.interp_d(thr_up), dens[idx])
    p  <- .poly(ys, ds)
    if (!is.null(p)) out[["up"]] <- cbind(p, mobility = "up")
  }

  # ── DOWN region (y < thr_down) ───────────────────────────────────────────
  idx <- which(y_pts < thr_down)
  if (length(idx) > 1) {
    ys <- c(y_pts[idx],    thr_down)
    ds <- c(dens[idx], .interp_d(thr_down))
    p  <- .poly(ys, ds)
    if (!is.null(p)) out[["down"]] <- cbind(p, mobility = "down")
  }

  # ── IMMOBILE region ───────────────────────────────────────────────────────
  idx <- which(y_pts >= thr_down & y_pts <= thr_up)
  if (length(idx) > 1) {
    ys <- c(thr_down,           y_pts[idx],    thr_up)
    ds <- c(.interp_d(thr_down), dens[idx], .interp_d(thr_up))
    p  <- .poly(ys, ds)
    if (!is.null(p)) out[["immobile"]] <- cbind(p, mobility = "immobile")
  }

  do.call(rbind, Filter(Negate(is.null), out))
}


#' Theory figure: structural components of income transmission
#'
#' Reproduces a Figure 1-style visualisation showing, for each group:
#' * the conditional mean line \eqn{\mu = \alpha + \beta x};
#' * the 45° perfect-reproduction diagonal;
#' * a green immobility band (\eqn{\pm\delta});
#' * sideways normal density curves at selected parental income values,
#'   shaded blue (upward), red (downward), and green (immobile).
#'
#' @param params_list Named list of parameter lists (one per group).  Each
#'   element must contain `alpha`, `beta`, `gamma`, `lambda`.
#' @param x_range     Numeric vector `c(min, max)` for the x-axis.
#'   Default `c(0, 5)`.
#' @param y_range     Numeric vector `c(min, max)` for the y-axis.  If `NULL`
#'   (default) it is set automatically.
#' @param delta       Immobility threshold (log scale). Default `log(1.15)`.
#' @param selected_x  Parental income values at which to draw conditional
#'   densities.  Default: 3 equally spaced values inside `x_range`.
#' @param dist_scale  Width of the sideways density curves as a fraction of
#'   the x-axis range.  Default `0.20`.
#' @param n_grid      Number of points for smooth lines. Default `200`.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' params_list <- list(
#'   "Group A" = list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10),
#'   "Group B" = list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
#' )
#' plot_mobility_theory(params_list)
#'
#' @export
plot_mobility_theory <- function(params_list,
                                 x_range    = c(0, 5),
                                 y_range    = NULL,
                                 delta      = log(1.15),
                                 selected_x = NULL,
                                 dist_scale = 0.20,
                                 n_grid     = 200) {

  if (is.null(names(params_list)))
    names(params_list) <- paste("Group", seq_along(params_list))

  x_seq <- seq(x_range[1], x_range[2], length.out = n_grid)

  if (is.null(selected_x))
    selected_x <- seq(x_range[1] + diff(x_range) * 0.15,
                      x_range[2] - diff(x_range) * 0.15,
                      length.out = 3)

  # ── Conditional mean lines ─────────────────────────────────────────────────
  mean_df <- do.call(rbind, lapply(names(params_list), function(nm) {
    p <- params_list[[nm]]
    data.frame(group = nm, x = x_seq,
               mu = p$alpha + p$beta * x_seq,
               stringsAsFactors = FALSE)
  }))

  # ── Y-axis range ───────────────────────────────────────────────────────────
  if (is.null(y_range)) {
    pad     <- diff(x_range) * 0.3
    y_range <- range(c(x_range, mean_df$mu)) + c(-pad, pad)
  }

  # ── Immobility band ────────────────────────────────────────────────────────
  band_df <- data.frame(x = x_seq,
                        ymin = x_seq - delta,
                        ymax = x_seq + delta)

  # ── Sideways density polygons ──────────────────────────────────────────────
  scale_val <- dist_scale * diff(x_range)

  poly_list <- list()
  for (nm in names(params_list)) {
    p <- params_list[[nm]]
    for (x0 in selected_x) {
      mu0    <- p$alpha + p$beta  * x0
      sigma0 <- exp(p$gamma + p$lambda * x0)
      # normalise scale by peak density
      peak   <- dnorm(mu0, mu0, sigma0)
      sc     <- scale_val / peak
      seg    <- .density_segment_poly(x0, mu0, sigma0, delta, sc)
      if (!is.null(seg) && nrow(seg) > 0) {
        seg$group     <- nm
        seg$x0        <- x0
        seg$poly_id   <- paste(nm, x0, seg$mobility, sep = "_")
        poly_list[[length(poly_list) + 1]] <- seg
      }
    }
  }
  poly_df <- do.call(rbind, poly_list)
  poly_df$mobility <- factor(poly_df$mobility,
                             levels = c("up", "immobile", "down"))

  ggplot2::ggplot() +
    # Immobility band
    ggplot2::geom_ribbon(
      data = band_df,
      ggplot2::aes(x = x, ymin = ymin, ymax = ymax),
      fill = "#1a9850", alpha = 0.12) +
    # 45° line
    ggplot2::geom_abline(slope = 1, intercept = 0,
                         linetype = "dashed", colour = "grey40", linewidth = 0.6) +
    # Conditional mean
    ggplot2::geom_line(
      data = mean_df,
      ggplot2::aes(x = x, y = mu, colour = group),
      linewidth = 1.1) +
    # Sideways density polygons
    ggplot2::geom_polygon(
      data = poly_df,
      ggplot2::aes(x = px, y = py,
                   fill = mobility,
                   group = poly_id),
      alpha = 0.75, colour = NA) +
    ggplot2::scale_fill_manual(
      values = .mob_colors,
      labels = c(up = "Upward", down = "Downward", immobile = "Immobile"),
      name   = "Mobility") +
    ggplot2::scale_colour_manual(
      values = .group_colors(length(params_list)),
      guide  = "none") +
    ggplot2::facet_wrap(~ group) +
    ggplot2::coord_cartesian(xlim = x_range, ylim = y_range) +
    ggplot2::labs(x = "Parental log-income (x)",
                  y = "Child log-income (y)") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   strip.text = ggplot2::element_text(face = "bold"))
}

# Internal: generate n distinct group colours
.group_colors <- function(n) {
  if (n == 1) return(c("black"))
  if (n == 2) return(c("#2166ac", "#d6604d"))
  grDevices::hcl.colors(n, palette = "Dark 2")
}


#' Plot observed mobility probabilities by parental income
#'
#' Displays smooth curves (or a stacked area chart) of the upward, downward,
#' and immobile mobility probabilities across parental log-income, for one or
#' more groups (Panel A style from the paper).
#'
#' @param params_list Named list of parameter lists.
#' @param x_range     Numeric vector `c(min, max)`. Default `c(0, 5)`.
#' @param delta       Immobility threshold. Default `log(1.15)`.
#' @param type        `"line"` (default) or `"area"` for a stacked area.
#' @param n_grid      Number of x values for smooth lines. Default `200`.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' params_list <- list(
#'   "Group A" = list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10),
#'   "Group B" = list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
#' )
#' plot_mobility_probs(params_list)
#' plot_mobility_probs(params_list, type = "area")
#'
#' @export
plot_mobility_probs <- function(params_list, x_range = c(0, 5),
                                delta = log(1.15), type = "line",
                                n_grid = 200) {
  if (is.null(names(params_list)))
    names(params_list) <- paste("Group", seq_along(params_list))

  x_seq <- seq(x_range[1], x_range[2], length.out = n_grid)

  df <- do.call(rbind, lapply(names(params_list), function(nm) {
    p  <- params_list[[nm]]
    pr <- mobility_probs(p$alpha, p$beta, p$gamma, p$lambda, x_seq, delta)
    data.frame(group = nm, x = x_seq,
               up = pr$p_up, down = pr$p_down, immobile = pr$p_imm,
               stringsAsFactors = FALSE)
  }))

  df_long <- tidyr::pivot_longer(
    df, cols = c("up", "down", "immobile"),
    names_to = "mobility", values_to = "prob")
  df_long$mobility <- factor(df_long$mobility,
                             levels = c("up", "immobile", "down"))

  g <- ggplot2::ggplot(df_long,
                       ggplot2::aes(x = x, y = prob,
                                    colour = mobility, fill = mobility))

  if (type == "area") {
    g <- g +
      ggplot2::geom_area(alpha = 0.55, position = "stack") +
      ggplot2::geom_line(position = "stack", linewidth = 0.4, alpha = 0.6)
  } else {
    g <- g + ggplot2::geom_line(linewidth = 1)
  }

  g +
    ggplot2::facet_wrap(~ group) +
    ggplot2::scale_colour_manual(
      values = .mob_colors,
      labels = c(up = "Upward", down = "Downward", immobile = "Immobile")) +
    ggplot2::scale_fill_manual(
      values = .mob_colors,
      labels = c(up = "Upward", down = "Downward", immobile = "Immobile")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x      = "Parental log-income (x)",
                  y      = "Probability",
                  colour = "Mobility type",
                  fill   = "Mobility type") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position  = "bottom",
                   strip.text       = ggplot2::element_text(face = "bold"))
}


#' Plot pointwise counterfactual effects (Panel B style)
#'
#' Displays the difference (counterfactual − observed) in each mobility
#' probability across parental log-income, for one or more parameter swaps and
#' groups.
#'
#' The input `effects_df` should be produced by calling [pointwise_effects()]
#' (possibly across multiple swaps and groups) and binding the results into a
#' single `data.frame`.  A `group` column is required if results from more than
#' one focal group are included.
#'
#' Optional columns `ci_lo` and `ci_hi` (on the same scale as `delta_*`) can
#' be included to add a shaded credible/confidence interval ribbon.
#'
#' @param effects_df `data.frame` with columns `x`, `swap`, `delta_up`,
#'   `delta_down`, `delta_imm`, and optionally `group`, `ci_lo`, `ci_hi`.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
#' x_grid   <- seq(0.1, 4.9, length.out = 120)
#'
#' effs <- do.call(rbind, lapply(c("alpha", "beta", "sigma"), function(sw) {
#'   cbind(group = "A",
#'         pointwise_effects(params_A, params_B, x_grid, swap = sw))
#' }))
#' plot_pointwise_effects(effs)
#'
#' @export
plot_pointwise_effects <- function(effects_df) {
  df <- effects_df
  has_group <- "group" %in% names(df)
  has_ci    <- all(c("ci_lo", "ci_hi") %in% names(df))

  df_long <- tidyr::pivot_longer(
    df,
    cols      = c("delta_up", "delta_down", "delta_imm"),
    names_to  = "mobility",
    values_to = "delta")

  df_long$mobility <- factor(df_long$mobility,
    levels = c("delta_up", "delta_imm", "delta_down"),
    labels = c("Upward",   "Immobile",  "Downward"))

  df_long$swap <- factor(df_long$swap,
    levels = c("alpha", "beta", "sigma"),
    labels = c("\u03b1 (floor)",
               "\u03b2 (persistence)",
               "\u03c3 (uncertainty)"))

  g <- ggplot2::ggplot(df_long,
                       ggplot2::aes(x = x, y = delta, colour = mobility)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey50", linewidth = 0.5) +
    ggplot2::geom_line(linewidth = 0.9)

  if (has_ci) {
    g <- g + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = ci_lo, ymax = ci_hi, fill = mobility),
      alpha = 0.20, colour = NA)
  }

  facet_form <- if (has_group) ggplot2::facet_grid(group ~ swap) else
    ggplot2::facet_wrap(~ swap)

  g + facet_form +
    ggplot2::scale_colour_manual(values = .mob_colors) +
    ggplot2::scale_fill_manual(values   = .mob_colors) +
    ggplot2::labs(x      = "Parental log-income (x)",
                  y      = "Counterfactual \u2212 Observed",
                  colour = "Mobility type",
                  fill   = "Mobility type") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position  = "bottom",
                   strip.text       = ggplot2::element_text(face = "bold"))
}


#' Plot population-level (aggregated) decomposition effects
#'
#' Displays the parental-income-weighted average counterfactual effects from
#' [decompose_mobility()] as a bar chart, with separate facets for each
#' mobility type (Figure 3 style).
#'
#' If the `data.frame` contains columns `ci_lo` and `ci_hi`, error bars are
#' added (useful for posterior summaries from the Bayesian model).
#'
#' @param decomp_df `data.frame` as returned by [decompose_mobility()], with
#'   columns `group`, `swap`, `delta_up`, `delta_down`, `delta_imm`.
#'   Optional columns `ci_lo`, `ci_hi` add error bars.
#' @param flip      Logical. If `TRUE` (default), horizontal bars.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' params_A <- list(alpha = 1.5, beta = 0.70, gamma =  0.7, lambda = -0.10)
#' params_B <- list(alpha = 2.5, beta = 0.35, gamma = -0.5, lambda =  0.10)
#' set.seed(1)
#' x_A <- runif(1000, 0, 5)
#' x_B <- runif(1000, 0, 5)
#'
#' decomp <- decompose_mobility(params_A, params_B, x_A, x_B)
#' plot_aggregated_effects(decomp)
#'
#' @export
plot_aggregated_effects <- function(decomp_df, flip = TRUE) {
  has_ci <- all(c("ci_lo", "ci_hi") %in% names(decomp_df))

  df_long <- tidyr::pivot_longer(
    decomp_df,
    cols      = c("delta_up", "delta_down", "delta_imm"),
    names_to  = "mobility",
    values_to = "delta")

  df_long$mobility <- factor(df_long$mobility,
    levels = c("delta_up", "delta_imm", "delta_down"),
    labels = c("Upward",   "Immobile",  "Downward"))

  df_long$swap <- factor(df_long$swap,
    levels = c("alpha",         "beta",           "sigma",         "composition"),
    labels = c("\u03b1\n(floor)", "\u03b2\n(persist.)",
               "\u03c3\n(uncert.)", "Composition"))

  g <- ggplot2::ggplot(df_long,
                       ggplot2::aes(x = swap, y = delta,
                                    fill = group)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.8),
                      width = 0.7, alpha = 0.85) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.5)

  if (has_ci) {
    g <- g + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = ci_lo, ymax = ci_hi, group = group),
      position = ggplot2::position_dodge(0.8),
      width = 0.25, linewidth = 0.6)
  }

  g +
    ggplot2::facet_wrap(~ mobility, scales = "free_y") +
    ggplot2::labs(x    = "Parameter swap",
                  y    = "Average counterfactual effect (p.p.)",
                  fill = "Focal group") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position  = "bottom",
                   strip.text       = ggplot2::element_text(face = "bold"),
                   axis.text.x      = ggplot2::element_text(size = 9))

  if (flip) g <- g + ggplot2::coord_flip()
  g
}
