#' Plot conditional odds ratios from `strat_or()`
#'
#' Draw the odds ratios and confidence intervals returned by [strat_or()].
#' A categorical modifier gives a forest plot with one row per level. A
#' continuous modifier gives a curve with a shaded confidence band. Odds
#' ratios are drawn on a log scale, so an OR of 2 and an OR of 0.5 sit the
#' same distance from the reference line at 1.
#'
#' @param x A data frame returned by [strat_or()].
#' @param type `"auto"` (default), `"forest"` or `"curve"`. Auto draws a
#'   forest plot for factor modifiers and numeric modifiers with at most two
#'   values, and a curve otherwise.
#' @param col Colour of the estimates and intervals.
#' @param ref_line Draw a dashed reference line at OR = 1? Default `TRUE`.
#' @param show_values Print "OR (lower, upper)" beside each row of a forest
#'   plot? Default `TRUE`. Ignored for curves.
#' @param digits Decimal places for printed values. Default 2.
#' @param xlab,ylab,main Axis labels and title. `NULL` chooses sensible
#'   defaults that include the confidence level.
#' @param ... Further graphical parameters passed to [graphics::plot()].
#'
#' @details For a curve, the band is drawn through the supplied modifier
#'   values, so pass a fine grid (for example `values = seq(30, 70, by = 1)`)
#'   to [strat_or()] for a smooth band. Intervals are pointwise: the band
#'   does not cover the whole curve simultaneously at the stated level.
#'
#' @return `x`, invisibly. The function is called for its plot.
#'
#' @examples
#' d <- data.frame(
#'   disorder = factor(rep(c("No", "Yes"), 3), levels = c("No", "Yes")),
#'   employment = factor(rep(c("Employed", "Unemployed", "Retired"), each = 2),
#'                       levels = c("Employed", "Unemployed", "Retired")),
#'   unmet = c(10, 25, 20, 50, 25, 40)
#' )
#' fit <- glm(cbind(unmet, 100 - unmet) ~ disorder * employment,
#'            family = binomial(), data = d)
#' plot_strat_or(strat_or(fit, "disorder", "employment"),
#'               ylab = "Employment status")
#'
#' ages <- data.frame(x = rep(0:1, 3), age = rep(c(30, 50, 70), each = 2),
#'                    events = c(24, 24, 24, 40, 24, 60))
#' fit_age <- glm(cbind(events, 120 - events) ~ x * age,
#'                family = binomial(), data = ages)
#' plot_strat_or(strat_or(fit_age, "x", "age", values = seq(30, 70, 1)),
#'               xlab = "Age (years)")
#' @export
plot_strat_or <- function(x, type = c("auto", "forest", "curve"),
                          col = "#006F71", ref_line = TRUE, show_values = TRUE,
                          digits = 2, xlab = NULL, ylab = NULL, main = NULL,
                          ...) {
  # 1. Check that x looks like strat_or() output.
  needed <- c("modifier_value", "contrast", "odds_ratio", "conf_low", "conf_high")
  if (!is.data.frame(x) || !all(needed %in% names(x)) || nrow(x) == 0L) {
    stop("x must be a nonempty data frame returned by strat_or().")
  }
  estimates <- c(x$odds_ratio, x$conf_low, x$conf_high)
  if (any(!is.finite(estimates) | estimates <= 0)) {
    stop("Odds ratios and confidence limits must be positive and finite.")
  }
  type <- match.arg(type)
  z <- x$modifier_value
  if (type == "auto") {
    type <- if (is.numeric(z) && length(unique(z)) > 2L) "curve" else "forest"
  }
  if (type == "curve" && !is.numeric(z)) {
    stop("A curve needs a numeric modifier. Use type = \"forest\".")
  }

  level <- attr(x, "conf_level")
  ci_label <- if (is.null(level)) "CI" else paste0(format(100 * level), "% CI")
  or_label <- paste0("Odds ratio, ", x$contrast[1L], " (", ci_label, ")")
  limits <- range(estimates, if (ref_line) 1)

  if (type == "forest") {
    # 2. Forest plot: first level at the top, OR on a log x-axis.
    n <- nrow(x)
    rows <- rev(seq_len(n))
    labels <- as.character(z)
    if (is.null(xlab)) xlab <- or_label
    if (is.null(ylab)) ylab <- ""

    old <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old))
    left <- max(4, 2.5 + 0.7 * max(nchar(labels)))
    right <- if (show_values) 10 else 2
    graphics::par(mar = c(5, left, if (is.null(main)) 2 else 4, right))

    graphics::plot(x$odds_ratio, rows, log = "x", xlim = limits,
                   ylim = c(0.5, n + 0.5), type = "n", yaxt = "n",
                   xlab = xlab, ylab = "", main = main, ...)
    graphics::axis(2, at = rows, labels = labels, las = 1, tick = FALSE)
    if (nzchar(ylab)) graphics::mtext(ylab, side = 2, line = left - 1.3)
    if (ref_line) graphics::abline(v = 1, lty = 2, col = "grey45")
    graphics::segments(x$conf_low, rows, x$conf_high, rows, col = col, lwd = 2)
    graphics::points(x$odds_ratio, rows, pch = 19, col = col, cex = 1.3)
    if (show_values) {
      fmt <- function(v) formatC(v, format = "f", digits = digits)
      text_values <- paste0(fmt(x$odds_ratio), " (", fmt(x$conf_low), ", ",
                            fmt(x$conf_high), ")")
      graphics::mtext(text_values, side = 4, at = rows, las = 1, line = 0.5,
                      adj = 0, cex = 0.85)
      graphics::mtext(paste0("OR (", ci_label, ")"), side = 4, at = n + 0.5,
                      las = 1, line = 0.5, adj = 0, cex = 0.85, font = 2)
    }
  } else {
    # 3. Curve: OR against the modifier with a pointwise confidence band.
    o <- order(z)
    z <- z[o]
    if (is.null(xlab)) xlab <- "Modifier value"
    if (is.null(ylab)) ylab <- or_label
    graphics::plot(z, x$odds_ratio[o], log = "y", ylim = limits, type = "n",
                   xlab = xlab, ylab = ylab, main = main, ...)
    band <- grDevices::adjustcolor(col, alpha.f = 0.2)
    graphics::polygon(c(z, rev(z)), c(x$conf_low[o], rev(x$conf_high[o])),
                      col = band, border = NA)
    if (ref_line) graphics::abline(h = 1, lty = 2, col = "grey45")
    graphics::lines(z, x$odds_ratio[o], col = col, lwd = 2)
    if (length(z) <= 15L) graphics::points(z, x$odds_ratio[o], pch = 19, col = col)
  }
  invisible(x)
}
