#' Estimate conditional odds ratios from a logistic regression interaction
#'
#' Compare the odds of the modeled event between two exposure groups at each
#' level or requested value of an effect modifier. All rows use the same fit.
#'
#' @param model A converged, full-rank binomial logit model fitted with
#'   `stats::glm()`, retaining its model frame. Use untransformed predictor
#'   names and include the two-way exposure-by-modifier interaction.
#' @param exposure Name of a numeric 0/1 variable or a two-level factor.
#'   The comparison is 1 versus 0 or the second factor level versus the first.
#' @param modifier Name of a factor or numeric effect modifier.
#' @param values Optional modifier values in the desired order. Defaults to
#'   all factor levels or both observed numeric values for a binary modifier.
#'   Supply numeric values for a continuous modifier. Use a factor when
#'   numeric codes represent categories.
#' @param conf_level Confidence level strictly between 0 and 1. Default 0.95.
#'
#' @details The difference L between exposed and reference model matrix rows
#'   gives the log odds ratio L beta and variance L V L-transpose, where V is
#'   the coefficient covariance matrix. Intervals are pointwise Wald intervals.
#'   Other predictors can adjust the model but must not interact with the
#'   exposure. Precompute transformations before fitting. Offsets, aliased
#'   coefficients and additional exposure interactions are unsupported.
#'   Check the fit for separation and sparse cells before interpreting results.
#'
#' @return A data frame containing `modifier_value`, `contrast`, `log_or`,
#'   `se` (standard error of the log odds ratio), `odds_ratio`, `conf_low`,
#'   `conf_high`, and `p_value`. The two-sided Wald test in each row tests
#'   OR = 1 within that stratum. It does not test the interaction. The
#'   confidence level is kept in the `conf_level` attribute. Pass the result
#'   to [plot_strat_or()] to draw it.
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
#' strat_or(fit, "disorder", "employment")
#' strat_or(fit, "disorder", "employment", values = "Retired", conf_level = 0.90)
#'
#' ages <- data.frame(x = rep(0:1, 3), age = rep(c(30, 50, 70), each = 2),
#'                    events = c(24, 24, 24, 40, 24, 60))
#' fit_age <- glm(cbind(events, 120 - events) ~ x * age,
#'                family = binomial(), data = ages)
#' strat_or(fit_age, "x", "age", values = c(30, 40, 50, 60, 70))
#' @export
strat_or <- function(model, exposure, modifier, values = NULL, conf_level = 0.95) {
  # 1. Check the model and arguments before constructing comparisons.
  if (!inherits(model, "glm") || model$family$family != "binomial" ||
      model$family$link != "logit") {
    stop("Use a binomial logistic regression fitted with glm().")
  }
  if (!isTRUE(model$converged) || isTRUE(model$boundary)) {
    stop("The model did not converge to an interior solution. Check the fit.")
  }
  if (is.null(model$model) || !is.null(model$offset)) {
    stop("Refit with model = TRUE and without an offset.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be a single number strictly between 0 and 1.")
  }
  for (variable in list(exposure, modifier)) {
    if (!is.character(variable) || length(variable) != 1L ||
        is.na(variable) || !nzchar(variable)) {
      stop("Supply exposure and modifier as single, nonempty variable names.")
    }
  }
  if (exposure == modifier) {
    stop("Exposure and modifier must be different variables.")
  }

  # 2. Only the selected modifier may change the exposure comparison.
  model_data <- stats::model.frame(model)
  model_terms <- stats::delete.response(stats::terms(model))
  variables <- as.list(attr(model_terms, "variables"))[-1L]
  if (!all(vapply(variables, is.name, logical(1)))) {
    stop("Use plain predictor names. Compute transformations before fitting.")
  }
  predictors <- all.vars(model_terms)
  if (!all(c(exposure, modifier) %in% predictors)) {
    stop("Both exposure and modifier must be predictors in the model.")
  }
  factors <- attr(model_terms, "factors")
  rownames(factors) <- vapply(variables, as.character, character(1))
  involving_x <- factors[exposure, ] > 0 & attr(model_terms, "order") > 1
  if (!any(involving_x & factors[modifier, ] > 0 &
           attr(model_terms, "order") == 2)) {
    stop("Include the two-way exposure-by-modifier interaction.")
  }
  if (sum(involving_x) > 1L) {
    stop("Additional exposure interactions would change the requested comparison.")
  }
  beta <- stats::coef(model)
  if (any(!is.finite(beta)) || model$rank < length(beta)) {
    stop("The model is rank deficient. Check for empty cells or collinearity.")
  }
  V <- stats::vcov(model)[names(beta), names(beta), drop = FALSE]

  # 3. Choose the direction of comparison and the modifier values.
  x <- model_data[[exposure]]
  z <- model_data[[modifier]]
  if (is.factor(x) && nlevels(x) == 2L) {
    exposure_levels <- levels(x)
  } else if (is.numeric(x) && setequal(unique(x), c(0, 1))) {
    exposure_levels <- c(0, 1)
  } else {
    stop("Exposure must be a two-level factor or numeric 0/1.")
  }

  if (is.factor(z)) {
    if (is.null(values)) values <- levels(z)
    if (!is.atomic(values) || !is.null(dim(values)) || !length(values) ||
        anyNA(values) || !all(as.character(values) %in% levels(z))) {
      stop("Choose one or more observed modifier levels.")
    }
    values <- factor(as.character(values), levels = levels(z), ordered = is.ordered(z))
  } else if (is.numeric(z)) {
    observed <- sort(unique(z))
    if (is.null(values)) {
      if (length(observed) != 2L) {
        stop("Supply values for a continuous numeric modifier.")
      }
      values <- observed
    }
    if (!is.numeric(values) || !is.null(dim(values)) || !length(values) ||
        any(!is.finite(values))) {
      stop("Supply a nonempty vector of finite numeric values.")
    }
    if (length(observed) == 2L && !all(values %in% observed)) {
      stop("Choose observed values for a binary numeric modifier.")
    }
    if (any(values < min(observed) | values > max(observed))) {
      warning("Some values are outside the observed modifier range. These are extrapolations.")
    }
  } else {
    stop("Modifier must be a factor or numeric variable.")
  }

  # 4. Matched rows hold all other predictors fixed, so their terms cancel.
  data_0 <- model_data[rep(1L, length(values)), , drop = FALSE]
  data_0[[modifier]] <- values
  data_0[[exposure]][] <- exposure_levels[1L]
  data_1 <- data_0
  data_1[[exposure]][] <- exposure_levels[2L]

  X_0 <- stats::model.matrix(model_terms, data_0, contrasts.arg = model$contrasts,
                             xlev = model$xlevels)
  X_1 <- stats::model.matrix(model_terms, data_1, contrasts.arg = model$contrasts,
                             xlev = model$xlevels)
  L <- (X_1 - X_0)[, names(beta), drop = FALSE]

  # 5. Each row gives one log OR. Compute only the diagonal of L V t(L).
  log_or <- as.vector(L %*% beta)
  variance <- rowSums((L %*% V) * L)
  if (any(!is.finite(variance) | variance <= 0)) {
    stop("A contrast has invalid variance. Check model estimability.")
  }
  se <- unname(sqrt(variance))
  critical <- stats::qnorm((1 - conf_level) / 2, lower.tail = FALSE)

  # 6. Keep full precision for plotting, further calculations and tests.
  #    The confidence level is stored so plot_strat_or() can label intervals.
  out <- data.frame(
    modifier_value = unname(values),
    contrast = paste(exposure_levels[2L], "vs", exposure_levels[1L]),
    log_or = log_or,
    se = se,
    odds_ratio = exp(log_or),
    conf_low = exp(log_or - critical * se),
    conf_high = exp(log_or + critical * se),
    p_value = 2 * stats::pnorm(-abs(log_or / se))
  )
  attr(out, "conf_level") <- conf_level
  out
}
