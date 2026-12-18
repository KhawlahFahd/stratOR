# ==========================================================
# Conditional Odds Ratios for Logistic Regression Models
# ==========================================================

strat_or <- function(model,
                     exposure,
                     modifier,
                     values = NULL,
                     conf_level = 0.95) {

  # --------------------------------------------------------
  # 1. Validate inputs
  # --------------------------------------------------------

  if (!inherits(model, "glm")) {
    stop("model must be a fitted glm object.")
  }

  if (model$family$family != "binomial" ||
      model$family$link != "logit") {
    stop("model must be a binomial logistic regression model.")
  }

  if (!is.numeric(conf_level) ||
      length(conf_level) != 1 ||
      !is.finite(conf_level) ||
      conf_level <= 0 ||
      conf_level >= 1) {
    stop("conf_level must be a number between 0 and 1.")
  }

  # --------------------------------------------------------
  # 2. Extract model components
  # --------------------------------------------------------

  beta <- stats::coef(model)

  V <- stats::vcov(model)

  model_data <- stats::model.frame(model)

  model_terms <- stats::delete.response(
    stats::terms(model)
  )

  predictors <- all.vars(model_terms)

  if (!exposure %in% predictors) {
    stop("The exposure variable is not in the model.")
  }

  if (!modifier %in% predictors) {
    stop("The modifier variable is not in the model.")
  }

  if (exposure == modifier) {
    stop("Exposure and modifier must be different variables.")
  }

  if (!is.numeric(model_data[[exposure]]) ||
      !setequal(unique(model_data[[exposure]]), c(0, 1))) {
    stop("The exposure must be numeric and coded as 0 and 1.")
  }

  if (!is.numeric(model_data[[modifier]])) {
    stop("The modifier must be numeric in this version.")
  }

  # Check for the exposure-modifier interaction

  interaction_terms <- c(
    paste(exposure, modifier, sep = ":"),
    paste(modifier, exposure, sep = ":")
  )

  if (!any(interaction_terms %in%
           attr(model_terms, "term.labels"))) {
    stop("The model must include an exposure-modifier interaction.")
  }

  # --------------------------------------------------------
  # 3. Create comparison datasets
  # --------------------------------------------------------

  if (is.null(values)) {

    observed_values <- sort(unique(model_data[[modifier]]))

    if (length(observed_values) == 2) {
      values <- observed_values
    } else {
      stop("Specify values for the numeric modifier.")
    }

  }

  if (!is.numeric(values) ||
      length(values) == 0 ||
      any(!is.finite(values))) {
    stop("values must contain finite numeric values.")
  }

  data_0 <- model_data[
    rep(1, length(values)),
    ,
    drop = FALSE
  ]

  data_0[[exposure]] <- 0

  data_0[[modifier]] <- values

  data_1 <- data_0

  data_1[[exposure]] <- 1

  # --------------------------------------------------------
  # 4. Construct the contrast matrix
  # --------------------------------------------------------

  X_0 <- stats::model.matrix(
    model_terms,
    data = data_0,
    contrasts.arg = model$contrasts,
    xlev = model$xlevels
  )

  X_1 <- stats::model.matrix(
    model_terms,
    data = data_1,
    contrasts.arg = model$contrasts,
    xlev = model$xlevels
  )

  L <- X_1 - X_0

  L <- L[, names(beta), drop = FALSE]

  # --------------------------------------------------------
  # 5. Calculate conditional odds ratios and inference
  # --------------------------------------------------------

  log_or <- as.vector(L %*% beta)

  se <- as.vector(
    sqrt(diag(L %*% V %*% t(L)))
  )

  odds_ratio <- exp(log_or)

  alpha <- 1 - conf_level

  z_critical <- stats::qnorm(1 - alpha / 2)

  conf_low <- exp(log_or - z_critical * se)

  conf_high <- exp(log_or + z_critical * se)

  z_stat <- log_or / se

  p_value <- 2 * stats::pnorm(-abs(z_stat))

  # --------------------------------------------------------
  # 6. Construct and return results
  # --------------------------------------------------------

  results <- data.frame(

    modifier_value = values,

    contrast = rep("1 vs 0", length(values)),

    log_or = log_or,

    se = se,

    odds_ratio = odds_ratio,

    conf_low = conf_low,

    conf_high = conf_high,

    p_value = p_value

  )

  return(results)

}