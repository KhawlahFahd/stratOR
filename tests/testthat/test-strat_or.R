# Six synthetic exposure-by-employment cells, each containing 100 people.
cells <- data.frame(
  x = factor(rep(c("No", "Yes"), 3), levels = c("No", "Yes")),
  group = factor(rep(c("Employed", "Unemployed", "Retired"), each = 2),
                 levels = c("Employed", "Unemployed", "Retired")),
  events = c(10, 25, 20, 50, 25, 40)
)
fit <- glm(cbind(events, 100 - events) ~ x * group, binomial(), data = cells)

test_that("the three ORs and log-scale SEs agree with cell counts", {
  out <- strat_or(fit, "x", "group")
  expect_named(out, c("modifier_value", "contrast", "log_or", "se",
                      "odds_ratio", "conf_low", "conf_high", "p_value"))
  expect_equal(out$odds_ratio, c(3, 4, 2), tolerance = 1e-6)
  expect_equal(out$log_or, log(c(3, 4, 2)), tolerance = 1e-6)
  expect_identical(as.character(out$modifier_value), levels(cells$group))
  expect_true(all(out$contrast == "Yes vs No"))
  # For a 2 x 2 table, variance of the log OR is the sum of reciprocal counts.
  se <- sqrt(c(1/10 + 1/90 + 1/25 + 1/75,
               1/20 + 1/80 + 1/50 + 1/50,
               1/25 + 1/75 + 1/40 + 1/60))
  expect_equal(out$se, se, tolerance = 1e-5)
})

test_that("selected groups preserve order, including a single requested level", {
  selected <- strat_or(fit, "x", "group", c("Retired", "Employed"))
  expect_equal(as.character(selected$modifier_value), c("Retired", "Employed"))
  expect_equal(selected$odds_ratio, c(2, 3), tolerance = 1e-6)
  one <- strat_or(fit, "x", "group", "Unemployed")
  expect_equal(one$odds_ratio, 4, tolerance = 1e-6)
  expect_true(is.factor(one$modifier_value))
})

test_that("reversing the exposure inverts estimates and swaps interval limits", {
  rev_data <- cells
  rev_data$x <- relevel(rev_data$x, "Yes")
  rev_fit <- glm(cbind(events, 100 - events) ~ group * x, binomial(), data = rev_data)
  a <- strat_or(fit, "x", "group")
  b <- strat_or(rev_fit, "x", "group")
  expect_true(all(b$contrast == "No vs Yes"))
  expect_equal(b$odds_ratio, 1 / a$odds_ratio)
  expect_equal(b$conf_low, 1 / a$conf_high)
  expect_equal(b$conf_high, 1 / a$conf_low)
  expect_equal(b$p_value, a$p_value)
})

test_that("numeric binary coding and swapped formula order agree", {
  d <- data.frame(x = rep(0:1, 2), z = rep(0:1, each = 2), y = c(10, 25, 20, 50))
  m1 <- glm(cbind(y, 100 - y) ~ x * z, binomial(), data = d)
  m2 <- glm(cbind(y, 100 - y) ~ z * x, binomial(), data = d)
  a <- strat_or(m1, "x", "z")
  expect_equal(a, strat_or(m2, "x", "z"))
  expect_equal(a$odds_ratio, c(3, 4), tolerance = 1e-6)
  expect_equal(a$modifier_value, c(0, 1))
  expect_true(all(a$contrast == "1 vs 0"))
  expect_error(strat_or(m1, "x", "z", 2), "binary numeric")
})

test_that("a continuous modifier interpolates on the log-odds-ratio scale", {
  d <- data.frame(x = rep(0:1, 3), age = rep(c(30, 50, 70), each = 2),
                  y = c(24, 24, 24, 40, 24, 60))
  m <- glm(cbind(y, 120 - y) ~ x * age, binomial(), data = d)
  ages <- c(30, 40, 50, 60, 70)
  out <- strat_or(m, "x", "age", ages)
  expect_equal(out$odds_ratio, 2^((ages - 30) / 20), tolerance = 1e-6)
  v <- vcov(m)
  se <- sqrt(v["x", "x"] + ages^2 * v["x:age", "x:age"] +
             2 * ages * v["x", "x:age"])
  expect_equal(out$se, se)
  expect_equal(out$conf_low, exp(out$log_or - qnorm(0.975) * se))
  expect_equal(out$conf_high, exp(out$log_or + qnorm(0.975) * se))
  expect_equal(out$p_value, 2 * pnorm(-abs(out$log_or / se)))
  expect_error(strat_or(m, "x", "age"), "Supply values")
  expect_error(strat_or(m, "x", "age", c(50, NA)), "finite numeric")
  expect_warning(strat_or(m, "x", "age", 75), "extrapolations")
})

test_that("changing confidence level affects only interval bounds", {
  a <- strat_or(fit, "x", "group")
  b <- strat_or(fit, "x", "group", conf_level = 0.90)
  expect_true(all(b$conf_low > a$conf_low & b$conf_high < a$conf_high))
  expect_equal(a$odds_ratio, b$odds_ratio)
  expect_equal(a$p_value, b$p_value)
})

test_that("an additive covariate cancels from the contrast", {
  d <- rbind(transform(cells, site = 0, events = events - 2),
             transform(cells, site = 1, events = events + 4))
  m <- glm(cbind(events, 100 - events) ~ site + x * group, binomial(), data = d)
  out <- strat_or(m, "x", "group")
  # Refitting with one group at a time as the reference gives its log OR directly.
  for (i in seq_along(levels(d$group))) {
    d$g <- relevel(d$group, ref = levels(d$group)[i])
    ref <- glm(cbind(events, 100 - events) ~ site + x * g, binomial(), data = d)
    expect_equal(out$log_or[i], coef(ref)[["xYes"]], tolerance = 1e-6)
    expect_equal(out$se[i], sqrt(vcov(ref)["xYes", "xYes"]), tolerance = 1e-6)
  }
  extra <- update(m, . ~ . + site:x)
  expect_error(strat_or(extra, "x", "group"), "Additional exposure")
})

test_that("unsupported inputs give useful errors", {
  expect_error(strat_or(lm(events ~ x * group, cells), "x", "group"), "binomial")
  probit <- update(fit, family = binomial(link = "probit"))
  expect_error(strat_or(probit, "x", "group"), "binomial")
  expect_error(strat_or(fit, "missing", "group"), "predictors")
  expect_error(strat_or(fit, "x", "x"), "different")
  expect_error(strat_or(fit, "x", "group", "Unknown"), "levels")
  expect_error(strat_or(fit, "x", "group", conf_level = 1), "conf_level")
  expect_error(strat_or(fit, "group", "x"), "two-level")
  expect_error(strat_or(update(fit, . ~ x + group), "x", "group"), "interaction")
  sparse <- update(fit, data = cells[-1, ])
  expect_error(strat_or(sparse, "x", "group"), "rank deficient")
})
