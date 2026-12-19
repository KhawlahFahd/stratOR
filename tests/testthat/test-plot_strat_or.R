cells <- data.frame(
  x = factor(rep(c("No", "Yes"), 3), levels = c("No", "Yes")),
  group = factor(rep(c("Employed", "Unemployed", "Retired"), each = 2),
                 levels = c("Employed", "Unemployed", "Retired")),
  events = c(10, 25, 20, 50, 25, 40)
)
fit <- glm(cbind(events, 100 - events) ~ x * group, binomial(), data = cells)

ages <- data.frame(x = rep(0:1, 3), age = rep(c(30, 50, 70), each = 2),
                   y = c(24, 24, 24, 40, 24, 60))
fit_age <- glm(cbind(y, 120 - y) ~ x * age, binomial(), data = ages)

# Draw to a throwaway device so tests leave no files behind.
draw <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot_strat_or(...)
}

test_that("strat_or() records the confidence level for labelling", {
  expect_equal(attr(strat_or(fit, "x", "group"), "conf_level"), 0.95)
  expect_equal(attr(strat_or(fit, "x", "group", conf_level = 0.9), "conf_level"), 0.9)
})

test_that("factor modifiers draw a forest plot and return x invisibly", {
  out <- strat_or(fit, "x", "group")
  expect_invisible(draw(out))
  expect_identical(draw(out), out)
  expect_silent(draw(out, show_values = FALSE, ref_line = FALSE,
                     main = "Unmet need", ylab = "Employment"))
  expect_silent(draw(strat_or(fit, "x", "group", "Retired")))
})

test_that("continuous modifiers draw a curve, unsorted values included", {
  grid <- strat_or(fit_age, "x", "age", values = seq(30, 70, 1))
  expect_silent(draw(grid, xlab = "Age (years)"))
  expect_silent(draw(strat_or(fit_age, "x", "age", c(70, 30, 50))))
  expect_silent(draw(grid, type = "forest"))
})

test_that("a binary numeric modifier defaults to a forest plot", {
  d <- data.frame(x = rep(0:1, 2), z = rep(0:1, each = 2), y = c(10, 25, 20, 50))
  m <- glm(cbind(y, 100 - y) ~ x * z, binomial(), data = d)
  expect_silent(draw(strat_or(m, "x", "z")))
})

test_that("plot_strat_or() rejects input it cannot draw", {
  out <- strat_or(fit, "x", "group")
  expect_error(draw(out, type = "curve"), "numeric modifier")
  expect_error(draw(data.frame(a = 1)), "returned by strat_or")
  expect_error(draw(out[0, ]), "returned by strat_or")
  bad <- out
  bad$conf_high[1] <- Inf
  expect_error(draw(bad), "positive and finite")
  expect_error(draw(out, type = "bar"), "should be one of")
})
