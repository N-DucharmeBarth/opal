# Cases of the pre-pull-request review of #379.

# An imported model without recruitment bias adjustment rows (as the bundled
# imports without `bias_adj_y`).
no_bias_rows <- function() {
  cfg <- spec379_config()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "recruitment_bias_adjustment", ]
  cfg
}

objective <- function(cfg) spec379_build(cfg)$build$objective

test_that("without bias adjustment rows, fixing at 0 adds them and the setup call runs", {
  cfg <- no_bias_rows()
  r <- spec379_capture(parameter_values(cfg, "recruitment_deviation", init = 0,
                                        estimate = FALSE), "verb_bias_adjustment")
  expect_identical(r$n, 1L)
  expect_identical(spec379_b(r$value), rep(0, 6))
  expect_identical(spec379_capture(opal_setup(r$value), "setup_bias_adjustment_fixed")$n, 0L)
  # Fixed at 0 by a direct edit: the absent adjustment counts as 1.
  i <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$estimate[i] <- FALSE
  said <- spec379_capture(opal_setup(cfg), "setup_bias_adjustment_fixed")
  expect_identical(said$n, 1L)
  cfg2 <- spec379_run(spec379_calls(said$text), cfg)
  expect_identical(spec379_b(cfg2), rep(0, 6))
  expect_identical(spec379_capture(opal_setup(cfg2), "setup_bias_adjustment_fixed")$n, 0L)
})

test_that("a value given to deviations fixed at 0 gives the one-call result", {
  cfg <- spec379_config()
  one <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", init = 0.3,
                                        estimate = FALSE))
  two <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", estimate = FALSE))
  r <- spec379_capture(parameter_values(two, "recruitment_deviation", init = 0.3),
                       "verb_bias_adjustment")
  expect_identical(r$n, 1L)
  expect_identical(spec379_b(r$value), spec379_b(one))
  expect_identical(objective(r$value), objective(one))
  # A value that was already not 0 keeps its adjustment, also 0.
  kept <- spec379_quiet(parameter_values(r$value, "recruitment_bias_adjustment", init = 0))
  kept <- spec379_quiet(parameter_values(kept, "recruitment_deviation", init = 0.2))
  expect_identical(spec379_b(kept), rep(0, 6))
  # Initial ages fixed at 0 by initial_state(), then given a value.
  zero <- spec379_quiet(initial_state(cfg, deviations = TRUE))
  value <- spec379_quiet(parameter_values(zero, "initial_deviation", init = 0.3))
  direct <- spec379_quiet(initial_state(cfg, deviations = rep(0.3, 24)))
  expect_identical(spec379_b(value, "initial"), rep(1, 24))
  expect_identical(objective(value), objective(direct))
})

test_that("init_from() takes a fitted object's vector, not the default", {
  cfg <- spec379_quiet(parameter_values(spec379_config(), "recruitment_deviation",
                                        estimate = FALSE))
  fitted <- spec379_build(spec379_config())
  values <- fitted$parameters
  values$rdev_y <- c(0.3, -0.2, 0.1, 0.2, 0, 0)
  fitted$fit <- list(parameters = values)
  fitted$data$bias_adj_y <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1)
  value <- spec379_quiet(init_from(cfg, fitted))
  expect_identical(spec379_b(value), c(0.5, 0.6, 0.7, 0.8, 0, 0))
  # Without the rows the fit's vector cannot be placed: it is named.
  p <- cfg$parameters
  cfg$parameters <- p[p$parameter != "recruitment_bias_adjustment", ]
  r <- spec379_capture(init_from(cfg, fitted), "init_from_no_rows")
  expect_identical(r$n, 1L)
  expect_match(r$text, "bias_adj_y), steps 1-5", fixed = TRUE)
})

test_that("initial_f rows with their own bounds are named, not rewritten", {
  cfg <- spec379_quiet(initial_state(spec379_config(), initial_f = c(ll = 0.05)))
  cfg <- spec379_quiet(parameter_values(cfg, "initial_f", lower = 0.01, upper = 0.5))
  values <- list(log_init_F_f = log(c(0.1, 0.2, 0)))
  r <- spec379_capture(init_from(cfg, values), "init_from_no_rows")
  expect_identical(length(spec379_calls(r$text)), 0L)
  expect_match(r$text, "add rows to cfg$parameters for 'initial_f' (target 'ps'", fixed = TRUE)
  # An initial F of 0 has the effect of the value taken without a row.
  values$log_init_F_f <- log(c(0.05, 0, 0))
  expect_identical(spec379_capture(init_from(cfg, values), "init_from_no_rows")$n, 0L)
})

test_that("the messages use plain names and ranges", {
  cfg <- spec379_config()
  text <- spec379_capture(parameter_values(cfg, "selectivity", slot = "l50", init = 60),
                          "verb_prior_moved")$text
  expect_match(text, "default priors of", fixed = TRUE)
  expect_match(text, "slot 'l50'", fixed = TRUE)
  expect_no_match(text, "more")
  # A slot the logistic form does not read is not named.
  i <- cfg$parameters$parameter == "selectivity" & cfg$parameters$index > 2
  if (any(cfg$parameters$prior[i] != "none")) {
    unused <- spec379_capture(parameter_values(cfg, "selectivity", index = 3, init = 0.5),
                              "verb_prior_moved")
    expect_identical(unused$n, 0L)
  }
  ranges <- spec379_capture(parameter_values(cfg, "recruitment_deviation", estimate = FALSE,
                                             index = c(1:3, 5)), "verb_bias_adjustment")$text
  expect_match(ranges, "index = c(1:3, 5)", fixed = TRUE)
  small <- spec379_config(sigma_r = 0.05)
  i <- small$parameters$parameter == "recruitment_deviation"
  small$parameters$estimate[i] <- FALSE
  expect_match(spec379_capture(opal_setup(small), "setup_bias_adjustment_fixed")$text,
               "less than 1% lower", fixed = TRUE)
  growth <- spec379_config()
  p <- growth$parameters
  growth$parameters <- p[p$parameter != "growth_k", ]
  expect_match(spec379_capture(init_from(growth, list(log_k = log(0.3))),
                               "init_from_no_rows")$text, "growth (log_k)", fixed = TRUE)
})
