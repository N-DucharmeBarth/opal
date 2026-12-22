# Spec tests of #356: opal_rtmb(x)$simulate() with random recruitment or
# initial-age deviations. Written from the issue and the accepted design only.

spec356_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The opakapaka quickstart object; `log_sigma_r` is fixed by the bundled map.
spec356_opaka <- function(random = character(), sigma_r = NULL, map = NULL,
                          parameters = NULL) {
  inputs <- opaka_inputs()
  if (is.null(parameters)) parameters <- inputs$parameters
  if (!is.null(sigma_r)) parameters$log_sigma_r <- log(sigma_r)
  if (is.null(map)) map <- inputs$map
  spec356_quiet(opal_obj(inputs$data, parameters, map, random = random))
}

spec356_runtime <- function(x) spec356_quiet(opal_rtmb(opal_build(x)))

spec356_sim <- function(object, seed = 1L, ...) {
  set.seed(seed)
  object$simulate(...)
}

# The recruitment deviations that the reported numbers at age were built with
# (one season a step, Beverton-Holt with the lognormal correction).
spec356_implied_rdev <- function(rep, bias_adj_y) {
  n <- length(bias_adj_y)
  s <- rep$spawning_biomass_y[-1L]
  log(rep$number_ysa[-1L, 1L, 1L] / (rep$alpha * s / (rep$beta + s))) +
    bias_adj_y[seq_len(n)] * 0.5 * rep$sigma_r^2
}

spec356_z2 <- function(obs, pred, sigma) mean(((obs - log(pred)) / sigma)^2)

test_that("an opakapaka model with random rdev_y simulates (#356)", {
  inputs <- opaka_inputs()
  object <- spec356_runtime(spec356_opaka("rdev_y"))
  sim <- spec356_sim(object)
  expect_length(sim$rdev_y, length(inputs$parameters$rdev_y))
  expect_true(all(is.finite(sim$rdev_y)))
  expect_gt(sd(sim$rdev_y), 0)
  expect_length(sim$cpue_log_obs, nrow(inputs$data$cpue_data))
  expect_true(all(is.finite(sim$cpue_log_obs)))
  expect_length(sim$lf_obs_flat, length(inputs$data$lf_obs_flat))
  expect_true(all(is.finite(sim$lf_obs_flat)))
  again <- spec356_sim(object)
  expect_identical(again$rdev_y, sim$rdev_y)
  expect_identical(again$cpue_log_obs, sim$cpue_log_obs)
  other <- spec356_sim(object, seed = 2L)
  expect_false(isTRUE(all.equal(other$rdev_y, sim$rdev_y)))
})

test_that("simulated dynamics and observations follow the simulated rdev_y (#356)", {
  inputs <- opaka_inputs()
  object <- spec356_runtime(spec356_opaka("rdev_y", sigma_r = 1))
  start <- object$report()
  sim <- spec356_sim(object)
  expect_equal(spec356_implied_rdev(sim, inputs$data$bias_adj_y),
               as.numeric(sim$rdev_y), tolerance = 1e-8)
  # The observations belong to the simulated deviations, not to the start.
  near <- spec356_z2(sim$cpue_log_obs, sim$cpue_pred, sim$cpue_sigma)
  far <- spec356_z2(sim$cpue_log_obs, start$cpue_pred, start$cpue_sigma)
  expect_lt(near, 2)
  expect_gt(far, 2 * near)
})

test_that("an opakapaka model with random init_rdev_a simulates and follows it (#356)", {
  inputs <- opaka_inputs()
  object <- spec356_runtime(spec356_opaka("init_rdev_a", sigma_r = 1))
  start <- object$report()
  sim <- spec356_sim(object)
  expect_length(sim$init_rdev_a, inputs$data$n_age)
  expect_true(all(is.finite(sim$init_rdev_a)))
  expect_gt(sd(sim$init_rdev_a), 0)
  expect_equal(log(sim$number_ysa[1L, 1L, ] / start$number_ysa[1L, 1L, ]),
               as.numeric(sim$init_rdev_a) - inputs$parameters$init_rdev_a,
               tolerance = 1e-8)
  expect_true(all(is.finite(sim$cpue_log_obs)))
  expect_lt(spec356_z2(sim$cpue_log_obs, sim$cpue_pred, sim$cpue_sigma), 2)
})

test_that("rdev_y and init_rdev_a random together simulate and are followed (#356)", {
  inputs <- opaka_inputs()
  object <- spec356_runtime(spec356_opaka(c("rdev_y", "init_rdev_a"), sigma_r = 1))
  start <- object$report()
  sim <- spec356_sim(object)
  expect_equal(spec356_implied_rdev(sim, inputs$data$bias_adj_y),
               as.numeric(sim$rdev_y), tolerance = 1e-8)
  expect_equal(log(sim$number_ysa[1L, 1L, ] / start$number_ysa[1L, 1L, ]),
               as.numeric(sim$init_rdev_a) - inputs$parameters$init_rdev_a,
               tolerance = 1e-8)
  expect_lt(spec356_z2(sim$cpue_log_obs, sim$cpue_pred, sim$cpue_sigma), 2)
})

# opakapaka with rdev_y random and elements 1-10 fixed by the map at 0.3.
spec356_held <- 1:10

spec356_partial <- function(sigma_r = NULL) {
  inputs <- opaka_inputs()
  parameters <- inputs$parameters
  parameters$rdev_y[spec356_held] <- 0.3
  map <- inputs$map
  levels <- seq_along(parameters$rdev_y)
  levels[spec356_held] <- NA
  map$rdev_y <- factor(levels)
  spec356_opaka("rdev_y", sigma_r = sigma_r, map = map, parameters = parameters)
}

test_that("random rdev_y with a supplied map and parameters simulates (#356)", {
  inputs <- opaka_inputs()
  sim <- spec356_sim(spec356_runtime(spec356_partial(sigma_r = 1)))
  implied <- spec356_implied_rdev(sim, inputs$data$bias_adj_y)
  expect_gt(sd(implied[-spec356_held]), 0.5)
  expect_lt(spec356_z2(sim$cpue_log_obs, sim$cpue_pred, sim$cpue_sigma), 2)
})

# Kept on its own: it may prove impossible without changing the objective.
test_that("simulate() leaves map-fixed rdev_y elements at their values (#356)", {
  inputs <- opaka_inputs()
  sim <- spec356_sim(spec356_runtime(spec356_partial(sigma_r = 1)))
  implied <- spec356_implied_rdev(sim, inputs$data$bias_adj_y)
  expect_equal(implied[spec356_held], rep(0.3, length(spec356_held)),
               tolerance = 1e-8)
})

test_that("random effects set by opal_update() simulate (#356)", {
  inputs <- opaka_inputs()
  fixed <- spec356_quiet(opal_build(spec356_opaka()))
  x <- spec356_quiet(opal_update(fixed, random = "rdev_y"))
  sim <- spec356_sim(spec356_runtime(x))
  expect_length(sim$rdev_y, length(inputs$parameters$rdev_y))
  expect_equal(spec356_implied_rdev(sim, inputs$data$bias_adj_y),
               as.numeric(sim$rdev_y), tolerance = 1e-8)
})

test_that("a fitted random-effect object simulates, with and without `par` (#356)", {
  x <- spec356_quiet(opal_fit(small_opal_object(TRUE)))
  object <- opal_rtmb(x)
  expect_true("log_B0" %in% names(x$fit$opt$par))
  for (sim in list(spec356_sim(object),
                   spec356_sim(object, par = object$env$last.par.best))) {
    expect_length(sim$rdev_y, x$data$n_year)
    expect_true(all(is.finite(sim$rdev_y)))
    expect_true(all(is.finite(sim$cpue_log_obs)))
    expect_equal(spec356_implied_rdev(sim, rep(1, x$data$n_year)),
                 as.numeric(sim$rdev_y), tolerance = 1e-8)
  }
})

test_that("the bundled io_yft model with random deviations simulates (#356)", {
  # A few deviations are free, to keep the random-effect Hessian small.
  map <- io_yft_map
  n <- length(io_yft_parameters$rdev_y)
  free <- (n - 27L):(n - 20L)
  levels <- rep(NA_integer_, n)
  levels[free] <- seq_along(free)
  map$rdev_y <- factor(levels)
  object <- spec356_runtime(spec356_quiet(opal_obj(
    io_yft_data, io_yft_parameters, map, random = "rdev_y")))
  sim <- spec356_sim(object)
  expect_true(all(is.finite(sim$rdev_y)))
  expect_true(all(is.finite(sim$cpue_log_obs)))
  expect_true(all(is.finite(sim$lf_obs_flat)))
})

# Reference values of upstream/dev b69f483b (R 4.6.2).
test_that("random-effect objectives and gradients do not change (#356)", {
  expected <- list(
    rdev_y = c(67414.9878790062, 32713.1938083301),
    init_rdev_a = c(67618.3395796653, 34577.4211263869))
  for (random in names(expected)) {
    object <- spec356_runtime(spec356_opaka(random))
    value <- as.numeric(object$fn(object$par))
    gradient <- as.numeric(object$gr(object$par))
    expect_equal(c(value, sum(abs(gradient))), expected[[random]],
                 tolerance = 1e-6, info = random)
  }
  # With elements fixed by the map (their density still counts).
  object <- spec356_runtime(spec356_partial())
  expect_equal(c(as.numeric(object$fn(object$par)), sum(abs(object$gr(object$par)))),
               c(67450.3961180945, 32618.8050258086), tolerance = 1e-6)
})

test_that("the fixed-effect objective, gradient and simulation do not change (#356)", {
  inputs <- opaka_inputs()
  object <- opaka_obj(inputs)
  expect_equal(c(as.numeric(object$fn(object$par)), sum(abs(object$gr(object$par)))),
               c(67665.4722335359, 35440.6185663685), tolerance = 1e-8)
  sim <- spec356_sim(object, seed = 42L)
  expect_equal(c(sum(sim$cpue_log_obs), sum(sim$cpue_log_obs^2),
                 sum(sim$lf_obs_flat * seq_along(sim$lf_obs_flat))),
               c(-324.966995262416, 1329.653020494147, 9162904), tolerance = 1e-10)
})
