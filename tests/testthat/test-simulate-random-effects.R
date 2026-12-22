# obj$simulate() with random recruitment deviations (#356): the densities that
# fill the simulated deviations come before the dynamics that use them.

# sigma_r = 1, so that the simulated deviations move the CPUE predictions by more
# than the observation error.
simulation_inputs <- function() {
  inputs <- opaka_inputs()
  inputs$parameters$log_sigma_r <- 0
  inputs
}

simulate_opaka <- function(random, seed = 1L, map = list()) {
  inputs <- simulation_inputs()
  inputs$map <- utils::modifyList(inputs$map, map)
  obj <- suppressMessages(opal_rtmb(opal_obj(inputs$data, inputs$parameters, inputs$map,
                                            random = random)))
  set.seed(seed)
  list(obj = obj, sim = obj$simulate())
}

# The fixed-effect model's report at the start values with the given deviations.
report_at <- function(deviations) {
  inputs <- simulation_inputs()
  parameters <- utils::modifyList(inputs$parameters, deviations)
  opaka_obj(inputs, parameters = parameters)$report()
}

test_that("a model with random rdev_y simulates, and the observations use the simulated deviations", {
  x <- simulate_opaka("rdev_y")
  sim <- x$sim
  inputs <- simulation_inputs()
  expect_length(sim$rdev_y, length(inputs$parameters$rdev_y))
  expect_true(all(is.finite(sim$rdev_y)))
  # Drawn from N(0, sigma_r), not left at the start values.
  expect_false(isTRUE(all.equal(as.numeric(sim$rdev_y), inputs$parameters$rdev_y)))
  expect_lt(abs(stats::sd(sim$rdev_y) - 1), 0.3)
  expect_true(all(is.finite(sim$cpue_log_obs)))
  expect_true(all(is.finite(sim$lf_obs_flat)))

  # The dynamics are those of the simulated deviations.
  at_sim <- report_at(list(rdev_y = as.numeric(sim$rdev_y)))
  expect_equal(sim$number_ysa, at_sim$number_ysa, tolerance = 1e-10)
  # So are the simulated CPUE observations: their standardised residuals are
  # N(0, 1) about the predictions at the simulated deviations only.
  residual_sd <- function(report) {
    stats::sd((sim$cpue_log_obs - log(report$cpue_pred)) / report$cpue_sigma)
  }
  expect_lt(abs(residual_sd(at_sim) - 1), 0.25)
  expect_gt(residual_sd(report_at(list())), 1.5)

  set.seed(1)
  expect_identical(x$obj$simulate(), sim)
  set.seed(2)
  other <- x$obj$simulate()
  expect_false(isTRUE(all.equal(other$rdev_y, sim$rdev_y)))
})

test_that("random init_rdev_a simulates, alone and with rdev_y", {
  for (random in list("init_rdev_a", c("rdev_y", "init_rdev_a"))) {
    sim <- simulate_opaka(random)$sim
    drawn <- lapply(sim[random], as.numeric)
    expect_true(all(is.finite(sim$cpue_log_obs)))
    expect_false(isTRUE(all.equal(drawn$init_rdev_a, opaka_inputs()$parameters$init_rdev_a)))
    expect_equal(sim$number_ysa, report_at(drawn)$number_ysa, tolerance = 1e-10)
  }
})

test_that("simulate() keeps the random deviations that the map fixes", {
  start <- simulation_inputs()$parameters
  fixed <- c(1:3, 70:74)
  level <- seq_along(start$rdev_y)
  level[fixed] <- NA
  some <- list(rdev_y = factor(level))
  x <- simulate_opaka("rdev_y", map = some)
  sim <- x$sim
  expect_identical(as.numeric(sim$rdev_y)[fixed], as.numeric(start$rdev_y)[fixed])
  expect_true(all(as.numeric(sim$rdev_y)[-fixed] != start$rdev_y[-fixed]))
  expect_lt(abs(stats::sd(sim$rdev_y[-fixed]) - 1), 0.3)
  at_sim <- report_at(list(rdev_y = as.numeric(sim$rdev_y)))
  expect_equal(sim$number_ysa, at_sim$number_ysa, tolerance = 1e-10)

  # The objective is that of the model built directly, without the fixed values.
  inputs <- simulation_inputs()
  direct <- opaka_obj(inputs, map = utils::modifyList(inputs$map, some), random = "rdev_y")
  p <- direct$env$last.par
  expect_identical(x$obj$env$f(p), direct$env$f(p))

  # A block that the map fixes entirely.
  none <- list(init_rdev_a = factor(rep(NA, length(start$init_rdev_a))))
  sim <- simulate_opaka(c("rdev_y", "init_rdev_a"), map = none)$sim
  expect_identical(as.numeric(sim$init_rdev_a), as.numeric(start$init_rdev_a))
  expect_equal(sim$number_ysa, report_at(list(rdev_y = as.numeric(sim$rdev_y)))$number_ysa,
               tolerance = 1e-10)
})
