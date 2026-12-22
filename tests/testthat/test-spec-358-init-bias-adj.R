# Spec tests of #358: an absent `init_bias_adj_a` means 1 for every age in
# get_initial_numbers() and opal_model(). Objects of the staged workflow use 0
# when the map fixes every initial deviation; if at least one is estimated,
# every age takes 1. Written from the issue, the accepted design and the
# ruling on stored fits only.

spec358_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

spec358_initial <- function(init_rdev_a = NULL, ...) {
  get_initial_numbers(B0 = 1000, h = 0.8, M_a = rep(0.2, 5),
                      spawning_potential_a = c(0, 0, 10, 20, 30),
                      init_rdev_a = init_rdev_a, sigma_r = 0.5, ...)
}

# opakapaka (all 44 initial deviations estimated) with `data$init_bias_adj_a`
# set to `vector`; NULL removes it.
spec358_opaka_data <- function(vector = NULL, data = opaka_inputs()$data) {
  data$init_bias_adj_a <- vector
  data
}

spec358_opaka <- function(vector = NULL, parameters = opaka_inputs()$parameters,
                          map = opaka_inputs()$map) {
  spec358_quiet(opal_obj(spec358_opaka_data(vector), parameters, map))
}

spec358_eval <- function(x) {
  object <- spec358_quiet(opal_rtmb(opal_build(x)))
  list(value = as.numeric(object$fn(object$par)), report = object$report())
}

spec358_expect_same <- function(a, b) {
  expect_equal(a$value, b$value, tolerance = 1e-10)
  expect_equal(a$report$number_ysa, b$report$number_ysa, tolerance = 1e-10)
}

# The small synthetic model with estimated initial deviations.
spec358_small <- function(vector = NULL, deviations = TRUE, free = TRUE,
                          random = character()) {
  data <- make_opal_fit_data()
  data$sel_fa_external <- matrix(1, data$n_fishery, data$n_age)
  data$cpue_data$value <- c(1.005, 0.995)
  data$init_bias_adj_a <- vector
  parameters <- make_opal_fit_parameters(data)
  parameters$log_h <- log(0.75)
  parameters$log_B0 <- 15
  if (deviations) parameters$init_rdev_a <- rep(0, data$n_age)
  map <- make_opal_fit_map(parameters)
  if (deviations) {
    map$init_rdev_a <- if (free) factor(seq_len(data$n_age)) else
      factor(rep(NA, data$n_age))
  }
  if ("init_rdev_a" %in% random) map$init_rdev_a <- NULL
  opal_obj(data, parameters, map, random = random)
}

# opal_check() with its messages of class opal_init_bias_adj_default.
spec358_check <- function(x) {
  said <- character()
  checked <- withCallingHandlers(
    spec358_quiet_warnings(opal_check(x)),
    message = function(m) {
      if (inherits(m, "opal_init_bias_adj_default")) {
        said <<- c(said, conditionMessage(m))
      }
      invokeRestart("muffleMessage")
    })
  record <- checked$validation$fit
  list(passes = record$passes, error = record$error, said = length(said) > 0L,
       text = said)
}

spec358_quiet_warnings <- function(expr) suppressWarnings(expr)

spec358_fit <- function(x) spec358_quiet(opal_fit(x, check = FALSE))

test_that("get_initial_numbers() takes an absent init_bias_adj_a as 1 (#358)", {
  dev <- c(0.1, -0.2, 0.5, 0, 0.3)
  absent <- spec358_initial(dev)
  expect_equal(absent, spec358_initial(dev, init_bias_adj_a = rep(1, 5)))
  base <- spec358_initial()
  expect_equal(absent$Ninit, base$Ninit * exp(dev - 0.5 * 0.5^2))
  expect_equal(absent$Ninit0, base$Ninit0 * exp(dev - 0.5 * 0.5^2))
  expect_equal(absent$R0, base$R0)
  # Zero deviations still carry the correction.
  expect_equal(spec358_initial(rep(0, 5))$Ninit, base$Ninit * exp(-0.5 * 0.5^2))
})

test_that("get_initial_numbers() uses a supplied init_bias_adj_a as given (#358)", {
  dev <- c(0.1, -0.2, 0.5, 0, 0.3)
  base <- spec358_initial()
  for (b in list(rep(0, 5), c(0, 0.25, 0.5, 0.75, 1), rep(0.869, 5))) {
    expect_equal(spec358_initial(dev, init_bias_adj_a = b)$Ninit,
                 base$Ninit * exp(dev - b * 0.5 * 0.5^2))
  }
})

test_that("an init_bias_adj_a without initial deviations has no effect (#358)", {
  expect_equal(spec358_initial(), spec358_initial(init_bias_adj_a = rep(1, 5)))
  absent <- spec358_eval(spec358_small(deviations = FALSE))
  ones <- spec358_eval(spec358_small(rep(1, 5), deviations = FALSE))
  zeros <- spec358_eval(spec358_small(rep(0, 5), deviations = FALSE))
  spec358_expect_same(absent, ones)
  spec358_expect_same(absent, zeros)
})

test_that("an absent bias_adj_y still means 1 for every step (#358)", {
  data <- opaka_inputs()$data
  one <- data
  one$bias_adj_y <- rep(1, data$n_year)
  data$bias_adj_y <- NULL
  inputs <- opaka_inputs()
  evaluate <- function(d) {
    spec358_eval(spec358_quiet(opal_obj(d, inputs$parameters, inputs$map)))
  }
  spec358_expect_same(evaluate(data), evaluate(one))
})

test_that("the model takes an absent init_bias_adj_a as 1 (#358)", {
  n_age <- opaka_inputs()$data$n_age
  absent <- spec358_eval(spec358_opaka())
  spec358_expect_same(absent, spec358_eval(spec358_opaka(rep(1, n_age))))
  zeros <- spec358_eval(spec358_opaka(rep(0, n_age)))
  expect_equal(absent$report$number_ysa[1, 1, ],
               zeros$report$number_ysa[1, 1, ] *
                 exp(-0.5 * zeros$report$sigma_r^2), tolerance = 1e-10)
})

test_that("a supplied map and parameters take an absent init_bias_adj_a as 1 (#358)", {
  inputs <- opaka_inputs()
  n_age <- inputs$data$n_age
  parameters <- inputs$parameters
  parameters$log_sigma_r <- log(0.8)
  parameters$init_rdev_a <- seq(-0.5, 0.5, length.out = n_age)
  map <- inputs$map
  map$init_rdev_a <- factor(c(1:10, rep(NA, n_age - 10L)))
  spec358_expect_same(
    spec358_eval(spec358_opaka(parameters = parameters, map = map)),
    spec358_eval(spec358_opaka(rep(1, n_age), parameters, map)))
})

test_that("random init_rdev_a takes an absent init_bias_adj_a as 1 (#358)", {
  evaluate <- function(vector) {
    spec358_eval(spec358_small(vector, random = "init_rdev_a"))$value
  }
  absent <- evaluate(NULL)
  expect_equal(absent, evaluate(rep(1, 5)), tolerance = 1e-8)
  expect_false(isTRUE(all.equal(absent, evaluate(rep(0, 5)), tolerance = 1e-8)))
})

test_that("removing init_bias_adj_a with opal_update() gives 1 (#358)", {
  n_age <- opaka_inputs()$data$n_age
  built <- spec358_quiet(opal_build(spec358_opaka(opaka_inputs()$data$init_bias_adj_a)))
  updated <- spec358_quiet(opal_update(built, data = spec358_opaka_data()))
  spec358_expect_same(spec358_eval(updated),
                      spec358_eval(spec358_opaka(rep(1, n_age))))
})

# opakapaka with every initial deviation fixed by the map, at nonzero values.
spec358_all_fixed <- function(vector = NULL) {
  inputs <- opaka_inputs()
  parameters <- inputs$parameters
  parameters$init_rdev_a <- seq(-0.5, 0.5, length.out = inputs$data$n_age)
  map <- inputs$map
  map$init_rdev_a <- factor(rep(NA, inputs$data$n_age))
  spec358_opaka(vector, parameters, map)
}

test_that("a staged object with every initial deviation fixed uses 0 (#358)", {
  n_age <- opaka_inputs()$data$n_age
  absent <- spec358_eval(spec358_all_fixed())
  spec358_expect_same(absent, spec358_eval(spec358_all_fixed(rep(0, n_age))))
  ones <- spec358_eval(spec358_all_fixed(rep(1, n_age)))
  expect_false(isTRUE(all.equal(absent$value, ones$value, tolerance = 1e-8)))
  # A supplied vector is still used as given.
  expect_equal(ones$report$number_ysa[1, 1, ],
               absent$report$number_ysa[1, 1, ] *
                 exp(-0.5 * absent$report$sigma_r^2), tolerance = 1e-10)
})

test_that("opal_model() itself takes it as 1 with every deviation fixed (#358)", {
  x <- spec358_all_fixed()
  n_age <- opaka_inputs()$data$n_age
  direct <- function(vector) {
    object <- opaka_obj(data = spec358_opaka_data(vector), parameters = x$parameters,
                        map = x$map)
    as.numeric(object$fn(object$par))
  }
  expect_equal(direct(NULL), direct(rep(1, n_age)), tolerance = 1e-10)
})

test_that("fixing every initial deviation with opal_update() gives 0 (#358)", {
  n_age <- opaka_inputs()$data$n_age
  built <- spec358_quiet(opal_build(spec358_opaka()))
  map <- built$map
  map$init_rdev_a <- factor(rep(NA, n_age))
  updated <- spec358_quiet(opal_update(built, map = map))
  zeros <- spec358_quiet(opal_update(updated, data = spec358_opaka_data(rep(0, n_age))))
  spec358_expect_same(spec358_eval(updated), spec358_eval(zeros))
})

# Reference value of upstream/dev b69f483b (R 4.6.2).
test_that("the bundled io_yft objective, deviations fixed, does not move (#358)", {
  expect_null(io_yft_data$init_bias_adj_a)
  data <- io_yft_data
  data$init_bias_adj_a <- rep(0, data$n_age)
  evaluate <- function(d) {
    spec358_eval(spec358_quiet(opal_obj(d, io_yft_parameters, io_yft_map)))
  }
  absent <- evaluate(io_yft_data)
  expect_equal(absent$value, 14920.5693623, tolerance = 1e-9)
  spec358_expect_same(absent, evaluate(data))
})

# A few optimiser iterations: enough to compare two paths, not to converge.
spec358_short <- list(n_passes = 1L, control = list(iter.max = 3), check = FALSE)

test_that("a phase holding every initial deviation does not switch it (#358)", {
  n_age <- opaka_inputs()$data$n_age
  first <- function(vector) {
    x <- spec358_quiet(opal_build(spec358_opaka(vector)))
    x <- spec358_quiet(opal_update(x, phases = opal_phases(x, init_rdev_a = 2)))
    x <- spec358_quiet(do.call(opal_fit, c(list(x), spec358_short)))
    x$fit$diagnostics$optimisation$phases[[1L]]
  }
  absent <- first(NULL)
  ones <- first(rep(1, n_age))
  zeros <- first(rep(0, n_age))
  expect_false(any(absent$active[names(absent$par) == "init_rdev_a"]))
  expect_equal(absent$objective, ones$objective, tolerance = 1e-10)
  expect_equal(absent$par, ones$par, tolerance = 1e-8)
  # The comparison can tell the two apart.
  expect_false(isTRUE(all.equal(absent$objective, zeros$objective,
                                tolerance = 1e-8)))
})

test_that("a profile holding the only estimated deviation does not switch it (#358)", {
  n_age <- opaka_inputs()$data$n_age
  map <- opaka_inputs()$map
  map$init_rdev_a <- factor(c(1, rep(NA, n_age - 1L)))
  profile <- function(vector) {
    x <- spec358_quiet(opal_build(spec358_opaka(vector, map = map)))
    object <- opal_rtmb(x)
    x <- spec358_quiet(opal_attach_fit(x, list(par = object$par,
      objective = object$fn(object$par), convergence = 0L), check = FALSE))
    at <- unname(object$par[names(object$par) == "init_rdev_a"])
    x <- spec358_quiet(opal_profile(x, "init_rdev_a", at, element = 1L,
      fit_args = spec358_short[c("n_passes", "control")]))
    opal_derived(x, "profile")$table
  }
  absent <- profile(NULL)
  ones <- profile(rep(1, n_age))
  zeros <- profile(rep(0, n_age))
  expect_identical(absent$error, NA_character_)
  expect_equal(absent$objective, ones$objective, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(absent$objective, zeros$objective,
                                tolerance = 1e-8)))
})

test_that("the stored bundled fits still rebuild and report (#358)", {
  for (file in c("opaka_quickstart_fit.rds", "io_yft_age_sf_fit.rds")) {
    x <- spec358_quiet(opal_read(system.file("extdata", file, package = "opal")))
    rep <- spec358_quiet(opal_report(x))
    expect_true(all(is.finite(rep$number_ysa)), info = file)
  }
})

test_that("opal_check() names an absent init_bias_adj_a, without failing for it (#358)", {
  absent <- spec358_check(spec358_fit(spec358_small()))
  given <- spec358_check(spec358_fit(spec358_small(rep(1, 5))))
  expect_null(absent$error)
  expect_true(absent$said)
  expect_match(absent$text, "init_bias_adj_a", fixed = TRUE)
  expect_false(given$said)
  expect_true(given$passes)
  expect_identical(absent$passes, given$passes)
})

test_that("opal_check() names it for random initial deviations too (#358)", {
  absent <- spec358_check(spec358_fit(spec358_small(random = "init_rdev_a")))
  given <- spec358_check(spec358_fit(spec358_small(rep(1, 5), random = "init_rdev_a")))
  expect_true(absent$said)
  expect_false(given$said)
  expect_identical(absent$passes, given$passes)
})

test_that("opal_check() is silent when no initial deviation is estimated (#358)", {
  for (x in list(spec358_small(deviations = FALSE), spec358_small(free = FALSE),
                 spec358_small(rep(1, 5), free = FALSE))) {
    result <- spec358_check(spec358_fit(x))
    expect_null(result$error)
    expect_false(result$said)
  }
})
