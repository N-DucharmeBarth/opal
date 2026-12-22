test_that("Initial Age Deviations correctly modify equilibrium without breaking R0", {
  M_a <- rep(0.2, 5)
  spawn_pot <- c(0, 0, 10, 20, 30)

  init_base <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot
  )

  init_test <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot,
    init_rdev_a = c(0, 0, 0.5, 0, 0),
    sigma_r = 0.5,
    init_bias_adj_a = rep(0.0, 5)
  )
  init_test_bias <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot,
    init_rdev_a = c(0, 0, 0.5, 0, 0),
    sigma_r = 0.5,
    init_bias_adj_a = c(0, 0, 1.0, 0, 0)
  )
  init_fixed_zero <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot,
    init_rdev_a = rep(0, 5),
    sigma_r = 0.5,
    init_bias_adj_a = rep(0, 5)
  )

  expect_equal(init_base$R0, init_test$R0)
  expect_equal(init_fixed_zero$Ninit, init_base$Ninit)
  expect_equal(init_fixed_zero$Ninit0, init_base$Ninit0)
  expect_equal(init_test$Ninit[3], init_base$Ninit[3] * exp(0.5))
  expect_equal(init_test$Ninit[c(1, 2, 4, 5)], init_base$Ninit[c(1, 2, 4, 5)])
  expect_equal(init_test_bias$Ninit[3], init_base$Ninit[3] * exp(0.5 - 1.0 * 0.5 * 0.5^2))
})

# The default of an absent init_bias_adj_a (#358) ---------------------------------------

test_that("get_initial_numbers() defaults to the bias adjustment of recruitment", {
  initial <- function(...) {
    get_initial_numbers(B0 = 1000, h = 0.8, M_a = rep(0.2, 5),
                        spawning_potential_a = c(0, 0, 10, 20, 30), sigma_r = 0.5, ...)
  }
  deviations <- c(0.1, 0, 0.5, -0.2, 0)
  expect_identical(initial(init_rdev_a = deviations),
                   initial(init_rdev_a = deviations, init_bias_adj_a = rep(1, 5)))
  default <- initial(init_rdev_a = rep(0, 5))
  expect_equal(default$Ninit, initial()$Ninit * exp(-0.5 * 0.5^2))
  expect_equal(default$Ninit0, initial()$Ninit0 * exp(-0.5 * 0.5^2))
})

# Opakapaka with init_bias_adj_a replaced (NULL removes it).
opaka_bias_obj <- function(bias, map = list(), random = character()) {
  inputs <- opaka_inputs()
  data <- inputs$data
  data$init_bias_adj_a <- bias
  opal_obj(data, inputs$parameters, utils::modifyList(inputs$map, map), random = random)
}

opaka_bias_start <- function(...) {
  obj <- suppressMessages(opal_rtmb(opaka_bias_obj(...)))
  as.numeric(obj$fn(obj$par))
}

test_that("a model that estimates initial deviations uses 1 when init_bias_adj_a is absent", {
  n_age <- opaka_inputs()$data$n_age
  expect_identical(opaka_bias_start(NULL), opaka_bias_start(rep(1, n_age)))
  expect_false(isTRUE(all.equal(opaka_bias_start(NULL), opaka_bias_start(rep(0, n_age)))))
  # Some estimated: still 1. A direct build uses the same default.
  some <- list(init_rdev_a = factor(c(1:10, rep(NA, n_age - 10L))))
  expect_identical(opaka_bias_start(NULL, some), opaka_bias_start(rep(1, n_age), some))
  direct <- opaka_obj(data = opaka_bias_obj(NULL)$data)
  expect_identical(as.numeric(direct$fn(direct$par)), opaka_bias_start(NULL))
})

test_that("a model that fixes every initial deviation keeps its equilibrium", {
  n_age <- opaka_inputs()$data$n_age
  fixed <- list(init_rdev_a = factor(rep(NA, n_age)))
  expect_identical(opaka_bias_start(NULL, fixed), opaka_bias_start(rep(0, n_age), fixed))
  # The bundled yellowfin model is such a model: 0.2.0 to 0.2.3 gave this value.
  expect_null(io_yft_data$init_bias_adj_a)
  obj <- suppressWarnings(suppressMessages(
    opal_rtmb(opal_obj(io_yft_data, io_yft_parameters, io_yft_map))))
  expect_equal(as.numeric(obj$fn(obj$par)), 14920.5693623, tolerance = 1e-10)
})

test_that("a profile of an initial deviation keeps the default of the profiled model", {
  # The only estimated level is the profiled one, so the profile's own map
  # fixes every deviation.
  data <- small_opal_object()$data
  x <- small_opal_object()
  parameters <- c(x$parameters, list(init_rdev_a = rep(0, data$n_age)))
  map <- c(x$map, list(init_rdev_a = factor(rep(1, data$n_age))))
  bounds <- list(lower = c(log_B0 = 13, init_rdev_a = -5), upper = c(log_B0 = 22, init_rdev_a = 5))
  fit <- suppressMessages(suppressWarnings(
    opal_fit(opal_obj(data, parameters, map, bounds = bounds), check = FALSE)))
  at <- which(names(fit$fit$opt$par) == "init_rdev_a")
  profile <- suppressMessages(suppressWarnings(
    opal_profile(fit, "init_rdev_a", unname(fit$fit$opt$par[at]))))
  result <- opal_derived(profile, "profile")
  expect_equal(result$table$objective, fit$fit$opt$objective, tolerance = 1e-6)
  expect_equal(opal_report(result$fits[[1L]])$number_ysa[1L, , ],
               opal_report(fit)$number_ysa[1L, , ], tolerance = 1e-4)
})

test_that("opal_check() says when estimated initial deviations use the default", {
  checked <- function(bias, map = list()) {
    x <- small_opal_object()
    n_age <- x$data$n_age
    data <- x$data
    data$init_bias_adj_a <- bias
    parameters <- c(x$parameters, list(init_rdev_a = rep(0, n_age)))
    n_free <- if (length(map)) 0L else n_age
    obj <- opal_obj(data, parameters, c(x$map, map), bounds = list(
      lower = c(13, rep(-5, n_free)), upper = c(22, rep(5, n_free))))
    suppressMessages(opal_fit(obj, check = FALSE))
  }
  n_age <- small_opal_object()$data$n_age
  notes <- function(fit) {
    found <- 0L
    x <- withCallingHandlers(opal_check(fit),
      opal_init_bias_adj_default = function(m) {
        found <<- found + 1L
        expect_match(conditionMessage(m), "rep(0, n_age)", fixed = TRUE)
        invokeRestart("muffleMessage")
      })
    list(n = found, passes = x$validation$fit$passes)
  }
  absent <- notes(checked(NULL))
  supplied <- notes(checked(rep(1, n_age)))
  expect_identical(absent$n, 1L)
  expect_identical(supplied$n, 0L)
  expect_true(absent$passes)
  expect_identical(absent$passes, supplied$passes)
  expect_identical(notes(checked(NULL, list(init_rdev_a = factor(rep(NA, n_age)))))$n, 0L)
  expect_identical(notes(suppressMessages(opal_fit(small_opal_object(), check = FALSE)))$n, 0L)
})

test_that("the default follows the model's own map in phases, multistarts, sampling and projections", {
  build <- function(bias, random = character()) {
    x <- small_opal_object(length(random) > 0L)
    n_age <- x$data$n_age
    data <- x$data
    data$init_bias_adj_a <- bias
    opal_obj(data, c(x$parameters, list(init_rdev_a = rep(0, n_age))), x$map,
             random = random, bounds = list(lower = c(13, rep(-5, n_age)),
                                            upper = c(22, rep(5, n_age))),
             # Phase 1 holds every initial deviation.
             phases = if (!length(random)) list(init_rdev_a = rep(2L, n_age)))
  }
  ones <- rep(1, small_opal_object()$data$n_age)
  fit <- function(...) suppressMessages(opal_fit(build(...), check = FALSE))
  absent <- fit(NULL)
  supplied <- fit(ones)
  phases <- function(x) lapply(x$fit$diagnostics$optimisation$phases, `[`,
                                c("objective", "par"))
  expect_length(phases(absent), 2L)
  expect_identical(phases(absent), phases(supplied))
  expect_identical(absent$fit$opt$par, supplied$fit$opt$par)

  multistart <- function(x) {
    par <- opal_rtmb(x)$par
    result <- suppressWarnings(suppressMessages(
      opal_multistart(x, list(a = par, b = par + 0.01), check = FALSE)))
    result$table$objective
  }
  expect_true(all(is.finite(multistart(absent))))
  expect_identical(multistart(absent), multistart(supplied))

  # Joint sampling builds its own objective from the fit; a projection of the
  # posterior starts from its reports.
  sampled <- function(bias) {
    objective <- NULL
    sampler <- function(obj, ...) {
      objective <<- as.numeric(obj$fn(obj$par))
      mock_opal_sampler(obj, ...)
    }
    x <- suppressMessages(opal_mcmc(fit(bias, "rdev_y"), sampler = sampler, chains = 2L,
                                    num_samples = 20L, seed = 41L, check = FALSE))
    set.seed(5)
    projected <- project_dynamics(x, uncertainty = "mcmc", n_proj = 2L, n_iter = 2L,
      rdev_y = matrix(0, 2, 2), catch_ysf = array(0, c(2, 1, 2)),
      sel_fya = project_selectivity(x, n_proj = 2, n_iter = 2))
    list(objective = objective, numbers = lapply(projected, `[[`, "number_ysa"))
  }
  absent <- sampled(NULL)
  supplied <- sampled(ones)
  expect_true(all(is.finite(unlist(absent))))
  expect_equal(absent, supplied, tolerance = 1e-8)
})
