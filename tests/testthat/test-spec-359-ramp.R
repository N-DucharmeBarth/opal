# Spec tests for #359: methot_taylor_ramp() and opal_bias_adjust().

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

opaka_x <- function(data = opaka_inputs()$data, parameters = opaka_inputs()$parameters,
                    map = opaka_inputs()$map, ...) {
  quiet(opal_obj(data, parameters, map, ...))
}

polished <- function(x, ...) quiet(opal_fit(x, newton_steps = 5L, ...))

# The converged penalised opakapaka fit (its own ramp).
base_fit <- function() {
  if (is.null(.opal_test_cache$spec359_base)) {
    .opal_test_cache$spec359_base <- polished(opaka_x())
  }
  .opal_test_cache$spec359_base
}

# b = 1 everywhere: the penalised fit that #359 is about.
b_one_fit <- function() {
  if (is.null(.opal_test_cache$spec359_one)) {
    d <- opaka_inputs()$data
    d$bias_adj_y <- rep(1, d$n_year)
    d$init_bias_adj_a <- rep(1, d$n_age)
    .opal_test_cache$spec359_one <- polished(opaka_x(d))
  }
  .opal_test_cache$spec359_one
}

adjusted <- function(form) {
  key <- paste0("spec359_adjusted_", form)
  if (is.null(.opal_test_cache[[key]])) {
    .opal_test_cache[[key]] <- quiet(opal_bias_adjust(b_one_fit(), form = form, newton_steps = 5L))
  }
  .opal_test_cache[[key]]
}

B0_of <- function(x) opal_rtmb(x, fresh = TRUE)$report(x$fit$opt$par)$B0

# b = 1 - SE^2 / sigma_r^2 computed here from the inverse Hessian. `drop` are
# positions of the active parameters left out of the Hessian (at a bound).
independent <- function(fit, drop = integer()) {
  obj <- opal_rtmb(fit, fresh = TRUE)
  par <- fit$fit$opt$par
  H <- obj$he(par)
  keep <- setdiff(seq_along(par), drop)
  se <- rep(NA_real_, length(par))
  se[keep] <- sqrt(diag(solve(H[keep, keep])))
  sigma_r <- obj$report(par)$sigma_r
  b <- pmin(pmax(1 - se^2 / sigma_r^2, 0), 1)
  list(se_y = se[names(par) == "rdev_y"], b_y = b[names(par) == "rdev_y"],
       se_a = se[names(par) == "init_rdev_a"], b_a = b[names(par) == "init_rdev_a"],
       sigma_r = sigma_r, H = H)
}

test_that("methot_taylor_ramp() gives b_y from the inverse Hessian", {
  fit <- base_fit()
  expect_identical(fit$validation$fit$metrics$status, "converged")
  before <- fit
  out <- methot_taylor_ramp(fit)
  ref <- independent(fit)
  expect_true(all(c("b_y", "se_y", "b_a", "se_a", "sigma_r", "ramp", "ramp_y", "rmse") %in%
                    names(out)))
  expect_equal(unname(out$se_y), unname(ref$se_y), tolerance = 1e-6)
  expect_equal(unname(out$b_y), unname(ref$b_y), tolerance = 1e-6)
  expect_equal(unname(out$se_a), unname(ref$se_a), tolerance = 1e-6)
  expect_equal(unname(out$b_a), unname(ref$b_a), tolerance = 1e-6)
  expect_equal(unname(out$sigma_r), exp(opaka_inputs()$parameters$log_sigma_r))
  expect_length(out$b_y, opaka_inputs()$data$n_year)
  expect_length(out$b_a, opaka_inputs()$data$n_age)
  expect_identical(fit, before)
})

test_that("the ramp is a least-squares five-parameter ramp in model steps", {
  fit <- base_fit()
  set.seed(1)
  seed <- .Random.seed
  out <- methot_taylor_ramp(fit)
  expect_identical(.Random.seed, seed)
  years <- out$ramp$bias_years
  top <- out$ramp$max_bias_adj
  expect_length(years, 4L)
  expect_false(is.unsorted(years))
  expect_true(top >= 0 && top <= 1)
  steps <- seq_along(out$b_y)
  ramp <- function(years, top) get_bias_adj_vector(steps, TRUE, years, top)
  rmse <- function(r) sqrt(mean((r - out$b_y)^2))
  expect_equal(unname(out$ramp_y), ramp(years, top), tolerance = 1e-8)
  expect_equal(unname(out$rmse), rmse(out$ramp_y), tolerance = 1e-8)
  # No small change of one of the five numbers fits better.
  for (i in 1:4) {
    for (step in c(-0.5, 0.5)) {
      y <- years
      y[i] <- y[i] + step
      if (!is.unsorted(y)) expect_gte(rmse(ramp(y, top)), out$rmse - 1e-4)
    }
  }
  for (step in c(-0.01, 0.01)) {
    expect_gte(rmse(ramp(years, min(1, max(0, top + step)))), out$rmse - 1e-4)
  }
  # Nor do the model's own breakpoints (calendar years, step 1 = 1949).
  expect_lte(out$rmse, rmse(ramp(c(1931, 1974, 2021.88, 2022.43) - 1948, 0.869)) + 1e-6)
  again <- methot_taylor_ramp(fit)
  expect_identical(again$ramp, out$ramp)
})

test_that("an estimated sigma_R is used as fitted", {
  map <- opaka_inputs()$map
  map$log_sigma_r <- NULL
  fit <- polished(opaka_x(map = map))
  out <- methot_taylor_ramp(fit)
  ref <- independent(fit)
  expect_equal(unname(out$sigma_r), unname(exp(fit$fit$opt$par[["log_sigma_r"]])))
  expect_false(isTRUE(all.equal(unname(out$sigma_r), 0.52, tolerance = 0.01)))
  expect_equal(unname(out$b_y), unname(ref$b_y), tolerance = 1e-6)
})

test_that("deviations fixed by the map get b = 0 and no SE", {
  map <- opaka_inputs()$map
  y <- as.integer(map$rdev_y)
  y[c(3L, 20L)] <- NA
  map$rdev_y <- factor(y)
  a <- as.integer(map$init_rdev_a)
  a[5L] <- NA
  map$init_rdev_a <- factor(a)
  out <- methot_taylor_ramp(polished(opaka_x(map = map)))
  expect_length(out$b_y, 75L)
  expect_equal(unname(out$b_y[c(3L, 20L)]), c(0, 0))
  expect_true(all(is.na(out$se_y[c(3L, 20L)])))
  expect_equal(unname(out$ramp_y[c(3L, 20L)]), c(0, 0))
  expect_false(anyNA(out$se_y[-c(3L, 20L)]))
  expect_equal(unname(out$b_a[5L]), 0)
  expect_true(is.na(out$se_a[5L]))
  keep <- -c(3L, 20L)
  expect_equal(unname(out$rmse), sqrt(mean((out$ramp_y[keep] - out$b_y[keep])^2)),
               tolerance = 1e-8)
})

test_that("steps sharing a map level get the SE of the shared parameter", {
  map <- opaka_inputs()$map
  y <- as.integer(map$rdev_y)
  y[11L] <- y[10L]
  map$rdev_y <- factor(y)
  out <- methot_taylor_ramp(polished(opaka_x(map = map)))
  expect_length(out$b_y, 75L)
  expect_equal(unname(out$se_y[11L]), unname(out$se_y[10L]))
  expect_equal(unname(out$b_y[11L]), unname(out$b_y[10L]))
})

test_that("b_a and se_a are NULL without initial deviations", {
  p <- opaka_inputs()$parameters
  map <- opaka_inputs()$map
  p$init_rdev_a <- NULL
  map$init_rdev_a <- NULL
  fit <- polished(opaka_x(parameters = p, map = map))
  out <- methot_taylor_ramp(fit)
  expect_null(out$b_a)
  expect_null(out$se_a)
  expect_length(out$b_y, 75L)
})

# opakapaka with the upper bound of one active parameter set below the optimum
# of base_fit(); `start` edits the parameters so the start is inside it.
bounded_fit <- function(position, upper, start) {
  p <- start(opaka_inputs()$parameters)
  bounds <- get_bounds(opal_rtmb(quiet(opal_build(opaka_x()))), opaka_inputs()$parameters)
  bounds$upper[position] <- upper
  polished(opaka_x(parameters = p, bounds = bounds))
}

test_that("a parameter held at a bound is left out of the Hessian", {
  par <- base_fit()$fit$opt$par
  i <- which(names(par) == "log_B0")
  fit <- bounded_fit(i, par[[i]] - 0.05, function(p) {
    p$log_B0 <- par[[i]] - 0.051
    p
  })
  expect_identical(fit$validation$fit$metrics$status, "converged at bounds")
  out <- methot_taylor_ramp(fit)
  ref <- independent(fit, drop = i)
  full <- independent(fit)
  expect_gt(max(abs(ref$se_y - full$se_y)), 1e-4)
  expect_equal(unname(out$se_y), unname(ref$se_y), tolerance = 1e-6)
  expect_equal(unname(out$b_y), unname(ref$b_y), tolerance = 1e-6)
})

# base_fit()'s largest recruitment and initial deviation, each held below it.
deviation_bound_fit <- function() {
  if (is.null(.opal_test_cache$spec359_dev_bound)) {
    par <- base_fit()$fit$opt$par
    rec <- which(names(par) == "rdev_y")
    init <- which(names(par) == "init_rdev_a")
    j <- unname(which.max(par[rec]))
    k <- unname(which.max(par[init]))
    fit <- bounded_fit(c(rec[j], init[k]), c(par[rec][[j]], par[init][[k]]) / 2, function(p) {
      p$rdev_y[j] <- 0
      p$init_rdev_a[k] <- 0
      p
    })
    .opal_test_cache$spec359_dev_bound <- list(fit = fit, j = j, k = k,
                                               positions = c(rec[j], init[k]))
  }
  .opal_test_cache$spec359_dev_bound
}

test_that("a deviation at a bound is listed in at_bound and treated as fixed", {
  none <- methot_taylor_ramp(base_fit())$at_bound
  expect_identical(none$rdev_y, integer(0))
  expect_identical(none$init_rdev_a, integer(0))
  held <- deviation_bound_fit()
  j <- held$j
  k <- held$k
  expect_identical(held$fit$validation$fit$metrics$status, "converged at bounds")
  expect_setequal(held$fit$validation$fit$metrics$at_bounds$parameter,
                  c(sprintf("rdev_y[%d]", j), sprintf("init_rdev_a[%d]", k)))
  out <- methot_taylor_ramp(held$fit)
  ref <- independent(held$fit, drop = held$positions)
  expect_equal(as.integer(out$at_bound$rdev_y), j)
  expect_equal(as.integer(out$at_bound$init_rdev_a), k)
  expect_true(is.na(out$se_y[j]))
  expect_true(is.na(out$se_a[k]))
  expect_equal(unname(out$b_y[j]), 0)
  expect_equal(unname(out$b_a[k]), 0)
  expect_equal(unname(out$ramp_y[j]), 0)
  expect_equal(unname(out$se_y[-j]), unname(ref$se_y[-j]), tolerance = 1e-6)
  expect_equal(unname(out$se_a[-k]), unname(ref$se_a[-k]), tolerance = 1e-6)
  expect_equal(unname(out$rmse), sqrt(mean((out$ramp_y[-j] - out$b_y[-j])^2)), tolerance = 1e-8)
})

test_that("the provenance has at_bound", {
  held <- deviation_bound_fit()
  out <- quiet(opal_bias_adjust(held$fit, newton_steps = 5L))
  record <- out$fit$diagnostics$bias_adjustment
  expect_equal(as.integer(record$at_bound$rdev_y), held$j)
  expect_equal(as.integer(record$at_bound$init_rdev_a), held$k)
  expect_equal(unname(out$data$bias_adj_y[held$j]), 0)
  expect_equal(unname(out$data$init_bias_adj_a[held$k]), 0)
})

# Which refit the stored values come from is open (number of refits), so they
# are compared with the first fit's only roughly.
near <- function(object, expected) expect_lt(max(abs(unname(object) - unname(expected))), 0.1)

test_that("opal_bias_adjust() stores b_y, or the ramp, and refits", {
  first <- b_one_fit()
  before <- first
  taylor <- methot_taylor_ramp(first)
  for (form in c("values", "ramp")) {
    out <- adjusted(form)
    expect_s3_class(out, "opal_obj")
    expect_identical(out$validation$fit$metrics$status, "converged", info = form)
    near(out$data$bias_adj_y, if (form == "values") taylor$b_y else taylor$ramp_y)
    near(out$data$init_bias_adj_a, taylor$b_a)
    expect_identical(out$parameters, first$parameters)
    expect_identical(out$map, first$map)
    expect_identical(out$bounds, first$bounds)
    expect_identical(out$control, first$control)
    other <- setdiff(names(first$data), c("bias_adj_y", "init_bias_adj_a"))
    expect_identical(out$data[other], first$data[other])
  }
  expect_identical(first, before)
  # b = 1 overstates B0 in a penalised fit.
  expect_lt(B0_of(adjusted("values")), B0_of(first))
})

test_that("the default form is values", {
  out <- quiet(opal_bias_adjust(b_one_fit(), newton_steps = 5L))
  expect_identical(out$fit$diagnostics$bias_adjustment$form, "values")
  expect_equal(out$data$bias_adj_y, adjusted("values")$data$bias_adj_y)
  expect_equal(out$fit$opt$objective, adjusted("values")$fit$opt$objective)
})

test_that("the result records how the bias adjustment was made", {
  first <- b_one_fit()
  for (form in c("values", "ramp")) {
    out <- adjusted(form)
    record <- out$fit$diagnostics$bias_adjustment
    expect_true(all(c("form", "sigma_r", "bias_adj_y", "init_bias_adj_a", "se_y", "se_a",
                      "ramp", "rmse", "previous", "first", "max_change", "at_bound") %in%
                      names(record)))
    expect_identical(record$form, form)
    expect_equal(record$sigma_r, exp(opaka_inputs()$parameters$log_sigma_r))
    expect_equal(record$bias_adj_y, out$data$bias_adj_y)
    expect_equal(record$init_bias_adj_a, out$data$init_bias_adj_a)
    # The stored values are those of the stored SEs and ramp.
    b_of <- function(se) unname(pmin(pmax(1 - se^2 / record$sigma_r^2, 0), 1))
    ramp_y <- get_bias_adj_vector(seq_along(record$se_y), TRUE, record$ramp$bias_years,
                                  record$ramp$max_bias_adj)
    used <- if (form == "values") b_of(record$se_y) else ramp_y
    expect_equal(unname(record$bias_adj_y), used, tolerance = 1e-8, info = form)
    expect_equal(unname(record$init_bias_adj_a), b_of(record$se_a), tolerance = 1e-8,
                 info = form)
    expect_equal(record$rmse, sqrt(mean((ramp_y - b_of(record$se_y))^2)), tolerance = 1e-8)
    expect_equal(record$previous$bias_adj_y, first$data$bias_adj_y)
    expect_equal(record$previous$init_bias_adj_a, first$data$init_bias_adj_a)
    expect_equal(record$first$par, first$fit$opt$par)
    expect_equal(record$first$objective, first$fit$opt$objective)
    expect_equal(unname(record$first$B0), B0_of(first), tolerance = 1e-8)
  }
})

test_that("max_change compares the same form at the refit with the values used", {
  for (form in c("values", "ramp")) {
    out <- adjusted(form)
    record <- out$fit$diagnostics$bias_adjustment
    ref <- independent(out)
    at_refit <- if (form == "values") ref$b_y else methot_taylor_ramp(out)$ramp_y
    change <- max(abs(c(unname(at_refit) - unname(record$bias_adj_y),
                        unname(ref$b_a) - unname(record$init_bias_adj_a))))
    expect_equal(unname(record$max_change), change, tolerance = 1e-6, info = form)
  }
})

test_that("fixed initial deviations leave init_bias_adj_a as it was", {
  map <- opaka_inputs()$map
  map$init_rdev_a <- factor(rep(NA, 44L))
  first <- polished(opaka_x(map = map))
  out <- quiet(opal_bias_adjust(first, newton_steps = 5L))
  expect_identical(out$data$init_bias_adj_a, first$data$init_bias_adj_a)
  near(out$data$bias_adj_y, methot_taylor_ramp(first)$b_y)
})

test_that("opal_bias_adjust() drops old draws, keeps the setup record and passes `...` on", {
  cfg <- parameter_values(setup_legacy_config("opakapaka"), "recruitment_bias_adjustment",
                          init = 1)
  first <- polished(quiet(opal_obj(opal_setup(cfg))))
  expect_false(is.null(first$configuration$setup))
  first <- quiet(opal_mcmc(first, sampler = mock_opal_sampler, check = FALSE, chains = 2L))
  expect_false(is.null(first$mcmc))
  out <- quiet(opal_bias_adjust(first, check = FALSE))
  expect_null(out$mcmc)
  expect_null(out$validation$fit)
  expect_identical(out$configuration$setup, first$configuration$setup)
  expect_false(isTRUE(all.equal(out$data$bias_adj_y, first$data$bias_adj_y)))
})

test_that("a multistart fit can be adjusted", {
  x <- opaka_x()
  starts <- list(here = base_fit()$fit$opt$par)
  multi <- quiet(opal_multistart(x, starts, newton_steps = 5L))
  out <- quiet(opal_bias_adjust(multi$fit, newton_steps = 5L))
  near(out$data$bias_adj_y, methot_taylor_ramp(multi$fit)$b_y)
})

# Errors ---------------------------------------------------------------------------

both_refuse <- function(x, class) {
  expect_error(quiet(methot_taylor_ramp(x)), class = class)
  expect_error(quiet(opal_bias_adjust(x)), class = class)
}

test_that("something that is not a fitted opal_obj is refused", {
  both_refuse(list(), "opal_bias_adjust_argument")
  both_refuse(opaka_x(), "opal_bias_adjust_argument")
})

test_that("`start` and an unknown `form` are refused", {
  fit <- base_fit()
  expect_error(opal_bias_adjust(fit, start = fit$fit$opt$par),
               class = "opal_bias_adjust_argument")
  expect_error(opal_bias_adjust(fit, form = "both"), class = "opal_fn_option")
})

test_that("a fit with random effects is refused", {
  fit <- quiet(opal_fit(small_opal_object(random = TRUE)))
  expect_identical(fit$validation$fit$metrics$status, "converged")
  both_refuse(fit, "opal_bias_adjust_random")
})

test_that("a fit without estimated deviations is refused", {
  map <- opaka_inputs()$map
  map$rdev_y <- factor(rep(NA, 75L))
  map$init_rdev_a <- factor(rep(NA, 44L))
  both_refuse(polished(opaka_x(map = map)), "opal_bias_adjust_no_deviations")
})

test_that("a Hessian that is not positive definite is refused", {
  # Without priors, the dispersion of a fleet without compositions is flat.
  d <- opaka_inputs()$data
  d$priors <- NULL
  map <- opaka_inputs()$map
  map$log_lf_tau <- factor(c(NA, 1, NA))
  x <- quiet(opal_build(opaka_x(d, map = map)))
  start <- opal_rtmb(x)$par
  start[names(start) != "log_lf_tau"] <- polished(opaka_x(d))$fit$opt$par
  invisible(capture.output(fit <- quiet(opal_fit(x, start = start))))
  obj <- opal_rtmb(fit, fresh = TRUE)
  expect_true(all(obj$he(fit$fit$opt$par)[names(fit$fit$opt$par) == "log_lf_tau", ] == 0))
  expect_lt(fit$fit$diagnostics$optimisation$max_gradient_kkt, 1e-3)
  both_refuse(fit, "opal_bias_adjust_hessian")
})

test_that("a first fit that has not converged is refused", {
  fit <- quiet(opal_fit(opaka_x(), n_passes = 1L, control = list(iter.max = 3L, eval.max = 5L)))
  expect_gt(fit$fit$diagnostics$optimisation$max_gradient_kkt, 1e-3)
  expect_error(quiet(opal_bias_adjust(fit)), class = "opal_bias_adjust_not_converged")
  expect_error(quiet(methot_taylor_ramp(fit)), class = "opal_bias_adjust_not_converged")
})
