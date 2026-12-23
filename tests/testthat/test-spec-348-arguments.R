# Specification tests of #348: each argument of opal_estimates() refuses a
# wrong value by class, with a valid value next to it.

test_that("opal_estimates() checks `fit`, `cfg` and `sdreport`", {
  cfg <- spec348_config()
  obj <- spec348_obj(cfg)
  fit <- spec348_attach(obj)
  expect_error(opal_estimates(list()))
  expect_error(opal_estimates(obj), class = "opal_estimates_argument")
  for (bad in list(list(), "cfg", 1)) {
    expect_error(opal_estimates(fit, bad, sdreport = FALSE), class = "opal_estimates_argument")
  }
  for (bad in list("yes", TRUE, NA, 1, list())) {
    expect_error(opal_estimates(fit, sdreport = bad), class = "opal_estimates_argument",
                 info = deparse(bad))
  }
  expect_no_error(opal_estimates(fit, cfg, sdreport = FALSE))
  expect_no_error(opal_estimates(fit, spec348_quiet(opal_setup(cfg)), sdreport = FALSE))
  expect_no_error(opal_estimates(fit, sdreport = spec348_sdreport(fit)))
  other <- spec348_config(spec348_data(fleets = c("a", "b", "c")))
  expect_error(opal_estimates(fit, other, sdreport = FALSE), class = "opal_estimates_config")
})

test_that("an sdreport of another size is not read into the table", {
  cfg <- spec348_config()
  fit <- spec348_attach(spec348_obj(cfg))
  wrong <- spec348_sdreport(fit)
  wrong$par.fixed <- wrong$par.fixed[1:3]
  wrong$cov.fixed <- wrong$cov.fixed[1:3, 1:3]
  wrong$gradient.fixed <- wrong$gradient.fixed[, 1:3, drop = FALSE]
  e <- tryCatch(opal_estimates(fit, sdreport = wrong), error = function(e) e)
  expect_true(inherits(e, "opal_estimates_argument") || all(is.na(e$se)))
})

test_that("a cfg with other index or fleet names than the fit's record is refused", {
  cfg <- spec348_config()
  fit <- spec348_attach(spec348_obj(cfg))
  for (other in list(spec348_config(spec348_data(indices = c("other", "2"))),
                     spec348_config(spec348_data(fleets = c("Long line A", "other", "1"))))) {
    expect_error(opal_estimates(fit, other, sdreport = FALSE), class = "opal_estimates_config")
  }
  # A record without index names has nothing to compare them with.
  bare <- fit
  bare$configuration$setup$index_names <- NULL
  renamed <- spec348_config(spec348_data(indices = c("other", "2")))
  expect_no_error(opal_estimates(bare, renamed, sdreport = FALSE))
})
