# Specification tests of #348: legacy objects, fits stored before the change,
# the io_yft configuration, and speed without an sdreport.

legacy348 <- function() {
  suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                         package = "opal")))
}

test_that("a legacy fit has the same columns with engine names and engine values", {
  fit <- legacy348()
  par <- fit$fit$opt$par
  sdr <- spec348_sdreport(fit)
  e <- opal_estimates(fit, sdreport = sdr)
  expect_identical(names(e), spec348_columns)
  expect_identical(nrow(e), length(par))
  expect_identical(e$label, spec348_names(par))
  expect_identical(e$engine_name, spec348_names(par))
  for (column in c("quantity", "parameter", "version", "target", "group", "index", "slot",
                   "year", "step_in_year", "age", "unit", "origin")) {
    expect_true(all(is.na(e[[column]])), info = column)
  }
  expect_equal(e$estimate, unname(par))
  expect_equal(e$se, seq_along(par) / 100)
  expect_true(all(e$se_method == "direct"))
  expect_true(all(e$effect == "fixed"))
  expect_type(e$at_bound, "logical")
  none <- opal_estimates(fit, sdreport = FALSE)
  expect_true(all(is.na(none$se)) && all(is.na(none$se_method)))
})

test_that("a legacy fit with its configuration is named by the table keys", {
  fit <- legacy348()
  quick <- opaka_quickstart_inputs()
  cfg <- spec348_quiet(opal_from_legacy(quick$data, list(first_year = 1949, dt = 1),
                                        quick$parameters, quick$map))
  e <- opal_estimates(fit, cfg, sdreport = FALSE)
  expect_identical(nrow(e), length(fit$fit$opt$par))
  expect_identical(e$engine_name, spec348_names(fit$fit$opt$par))
  expect_identical(anyDuplicated(e$label), 0L)
  expect_true(all(c("B0", "fleet_1:l50", "fleet_3:peak") %in% e$label))
  i <- match(spec348_key(e), spec348_key(cfg$parameters))
  expect_false(anyNA(i))
  expect_identical(e$origin, cfg$parameters$origin[i])
  expect_equal(e$estimate[e$label == "B0"], unname(exp(fit$fit$opt$par[["log_B0"]])))
  dev <- e[e$parameter == "recruitment_deviation", ]
  if (nrow(dev)) expect_identical(dev$label, sprintf("recruitment_deviation[%d]", as.integer(dev$year)))
})

test_that("summary() and opal_compare() of a legacy fit keep the engine names", {
  fit <- legacy348()
  s <- summary(fit)
  expect_identical(s$at_bounds_labelled, s$at_bounds)
  runtime <- spec348_quiet(opal:::.opal_refit_runtime(fit))
  opt <- fit$fit$opt
  opt$par[["log_B0"]] <- opt$par[["log_B0"]] + 0.05
  opt$objective <- as.numeric(runtime$fn(opt$par))
  other <- spec348_quiet(opal_attach_fit(fit, opt, check = FALSE))
  cmp <- spec348_quiet(opal_compare(a = fit, b = other, parameters = TRUE))
  expect_identical(cmp$largest_diff, c(NA_character_, "log_B0"))
  expect_identical(cmp$largest_diff_label, c(NA_character_, NA_character_))
})

test_that("a legacy at-bounds warning keeps the engine name alone", {
  fit <- legacy348()
  runtime <- spec348_quiet(opal:::.opal_refit_runtime(fit))
  k <- match("log_B0", spec348_names(fit$fit$opt$par))
  upper <- fit$bounds$upper
  lower <- fit$bounds$lower
  # Move B0 and hold it at the bound its gradient points out of.
  start <- fit$fit$opt$par
  start[k] <- start[k] + 0.1
  g <- as.vector(runtime$gr(start))
  stopifnot(is.finite(g[k]), g[k] != 0)
  side <- if (g[k] < 0) "upper" else "lower"
  if (side == "upper") upper[k] <- start[k] else lower[k] <- start[k]
  parameters <- fit$fit$parameters
  parameters$log_B0 <- unname(start[k])
  obj <- spec348_quiet(opal_build(spec348_quiet(
    opal_update(fit, parameters = parameters, bounds = list(lower = lower, upper = upper)))))
  runtime <- spec348_quiet(opal:::.opal_refit_runtime(obj))
  opt <- list(par = start, objective = as.numeric(runtime$fn(start)), convergence = 0L,
              message = "spec")
  new <- spec348_quiet(opal_attach_fit(obj, opt, check = FALSE))
  w <- character()
  new <- withCallingHandlers(suppressMessages(opal_check(new, "fit")), warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  })
  expect_match(w[grepl("at bounds", w)], paste0(": log_B0 at its ", side, " bound"), fixed = TRUE)
  at <- new$validation$fit$metrics$at_bounds
  expect_true("log_B0" %in% at$parameter)
  expect_identical(at$label, at$parameter)
  e <- opal_estimates(new, sdreport = FALSE)
  expect_setequal(e$engine_name[which(e$at_bound)], at$parameter)
})

test_that("a configured fit stored before the change is named from its record", {
  cfg <- spec348_config()
  fit <- spec348_attach(spec348_obj(cfg))
  # The record as opal wrote it before #348.
  before <- c("first_year", "dt", "year_start_month", "seasons", "fleets", "fleet_labels",
              "index_names", "count_units", "mass_units", "sel_versions", "length_units",
              "b0_origin", "b0_init")
  old <- fit
  old$configuration$setup <- old$configuration$setup[before]
  e <- opal_estimates(old, sdreport = FALSE)
  expect_identical(e$label[e$parameter == "catchability"], paste0(spec348_indices, ":catchability"))
  expect_true(all(c("B0", "Long line A:l50", "recruitment_deviation[2001, step 1]") %in% e$label))
  expect_true(all(is.na(e$origin)))
  with_cfg <- opal_estimates(old, cfg, sdreport = FALSE)
  expect_identical(with_cfg$label, e$label)
  expect_identical(with_cfg$origin,
                   cfg$parameters$origin[match(spec348_key(with_cfg), spec348_key(cfg$parameters))])
})

test_that("stored blocks without catchability version names are numbered in table order", {
  cfg <- spec348_quiet(vary(spec348_config(), "catchability", "CPUE north", by_blocks(2003)))
  fit <- spec348_attach(spec348_obj(cfg))
  fit$configuration$setup <- fit$configuration$setup[c(
    "first_year", "dt", "year_start_month", "seasons", "fleets", "fleet_labels", "index_names",
    "count_units", "mass_units", "sel_versions", "length_units", "b0_origin", "b0_init")]
  e <- opal_estimates(fit, sdreport = FALSE)
  expect_identical(anyDuplicated(e$label), 0L)
  expect_identical(e$label[e$parameter == "catchability"],
                   c("CPUE north:catchability (1)", "CPUE north:catchability (2)",
                     "2:catchability"))
})

test_that("what the record gains is small and not part of the identity", {
  obj <- spec348_obj(spec348_config())
  expect_lt(as.numeric(utils::object.size(obj$configuration$setup)), 20000)
  bare <- obj
  bare$configuration$setup <- NULL
  expect_identical(opal:::.opal_obj_identity(bare)$target, obj$identity$target)
})

test_that("io_yft (configured): every estimate is named, without evaluating the model", {
  cfg <- io_yft_part1_direct_config()
  obj <- spec348_quiet(opal_obj(opal_setup_quiet(cfg)))
  fit <- spec348_unevaluated(obj)
  testthat::local_mocked_bindings(
    opal_rtmb = function(...) stop("the model was evaluated"),
    opal_report = function(...) stop("the model was evaluated"))
  testthat::local_mocked_bindings(
    MakeADFun = function(...) stop("the model was evaluated"),
    sdreport = function(...) stop("an sdreport was computed"), .package = "RTMB")
  e <- opal_estimates(fit, sdreport = FALSE)
  expect_identical(nrow(e), length(fit$fit$opt$par))
  expect_identical(nrow(e), sum(cfg$parameters$estimate))
  expect_identical(anyDuplicated(e$label), 0L)
  expect_true(all(c("B0", "llcpue:catchability", "fishing_ll_1:length_comp_theta",
                    "fishing_ll_1:l50", "recruitment_deviation[1, step 1]") %in% e$label))
  init <- cfg$parameters$init[match(spec348_key(e), spec348_key(cfg$parameters))]
  expect_equal(e$estimate, init, tolerance = 1e-9)
  # An unchecked fit and no sdreport: no gradient, so no answer.
  expect_identical(e$at_bound, rep(NA, nrow(e)))
  s <- summary(fit)
  out <- utils::capture.output(print(s))
  expect_lt(sum(grepl("recruitment_deviation[", out, fixed = TRUE)), 20L)
})
