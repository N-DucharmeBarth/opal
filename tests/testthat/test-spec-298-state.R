# Spec tests of opal #298, part 1 (design.md section 9): versions, biology,
# parameters, options, the length grid rule and the growth errors.
# Written from dev/ENGINE-SPEC.md, dev/CONFIG-SPEC.md and the accepted design,
# not from the builder. Expected values are worked out by hand in the comments,
# except in the tests marked "as 0.2.0".

s298_quiet <- function(x) suppressMessages(suppressWarnings(x))

s298_bins <- function(fleet, year, count, type = "length") {
  data.frame(fleet = fleet, type = type, year = year, bin_lower = c(10, 20, 30, 40),
             bin_upper = c(20, 30, 40, 50), count = count)
}

# Three model years, two fisheries (catch in t) and a survey with one index
# (numbers); a length composition of the survey and of the longline each year.
s298_data <- function() {
  s298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "seine", "survey"),
                        type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", "numbers")),
    catch = data.frame(fleet = rep(c("longline", "seine"), each = 3), year = rep(2001:2003, 2),
                       value = c(10, 20, 30, 5, 6, 7), units = "t"),
    indices = data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = c(1, 2, 4),
                         sd_log = 0.2, units = "numbers"),
    compositions = rbind(
      s298_bins("survey", 2001, c(20, 30, 50, 0)), s298_bins("survey", 2002, c(25, 25, 25, 25)),
      s298_bins("survey", 2003, c(10, 40, 40, 10)), s298_bins("longline", 2001, c(10, 20, 30, 40)),
      s298_bins("longline", 2002, c(0, 50, 25, 25)), s298_bins("longline", 2003, c(5, 5, 80, 10)))))
}

s298_bio <- function(..., n_age = 5) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(Linf = 40, k = 0.2, t0 = 0), growth_cv = c(0.1, 0.1),
    maturity = c(age_50 = 2, age_95 = 3), length_weight = c(a = 1e-5, b = 3), steepness = 0.8,
    n_age = n_age), list(...), keep.null = TRUE)
  do.call(biology, args)
}

# Length grid 10-50 by 10: mids 15, 25, 35, 45 (mean 30, SD sqrt(500 / 3)).
s298_config <- function(dt = 1, preset = "legacy", bio = s298_bio(), data = s298_data(),
                        grid = c(start = 10, width = 10, count = 4)) {
  s298_quiet(opal_config(data, dt = dt, preset = preset, catch_method = "harvest_rate",
                         biology = bio, length_bins = grid))
}

# The engine inputs of a configuration that opal_setup() accepts.
s298_inputs <- function(cfg) {
  setup <- s298_quiet(opal_setup(cfg))
  s298_quiet(.opal_engine_inputs(setup$config))
}
# Below setup: for configurations that the 0.2.0 engine cannot run.
s298_build <- function(cfg) s298_quiet(.opal_engine_inputs(cfg))

s298_version <- function(x, quantity, name) {
  v <- x$versions$version[x$versions$quantity == quantity & x$versions$name == name]
  stopifnot(length(v) == 1L)
  v
}

# The values of one parameter of one version, in `index` order, and where.
s298_where <- function(x, version, parameter) {
  r <- x$version_values[x$version_values$version == version &
                          x$version_values$parameter == parameter, ]
  r[order(r$index), ]
}
s298_values <- function(x, version, parameter) {
  r <- s298_where(x, version, parameter)
  stopifnot(nrow(r) > 0L)
  from <- if (parameter %in% names(x$parameters)) x$parameters else x$constants
  unname(from[[parameter]][r$position])
}

# The version of `quantity` and `target` (NA: the population) at a step.
s298_version_at <- function(x, quantity, target, step) {
  i <- x$version_index
  keep <- i$quantity == quantity & i$partition == 1L & i$from_step <= step &
    (if (is.na(target)) is.na(i$target) else i$target %in% target)
  i <- i[keep, ]
  i$version[which.max(i$from_step)]
}

# Whether element `position` of a parameter is estimated, by `map`.
s298_free <- function(x, parameter, position = 1L) {
  m <- x$map[[parameter]]
  is.null(m) || !is.na(m[position])
}

s298_row <- function(table, parameter, position = 1L) {
  table[table$parameter == parameter & table$position == position, ]
}

s298_set <- function(cfg, parameter, column, value, rows = NULL) {
  i <- which(cfg$parameters$parameter == parameter)
  if (!is.null(rows)) i <- i[rows]
  cfg$parameters[[column]][i] <- value
  cfg
}

# RTMB's AD functions stop while the calling test runs.
s298_mask_rtmb <- function(env = parent.frame()) {
  stopper <- function(name) {
    force(name)
    function(...) stop("RTMB function called by the builder: ", name)
  }
  mask <- function(names, package) {
    bindings <- stats::setNames(lapply(names, stopper), names)
    do.call(testthat::local_mocked_bindings, c(bindings, list(.package = package, .env = env)))
  }
  mask(c("MakeADFun", "MakeTape", "ADoverload", "AD", "advector", "OBS", "ADREPORT", "REPORT",
         "getAll", "logspace_add", "sdreport", "DataEval"), "RTMB")
  mask(c("ADoverload", "OBS", "ADREPORT", "REPORT", "getAll", "logspace_add"), "opal")
}

# The error of an expression, with its class and message checked.
s298_expect_error <- function(expr, class, ...) {
  e <- tryCatch(s298_quiet(expr), error = function(e) e)
  expect_s3_class(e, paste0("opal_", class))
  text <- if (inherits(e, "condition")) conditionMessage(e) else ""
  for (part in c(...)) expect_match(text, part, fixed = TRUE)
  invisible(e)
}

# Partitions, length bins, options --------------------------------------------------

test_that("R3: the builder makes its tables with no RTMB call", {
  skip_on_cran()
  cfg <- s298_config()
  setup <- s298_quiet(opal_setup(cfg))
  s298_mask_rtmb()
  expect_error(RTMB::MakeADFun(), "RTMB function called")
  x <- s298_quiet(.opal_engine_inputs(setup$config))
  expect_type(x, "list")
  expect_true(all(c("partitions", "versions", "version_index", "biology", "parameters", "map",
                    "bounds", "priors", "options") %in% names(x)))
})

test_that("design section 2: one partition and the model length bins", {
  skip_on_cran()
  x <- s298_inputs(s298_config())
  expect_equal(nrow(x$partitions), 1L)
  expect_equal(x$partitions$partition, 1L)
  expect_equal(x$partitions$name, "all")
  expect_true(all(is.na(x$partitions[, c("sex", "area", "morph", "natal_origin")])))
  expect_equal(x$partition_sets, list(all = 1L))
  # Grid: start 10, width 10, 4 bins.
  expect_equal(x$length_bins$bin, 1:4)
  expect_equal(x$length_bins$lower, c(10, 20, 30, 40))
  expect_equal(x$length_bins$upper, c(20, 30, 40, 50))
  expect_equal(x$length_bins$mid, c(15, 25, 35, 45))
})

test_that("R4 / design section 2: resolved choices are written in options", {
  skip_on_cran()
  # dt = 1/4 and min_age = dt: one step, so first_age = 1 and growth ages count from 1.
  o <- s298_inputs(s298_config(dt = 0.25))$options
  expect_equal(o$n_age, 5)
  expect_equal(o$first_age, 1)
  expect_equal(o$first_growth_age, 1)
  expect_equal(o$growth_plus_group, "none")
  expect_equal(o$initial_state, "equilibrium")
  expect_equal(o$initial_f_pulses, 1)
  expect_equal(o$catchability_unit, "centred")
  expect_false(o$prior_mapped_only)
  for (name in c("lambda_recruitment", "lambda_initial_recruitment", "lambda_prior",
                 "lambda_penalty")) expect_equal(o[[name]], 1)
})

# Versions and biology ----------------------------------------------------------------

test_that("R15: a version's values are found through version_values, in any number", {
  skip_on_cran()
  cfg <- s298_config()
  cfg <- s298_set(cfg, "maturity", "init", c(0.1, 0.3, 0.5, 0.7, 0.9))
  x <- s298_inputs(cfg)
  expect_true(all(c("version", "quantity", "name", "form", "basis") %in% names(x$versions)))
  expect_equal(x$versions$version, seq_len(nrow(x$versions)))
  # Sorted by quantity and name.
  expect_equal(order(x$versions$quantity, x$versions$name, method = "radix"),
               seq_len(nrow(x$versions)))
  # Five values at age, six selectivity slots, one catchability.
  m <- s298_version(x, "natural_mortality", "base")
  expect_equal(s298_where(x, m, "M")$index, 1:5)
  expect_equal(s298_values(x, m, "M"), rep(0.2, 5))
  expect_equal(s298_values(x, s298_version(x, "maturity", "base"), "maturity"),
               c(0.1, 0.3, 0.5, 0.7, 0.9))
  sel <- s298_version(x, "selectivity_length", "seine")
  expect_equal(s298_where(x, sel, "par_sel")$index, 1:6)
  q <- s298_version(x, "catchability", "srv")
  expect_equal(nrow(s298_where(x, q, "log_cpue_q")), 1L)
  expect_equal(x$versions$form[sel], "logistic")
  # Three logistic versions, six values each, in one vector.
  expect_length(x$parameters$par_sel, 18L)
  expect_null(dim(x$parameters$par_sel))
  # One row of version_index per quantity, target and partition here.
  expect_equal(s298_version_at(x, "selectivity_length", "seine", 3L), sel)
  expect_equal(s298_version_at(x, "catchability", "srv", 1L), q)
  expect_equal(s298_version_at(x, "natural_mortality", NA, 2L), m)
  expect_true(all(x$version_index$from_step[x$version_index$quantity == "selectivity_length"] == 1))
})

test_that("R15: a mirrored selectivity is one version, held once", {
  skip_on_cran()
  cfg <- s298_quiet(vary(s298_config(), "selectivity_length", "seine", by_mirror("longline")))
  x <- s298_inputs(cfg)
  v <- x$versions[x$versions$quantity == "selectivity_length", ]
  expect_setequal(v$name, c("longline", "survey"))
  expect_equal(s298_version_at(x, "selectivity_length", "seine", 1L),
               s298_version_at(x, "selectivity_length", "longline", 1L))
  # Two versions of six values.
  expect_length(x$parameters$par_sel, 12L)
})

test_that("R15: selectivity blocks are versions by step", {
  skip_on_cran()
  cfg <- s298_quiet(vary(s298_config(), "selectivity_length", "longline", by_blocks(2002)))
  x <- s298_build(cfg)
  i <- x$version_index[x$version_index$quantity == "selectivity_length" &
                         x$version_index$target %in% "longline", ]
  # A row holds until the next from_step: block 1 is 2001 (step 1), block 2 from step 2.
  expect_equal(sort(i$from_step), c(1, 2))
  first <- s298_version_at(x, "selectivity_length", "longline", 1L)
  second <- s298_version_at(x, "selectivity_length", "longline", 2L)
  expect_false(first == second)
  expect_equal(s298_version_at(x, "selectivity_length", "longline", 3L), second)
  expect_length(x$parameters$par_sel, 24L)
  expect_false(any(s298_where(x, first, "par_sel")$position %in%
                     s298_where(x, second, "par_sel")$position))
})

test_that("R16: a shared value over two versions is two elements with one map level", {
  skip_on_cran()
  cfg <- s298_config()
  pt <- cfg$parameters
  i <- which(pt$parameter == "selectivity" & pt$version %in% c("longline", "seine") &
               pt$index == 1L)
  cfg$parameters$share[i] <- "l50"
  cfg$parameters$init[i] <- 25
  cfg$parameters$lower[i] <- 10
  cfg$parameters$upper[i] <- 50
  cfg$parameters$prior[i] <- "none"
  cfg$parameters$prior_par1[i] <- cfg$parameters$prior_par2[i] <- NA_real_
  x <- s298_inputs(cfg)
  a <- s298_where(x, s298_version(x, "selectivity_length", "longline"), "par_sel")$position
  b <- s298_where(x, s298_version(x, "selectivity_length", "seine"), "par_sel")$position
  expect_length(x$parameters$par_sel, 18L)
  expect_false(a[1] == b[1])
  expect_false(anyNA(x$map$par_sel[c(a[1], b[1])]))
  expect_equal(as.character(x$map$par_sel[a[1]]), as.character(x$map$par_sel[b[1]]))
  expect_false(identical(as.character(x$map$par_sel[a[2]]), as.character(x$map$par_sel[b[2]])))
})

test_that("ENGINE-SPEC 3.3: one biology row per growth version, naming its versions", {
  skip_on_cran()
  x <- s298_inputs(s298_config())
  b <- x$biology
  expect_equal(nrow(b), 1L)
  expect_equal(b$biology, 1L)
  expect_equal(b$fraction, 0)
  expect_equal(b$partition_set, 1L)
  for (q in c("growth", "growth_variability", "natural_mortality", "maturity", "fecundity",
              "sex_ratio", "length_weight")) {
    expect_equal(b[[q]], s298_version(x, q, "base"), label = q)
  }
  expect_true(is.na(b$weight))
  expect_true(is.na(b$spawning_potential))
})

# Vectors at length, and models without a length grid ---------------------------------

# Four age classes on the grid of four bins; maturity and its basis are given.
s298_basis_config <- function(basis) {
  cfg <- s298_config(bio = s298_bio(n_age = 4, fecundity = c(1, 2, 3, 4)))
  cfg <- s298_set(cfg, "maturity", "init", c(0.1, 0.4, 0.8, 1))
  cfg$versions$basis[cfg$versions$quantity == "maturity"] <- basis
  cfg
}

test_that("3.3: a vector at length on a grid with n_age bins is told apart by its basis", {
  skip_on_cran()
  for (basis in c("length", "age")) {
    cfg <- s298_basis_config(basis)
    expect_equal(sum(cfg$parameters$parameter == "maturity"), 4L)
    x <- s298_inputs(cfg)
    v <- s298_version(x, "maturity", "base")
    expect_equal(x$versions$basis[v], basis, label = basis)
    expect_equal(s298_values(x, v, "maturity"), c(0.1, 0.4, 0.8, 1), label = basis)
    expect_equal(s298_where(x, v, "maturity")$index, 1:4)
  }
})

test_that("design section 1: a length-basis vector on n_age bins is for the new engine only", {
  skip_on_cran()
  cfg <- s298_basis_config("length")
  expect_message(setup <- suppressWarnings(opal_setup(cfg)),
                 class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_null(setup$engine_inputs)
  expect_equal(setup$engine, "0.2.0")
  text <- setup$messages$text[setup$messages$id %in% "setup_new_engine_only"]
  expect_match(text, "maturity", fixed = TRUE)
  expect_match(text, "as many bins as there are age classes (4)", fixed = TRUE)
  s298_expect_error(opal_obj(setup), "setup_inputs_unavailable", "maturity")
  out <- capture.output(print(setup))
  expect_true(any(grepl("Not built by opal_obj() in this version of opal:", out, fixed = TRUE)))
  # At age the same model still has its 0.2.0 inputs.
  age <- s298_quiet(opal_setup(s298_basis_config("age")))
  expect_false(is.null(age$inputs))
  expect_false("setup_new_engine_only" %in% age$messages$id)
  expect_false(any(grepl("Not built by opal_obj", capture.output(print(age)))))
})

# Everything at age: age selectivity, maturity, fecundity and weight at age, and
# no length composition; the grid settings are removed.
s298_age_config <- function(bio = s298_bio(length_weight = NULL, weight = c(1, 2, 3, 4, 5),
                                           fecundity = c(1, 2, 3, 4, 5))) {
  data <- s298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = c(10, 20, 30), units = "t")))
  cfg <- s298_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio))
  cfg <- s298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  cfg
}

test_that("3.3: a model with everything at age runs with no length grid", {
  skip_on_cran()
  cfg <- s298_age_config()
  expect_message(setup <- suppressWarnings(opal_setup(cfg)),
                 class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_match(setup$messages$text[setup$messages$id %in% "setup_new_engine_only"],
               "it has no length bins", fixed = TRUE)
  x <- s298_quiet(.opal_engine_inputs(setup$config))
  expect_null(x$length_bins)
  expect_true(is.na(x$biology$length_weight))
  expect_equal(x$biology$weight, s298_version(x, "weight", "base"))
  expect_equal(s298_values(x, x$biology$weight, "weight"), c(1, 2, 3, 4, 5))
  s298_expect_error(opal_obj(setup), "setup_inputs_unavailable", "length bins")
})

test_that("3.3: length compositions without a grid are an error that names the fleets", {
  skip_on_cran()
  cfg <- s298_config()
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  cfg <- s298_quiet(form(cfg, "selectivity_age", form = "logistic"))
  e <- s298_expect_error(opal_setup(cfg), "setup_length_grid_missing",
                         "The model has no length bins", "the length compositions of",
                         "survey", "longline")
  expect_equal(e$phase, "counts")
})

test_that("3.3: weight compositions without a grid are an error that names the fleet", {
  skip_on_cran()
  data <- s298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t"),
    compositions = s298_bins("longline", 2001, c(1, 2, 3, 4), type = "weight")))
  cfg <- s298_config(data = data)
  cfg <- s298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  s298_expect_error(opal_setup(cfg), "setup_length_grid_missing",
                    "the weight compositions of", "longline")
})

test_that("3.3: weight from length-weight without a grid is an error", {
  skip_on_cran()
  cfg <- s298_age_config(s298_bio(fecundity = c(1, 2, 3, 4, 5)))
  s298_expect_error(opal_setup(cfg), "setup_length_grid_missing",
                    "weight from the length-weight relationship")
})

test_that("3.3: a vector at length without a grid is an error that names it", {
  skip_on_cran()
  cfg <- s298_age_config()
  cfg$versions$basis[cfg$versions$quantity == "maturity"] <- "length"
  s298_expect_error(opal_setup(cfg), "setup_length_grid_missing", "the maturity vector at length")
})

test_that("3.3: selectivity at length without a grid keeps its own error", {
  skip_on_cran()
  cfg <- s298_config()
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  cfg$data$compositions <- cfg$data$compositions[0, ]
  cfg$timing <- cfg$timing[cfg$timing$process != "composition", ]
  cfg$likelihood <- cfg$likelihood[cfg$likelihood$component != "length_composition", ]
  cfg$parameters <- cfg$parameters[cfg$parameters$quantity != "composition_dispersion", ]
  e <- s298_expect_error(opal_setup(cfg), "setup_selectivity_no_grid")
  expect_false(inherits(e, "opal_setup_length_grid_missing"))
})

# Growth errors -----------------------------------------------------------------------

s298_growth_config <- function(form) {
  growth <- c(Linf = 40, k = 0.2, t0 = 0, if (form == "richards") c(b = 1.5))
  s298_config(bio = s298_bio(growth = growth, growth_form = form))
}

test_that("design section 1: the SS3 plus-group approximation needs von Bertalanffy growth", {
  skip_on_cran()
  for (form in c("richards", "cessation")) {
    cfg <- s298_quiet(setting(s298_growth_config(form), "growth_plus_group", "ss3_approximation"))
    s298_expect_error(opal_setup(cfg), "setup_setting", "Growth version 'base'", form,
                      "von Bertalanffy")
  }
})

test_that("design section 1 (O): cessation needs reference ages that are age classes", {
  skip_on_cran()
  cfg <- s298_growth_config("cessation")
  cfg <- s298_set(cfg, "growth_ref_age_1", "init", 1.5)
  e <- s298_expect_error(opal_setup(cfg), "setup_parameter_value", "Growth version 'base'",
                         "cessation", "growth_ref_age_1 = 1.5")
  expect_equal(e$phase, "values")
  # At the age of a class (the ages are 1 to 5) it builds.
  x <- s298_inputs(s298_growth_config("cessation"))
  expect_equal(x$versions$form[x$versions$quantity == "growth"], "cessation")
})

test_that("design section 1: K multipliers need growth_ref_age_1 at an age class", {
  skip_on_cran()
  cfg <- s298_config()
  row <- cfg$parameters[cfg$parameters$parameter == "growth_k", ]
  row$parameter <- "growth_k_multiplier"
  row$index <- 3L
  row$init <- 0.5
  row$prior <- "none"
  row$prior_par1 <- row$prior_par2 <- NA_real_
  cfg$parameters <- rbind(cfg$parameters, row)
  x <- s298_inputs(cfg)
  g <- s298_version(x, "growth", "base")
  expect_equal(s298_where(x, g, "log_k_mult")$index, 3L)
  expect_equal(s298_values(x, g, "log_k_mult"), log(0.5))
  bad <- s298_set(cfg, "growth_ref_age_1", "init", 1.5)
  s298_expect_error(opal_setup(bad), "setup_parameter_value", "Growth version 'base'",
                    "K multipliers", "growth_ref_age_1 = 1.5")
})

# Parameters (R19) ----------------------------------------------------------------------

# Quarterly steps, so that rates are multiplied by 1/4 and ages divided by it.
s298_par_config <- function() {
  cfg <- s298_config(dt = 0.25)
  set <- function(cfg, parameter, value) s298_set(cfg, parameter, "init", value)
  cfg <- set(cfg, "B0", 500)
  cfg <- set(cfg, "steepness", 0.75)
  cfg <- set(cfg, "sigma_r", 0.4)
  cfg <- set(cfg, "natural_mortality", 0.4)
  cfg <- set(cfg, "growth_k", 0.3)
  cfg <- set(cfg, "growth_ref_age_1", 0.25)
  cfg <- set(cfg, "growth_ref_age_2", 1.25)
  cfg <- set(cfg, "growth_L1", 12)
  cfg <- set(cfg, "catchability", 2)
  cfg <- set(cfg, "index_extra_sd", 0.1)
  cfg <- s298_set(cfg, "recruitment_deviation", "init", 0.05, rows = 2L)
  cfg
}

test_that("R19: table values are converted to the estimation scale", {
  skip_on_cran()
  x <- s298_inputs(s298_par_config())
  p <- x$parameters
  value <- function(quantity, name, parameter) {
    s298_values(x, s298_version(x, quantity, name), parameter)
  }
  # log
  expect_equal(value("stock_recruit", "stock", "log_B0"), log(500))
  expect_equal(value("stock_recruit", "stock", "log_h"), log(0.75))
  expect_equal(value("stock_recruit", "stock", "log_sigma_r"), log(0.4))
  expect_equal(value("growth", "base", "log_L1"), log(12))
  expect_equal(value("catchability", "srv", "log_cpue_q"), log(2))
  expect_equal(unname(p$log_cpue_tau), log(0.1))
  expect_equal(unname(p$log_cpue_omega), 0)   # log(1)
  # log of a rate per step
  expect_equal(value("growth", "base", "log_k"), log(0.3 * 0.25))
  # a rate per step
  expect_equal(value("natural_mortality", "base", "M"), rep(0.1, 5))
  # ages in steps
  expect_equal(value("growth", "base", "A1"), 1)
  expect_equal(value("growth", "base", "A2"), 5)
  # unchanged
  expect_equal(value("length_weight", "base", "lw_a"), 1e-5)
  expect_equal(value("length_weight", "base", "lw_b"), 3)
  expect_equal(unname(p$cpue_creep), 0)
  expect_true(any(abs(p$rdev_y - 0.05) < 1e-12))
  expect_equal(sum(p$rdev_y != 0), 1L)
  expect_true(all(vapply(p, function(v) is.double(v) && is.null(dim(v)), logical(1))))
  # Values 0.2.0 holds as data are constants.
  expect_false(any(c("M", "A1", "A2", "maturity", "lw_a") %in% names(p)))
  expect_true(all(c("M", "A1", "A2", "maturity", "lw_a") %in% names(x$constants)))
})

test_that("R19: selectivity slots are converted on the version's grid", {
  skip_on_cran()
  cfg <- s298_quiet(form(s298_config(), "selectivity_length", "seine", "double_normal"))
  init <- function(cfg, fleet, index, value) {
    i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version %in% fleet &
                 cfg$parameters$index == index)
    cfg$parameters$init[i] <- value
    cfg$parameters$prior[i] <- "none"
    cfg$parameters$prior_par1[i] <- cfg$parameters$prior_par2[i] <- NA_real_
    cfg
  }
  cfg <- init(cfg, "longline", 1, 20)
  cfg <- init(cfg, "longline", 2, 6)
  cfg <- init(cfg, "seine", 1, 35)
  cfg <- init(cfg, "seine", 2, 0.25)
  cfg <- init(cfg, "seine", 3, 8)
  x <- s298_inputs(cfg)
  # Mids 15, 25, 35, 45: mean 30, SD sqrt(500 / 3).
  s <- sqrt(500 / 3)
  ll <- s298_values(x, s298_version(x, "selectivity_length", "longline"), "par_sel")
  expect_equal(ll[1:2], c((20 - 30) / s, log(6 / s)))            # loc, width
  ps <- s298_values(x, s298_version(x, "selectivity_length", "seine"), "par_sel")
  expect_equal(ps[1], (35 - 30) / s)                             # loc
  expect_equal(ps[2], log(0.25 / 0.75))                          # prob: logit
  expect_equal(ps[3], 2 * log(8 / s) - log(log(2)))              # half-width
})

test_that("R19: bounds and priors are on the estimation scale, element by element", {
  skip_on_cran()
  cfg <- s298_par_config()
  cfg <- s298_set(cfg, "B0", "lower", 100)
  cfg <- s298_set(cfg, "B0", "upper", 1000)
  cfg <- s298_set(cfg, "B0", "prior", "lognormal")
  cfg <- s298_set(cfg, "B0", "prior_par1", 400)
  cfg <- s298_set(cfg, "B0", "prior_par2", 0.5)
  cfg <- s298_set(cfg, "B0", "prior_lambda", 2)
  cfg <- s298_set(cfg, "growth_k", "prior", "lognormal")
  cfg <- s298_set(cfg, "growth_k", "prior_par1", 0.2)
  cfg <- s298_set(cfg, "growth_k", "prior_par2", 0.3)
  x <- s298_inputs(cfg)
  expect_setequal(names(x$bounds), c("parameter", "position", "lower", "upper"))
  # Every element has one row.
  expect_equal(nrow(x$bounds), sum(lengths(x$parameters)))
  for (name in names(x$parameters)) {
    expect_setequal(x$bounds$position[x$bounds$parameter == name],
                    seq_along(x$parameters[[name]]))
  }
  b <- s298_row(x$bounds, "log_B0")
  expect_equal(c(b$lower, b$upper), c(log(100), log(1000)))
  # A lognormal prior on a logged parameter is normal(log median, SD).
  p <- s298_row(x$priors, "log_B0")
  expect_equal(nrow(p), 1L)
  expect_equal(p$distribution, "normal")
  expect_equal(c(p$par1, p$par2, p$lambda), c(log(400), 0.5, 2))
  expect_true(p$use)
  k <- s298_row(x$priors, "log_k")
  expect_equal(c(k$par1, k$par2), c(log(0.2 * 0.25), 0.3))     # per step
  expect_equal(nrow(s298_row(x$priors, "log_h")), 0L)          # no prior, no row
})

test_that("design section 2: map fixes what is not estimated", {
  skip_on_cran()
  x <- s298_inputs(s298_config())
  expect_true(s298_free(x, "log_B0"))
  expect_false(s298_free(x, "log_h"))
  expect_false(s298_free(x, "log_L1"))
  sel <- s298_where(x, s298_version(x, "selectivity_length", "seine"), "par_sel")$position
  expect_true(s298_free(x, "par_sel", sel[1]))
  expect_false(s298_free(x, "par_sel", sel[3]))
})

# Initial tables --------------------------------------------------------------------------

test_that("design section 2: initial F by fleet and initial deviations by age class", {
  skip_on_cran()
  dev <- c(0.01, 0.02, 0.03, 0.04, 0.05)
  cfg <- s298_quiet(initial_state(s298_config(dt = 0.25), "equilibrium",
                                  initial_f = c(longline = 0.1, seine = 0.2), deviations = dev))
  cfg <- s298_set(cfg, "initial_bias_adjustment", "init", c(0.5, 0.6, 0.7, 0.8, 0.9))
  x <- s298_inputs(cfg)
  r <- x$initial_removals
  expect_setequal(r$fleet, c("longline", "seine"))
  r <- r[match(c("longline", "seine"), r$fleet), ]
  # log(F dt)
  expect_equal(unname(x$parameters$log_init_F_f[r$initial_f]), log(c(0.1, 0.2) * 0.25))
  expect_equal(r$selectivity, c(s298_version(x, "selectivity_length", "longline"),
                                s298_version(x, "selectivity_length", "seine")))
  a <- x$initial_ages[order(x$initial_ages$age_class), ]
  expect_equal(a$age_class, 1:5)
  expect_equal(unname(x$parameters$init_rdev_a[a$deviation]), dev)
  expect_equal(a$bias_adjustment, c(0.5, 0.6, 0.7, 0.8, 0.9))
})

# Row order (invariant 8) -------------------------------------------------------------------

s298_shuffle <- function(cfg) {
  reverse <- function(t) if (is.data.frame(t) && nrow(t) > 1L) t[rev(seq_len(nrow(t))), ] else t
  for (name in setdiff(names(cfg), c("data", "legacy", "calendar"))) {
    cfg[[name]] <- reverse(cfg[[name]])
  }
  for (name in c("catch", "indices", "compositions")) cfg$data[[name]] <- reverse(cfg$data[[name]])
  cfg
}

test_that("invariant 8: shuffled rows give the same state tables", {
  skip_on_cran()
  cfg <- s298_quiet(initial_state(s298_par_config(), "equilibrium",
                                  initial_f = c(longline = 0.1, seine = 0.2),
                                  deviations = c(0.01, 0.02, 0.03, 0.04, 0.05)))
  x <- s298_inputs(cfg)
  # Below setup: opal_data() stores its rows sorted, so setup rejects shuffled data.
  y <- s298_build(s298_shuffle(cfg))
  for (name in c("partitions", "partition_sets", "length_bins", "versions", "version_values",
                 "version_index", "biology", "parameters", "constants", "map", "bounds",
                 "priors", "options", "initial_removals", "initial_ages")) {
    expect_equal(y[[name]], x[[name]], ignore_attr = "row.names", label = name)
  }
})

# As 0.2.0 ----------------------------------------------------------------------------------

test_that("#298 acceptance, as 0.2.0: the bundled models' values", {
  skip_on_cran()
  for (model in c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft")) {
    setup <- s298_quiet(opal_setup(setup_legacy_config(model)))
    x <- s298_quiet(.opal_engine_inputs(setup$config))
    data <- setup$inputs$data
    pars <- setup$inputs$parameters
    close <- function(a, b, what) {
      expect_equal(unname(as.numeric(a)), unname(as.numeric(b)), tolerance = 1e-12,
                   label = paste(model, what))
    }
    for (name in c("log_B0", "log_h", "log_sigma_r", "log_L1", "log_L2", "log_k")) {
      if (!is.null(pars[[name]])) close(x$parameters[[name]], pars[[name]], name)
    }
    close(x$parameters$rdev_y, pars$rdev_y, "rdev_y")
    close(x$constants$M, data$M, "M")
    close(x$constants$A1, data$A1, "A1")
    close(x$constants$A2, data$A2, "A2")
    fleets <- as.character(setup$config$data$fleets$fleet)
    for (f in seq_along(fleets)) {
      v <- s298_version_at(x, "selectivity_length", fleets[f], 1L)
      close(s298_values(x, v, "par_sel"), pars$par_sel[f, ], paste("par_sel", f))
    }
    close(x$length_bins$mid, data$len_mid, "len_mid")
    expect_equal(x$options$n_age, data$n_age, label = model)
  }
})
