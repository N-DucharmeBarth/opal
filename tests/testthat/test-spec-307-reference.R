# Spec tests for #307 (reference harness against opal 0.2.1), written from
# design.md, design-clarifications.md and ENGINE-SPEC (R50, section 12), not
# from the implementation. "§n" is a section of design.md, "C n" a clarification.

spec_sha <- "e02006d04cbbada890f7998604c41b2588a0e879"
spec_models <- c("opaka", "io_yft", "opal_baseline", "wcpo_bet")
spec_heavy <- setdiff(spec_models, "opaka")
spec_quantities <- c(
  "objective", "gradient", "spawning_biomass", "spawning_biomass_unfished",
  "depletion_static", "depletion_dynamic", "recruitment", "recruitment_unfished",
  "catch_predicted", "B0", "adreport_spawning_biomass",
  "adreport_spawning_biomass_unfished", "adreport_depletion_static",
  "adreport_depletion_dynamic")
spec_no_library <- "no reference library; run Rscript dev/install-reference-library.R."
spec_stored_only <- "Compared with stored 0.2.1 values only (relative tolerance 1e-06)."

# ---- helpers of this file ----------------------------------------------------

# What a call did: its testthat failures, skip text, error text and value.
spec_outcome <- function(expr) {
  out <- list(failures = character(), skip = NULL, error = NULL, value = NULL,
              visible = NA)
  tryCatch(
    withCallingHandlers(
      {
        v <- withVisible(expr)
        out["value"] <- list(v$value)
        out$visible <- v$visible
      },
      expectation = function(e) {
        if (inherits(e, "expectation_failure")) {
          out$failures <<- c(out$failures, conditionMessage(e))
        }
        invokeRestart("continue_test")
      }),
    skip = function(s) out$skip <<- sub("^Reason: ", "", conditionMessage(s)),
    error = function(e) out$error <<- spec_message(e))
  out
}

# A condition's message with those of its parents (callr wraps child errors).
spec_message <- function(e) {
  msg <- character()
  while (!is.null(e)) {
    msg <- c(msg, conditionMessage(e))
    e <- e$parent
  }
  paste(msg, collapse = "\n")
}

# No library anywhere, not on CRAN, nothing required.
spec_no_library_env <- function(envir = parent.frame()) {
  cache <- withr::local_tempdir(.local_envir = envir)
  withr::local_envvar(
    OPAL_REFERENCE_LIBRARY = NA, R_USER_CACHE_DIR = cache,
    OPAL_REFERENCE_REQUIRED = NA, OPAL_REFERENCE_TOL = NA,
    OPAL_EXTENDED_TESTS = NA, NOT_CRAN = "true", .local_envir = envir)
  invisible(cache)
}

# A directory that looks like a library, holding only opal/DESCRIPTION.
spec_fake_library <- function(path, version = "0.2.1", sha = spec_sha) {
  dir.create(file.path(path, "opal"), recursive = TRUE, showWarnings = FALSE)
  writeLines(c("Package: opal", paste("Version:", version),
               if (!is.null(sha)) paste("RemoteSha:", sha)),
             file.path(path, "opal", "DESCRIPTION"))
  normalizePath(path)
}

# A hand-made record with every quantity of section 4 at both points.
spec_record <- function() {
  values <- list(
    objective = 100, gradient = c(1, -2, 3),
    spawning_biomass = c(50, 50, 50, 50),
    spawning_biomass_unfished = c(80, 80, 80, 80),
    depletion_static = c(0.5, 0.5, 0.5), depletion_dynamic = c(0.6, 0.6, 0.6),
    recruitment = c(10, 10, 10), recruitment_unfished = c(12, 12, 12),
    catch_predicted = array(5, c(2, 1, 2)), B0 = 90,
    adreport_spawning_biomass = c(50, 50, 50, 50),
    adreport_spawning_biomass_unfished = c(80, 80, 80, 80),
    adreport_depletion_static = c(0.5, 0.5, 0.5),
    adreport_depletion_dynamic = c(0.6, 0.6, 0.6))
  list(opal_version = "0.2.1", par_names = c("a", "b", "c"),
       points = list(start = list(par = c(1, 2, 3), values = values),
                     perturbed = list(par = c(1.1, 2.1, 3.1), values = values)))
}

spec_set <- function(record, quantity, value, point = "start") {
  record$points[[point]]$values[[quantity]] <- value
  record
}

# The one row of a comparison at a point and quantity.
spec_row <- function(cmp, quantity, point = "start") {
  row <- cmp[cmp$point == point & cmp$quantity == quantity, ]
  testthat::expect_identical(nrow(row), 1L)
  row
}

spec_passes <- function(current, reference, quantity, tolerance = 0) {
  spec_row(reference_compare(current, reference, quantity, tolerance), quantity)$pass
}

# One value of spawning_biomass in current and reference; does it pass?
spec_pair <- function(current, reference, tolerance = 0) {
  r <- spec_record()
  spec_passes(spec_set(r, "spawning_biomass", current),
              spec_set(r, "spawning_biomass", reference),
              "spawning_biomass", tolerance)
}

spec_nudge <- function(x, i = 1L) {
  x[i] <- x[i] * (1 + .Machine$double.eps)
  x
}

# An error whose message names the argument (C1).
spec_names_arg <- function(expr, arg) {
  out <- spec_outcome(expr)
  testthat::expect_false(is.null(out$error), label = paste("an error for", arg))
  testthat::expect_match(paste0(out$error, ""), paste0("\\b", arg, "\\b"))
}

spec_never <- function() {
  called <- FALSE
  list(fun = function() {
    called <<- TRUE
    stop("current was evaluated")
  }, called = function() called)
}

spec_opaka_inputs <- function() {
  x <- opaka_inputs()
  list(data = x$data, parameters = x$parameters, map = x$map, random = NULL)
}

spec_random_inputs <- function() {
  x <- spec_opaka_inputs()
  x$map$rdev_y <- NULL
  x$random <- "rdev_y"
  x
}

# A stand-in for an RTMB object that remembers the last point evaluated.
spec_toy_obj <- function() {
  state <- new.env()
  state$log <- list()
  obj <- list(
    par = c(a = 1, b = 2),
    fn = function(p) {
      state$last <- as.numeric(p)
      state$log <- c(state$log, list(as.numeric(p)))
      sum(p^2)
    },
    gr = function(p) {
      state$last <- as.numeric(p)
      matrix(2 * as.numeric(p), 1)
    })
  list(obj = obj, state = state,
       read = function(obj) list(seen = state$last))
}

# ---- section 2: the functions ------------------------------------------------

test_that("§2 benchmark_child_process returns the value with the harness's settings", {
  skip_if_not_installed("callr")
  seen <- benchmark_child_process(function(a, b) {
    list(sum = a + b, libpaths = .libPaths(),
         threads = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                "MKL_NUM_THREADS")))
  }, args = list(a = 1, b = 2))
  expect_identical(seen$sum, 3)
  expect_identical(normalizePath(seen$libpaths), normalizePath(.libPaths()))
  expect_identical(unname(seen$threads), c("1", "1", "1"))
})

test_that("§2 benchmark_child_process: env adds or overrides, errors propagate", {
  skip_if_not_installed("callr")
  seen <- benchmark_child_process(
    function() Sys.getenv(c("OMP_NUM_THREADS", "OPAL_SPEC_307", "MKL_NUM_THREADS")),
    env = c(OMP_NUM_THREADS = "2", OPAL_SPEC_307 = "yes"))
  expect_identical(unname(seen), c("2", "yes", "1"))
  out <- spec_outcome(benchmark_child_process(function() stop("spec boom 307")))
  expect_match(out$error, "spec boom 307")
})

test_that("§2 benchmark_child_process refuses an invalid fun, args or env", {
  skip_if_not_installed("callr")
  spec_names_arg(benchmark_child_process("not a function"), "fun")
  spec_names_arg(benchmark_child_process(function() 1, args = "x"), "args")
  spec_names_arg(benchmark_child_process(function() 1, env = 1:2), "env")
})

test_that("§2 reference_library: no library is NA with the reason", {
  spec_no_library_env()
  lib <- reference_library()
  expect_identical(as.vector(lib), NA_character_)
  if (requireNamespace("callr", quietly = TRUE)) {
    expect_identical(attr(lib, "reason"), spec_no_library)
  }
})

test_that("§2 reference_library: the default path, then OPAL_REFERENCE_LIBRARY first", {
  cache <- spec_no_library_env()
  default <- reference_default_library()
  minor <- strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1]
  expect_identical(default, file.path(
    tools::R_user_dir("opal", "cache"), "reference",
    paste0("opal-0.2.1-R", R.version$major, ".", minor)))
  expect_true(startsWith(default, cache))
  spec_fake_library(default)
  expect_identical(normalizePath(reference_library()), normalizePath(default))
  other <- spec_fake_library(withr::local_tempdir())
  withr::local_envvar(OPAL_REFERENCE_LIBRARY = other)
  expect_identical(normalizePath(reference_library()), other)
})

test_that("§2 reference_library: an unusable default library is not used", {
  spec_no_library_env()
  for (args in list(list(version = "0.2.0"), list(sha = NULL),
                    list(sha = strrep("0", 40)))) {
    unlink(reference_default_library(), recursive = TRUE)
    do.call(spec_fake_library, c(list(path = reference_default_library()), args))
    expect_true(is.na(reference_library()))
  }
})

test_that("§2 reference_run refuses an invalid fun, args or library", {
  spec_no_library_env()
  lib <- spec_fake_library(withr::local_tempdir())
  spec_names_arg(reference_run("not a function", library = lib), "fun")
  spec_names_arg(reference_run(function() 1, args = "x", library = lib), "args")
  spec_names_arg(reference_run(function() 1, library = file.path(lib, "nowhere")),
                 "library")
  spec_names_arg(reference_run(function() 1, library = NA_character_), "library")
})

test_that("§2 reference_run: fun returns a value intact", {
  skip_if_no_reference("reference_run")
  x <- list(a = c(x = 1 / 3, y = pi), b = matrix(c(NA, NaN, Inf, -0.1), 2),
            c = "text", d = list(TRUE, NULL), e = factor(c("u", NA)))
  expect_identical(reference_run(function(x) x, list(x)), x)
})

test_that("§2 reference_run: an error in fun propagates", {
  skip_if_no_reference("reference_run")
  out <- spec_outcome(reference_run(function() stop("spec boom 307")))
  expect_match(out$error, "spec boom 307")
})

test_that("§2 reference_run: the child loads opal 0.2.1 from the library", {
  skip_if_no_reference("reference_run")
  seen <- reference_run(function() {
    d <- utils::packageDescription("opal")
    list(version = d$Version, sha = d$RemoteSha,
         path = getNamespaceInfo("opal", "path"),
         helpers = c(exists("reference_read"), exists("benchmark_load")))
  })
  expect_identical(seen$version, "0.2.1")
  expect_identical(seen$sha, spec_sha)
  expect_identical(normalizePath(dirname(seen$path)),
                   normalizePath(reference_library()))
  expect_identical(seen$helpers, c(TRUE, TRUE))
})

test_that("§2 reference_models and reference_quantities", {
  expect_identical(reference_models(), spec_models)
  expect_length(reference_quantities(), 14L)
  expect_setequal(reference_quantities(), spec_quantities)
})

test_that("§2 reference_inputs: the shape, Opakapaka and an unknown model", {
  x <- reference_inputs("opaka")
  expect_named(x, c("data", "parameters", "map", "random"))
  expect_null(x$random)
  expect_identical(x$data, opal::opaka_quickstart_inputs()$data)
  expect_identical(x$parameters, opal::opaka_quickstart_inputs()$parameters)
  spec_names_arg(reference_inputs("nope"), "model")
  spec_names_arg(reference_inputs(NULL), "model")
})

test_that("§2 reference_inputs: the other bundled models, wcpo_bet made runnable", {
  for (model in spec_heavy) {
    x <- reference_inputs(model)
    expect_named(x, c("data", "parameters", "map", "random"))
    expect_true(is.list(x$data) && is.list(x$parameters) && is.list(x$map))
  }
  expect_identical(x$parameters$log_B0, 15)
  expect_false(identical(x$data, opal::wcpo_bet_data))
})

test_that("§2 reference_points: start and the perturbed vector", {
  par <- c(a = 1, b = -2, c = 0)
  p <- reference_points(par)
  expect_named(p, c("start", "perturbed"))
  expect_identical(p$start, par)
  expect_identical(as.numeric(p$perturbed),
                   as.numeric(par + 0.05 * sin(seq_along(par))))
  spec_names_arg(reference_points("a"), "par")
})

test_that("§2 reference_objective: an RTMB object; invalid inputs or model", {
  obj <- reference_objective(spec_opaka_inputs())
  expect_true(is.function(obj$fn) && is.function(obj$gr))
  expect_identical(obj$fn(obj$par), opaka_obj()$fn(obj$par))
  spec_names_arg(reference_objective(1), "inputs")
  spec_names_arg(reference_objective(spec_opaka_inputs(), model = "nope"), "model")
})

test_that("§2 reference_record: the shape, the order of points and unnamed gradient", {
  toy <- spec_toy_obj()
  points <- list(start = c(1, 2), perturbed = c(3, 4))
  r <- reference_record(toy$obj, points, read = toy$read)
  expect_named(r, c("opal_version", "par_names", "points"))
  expect_true(is.character(r$opal_version) || inherits(r$opal_version, "package_version"))
  expect_identical(r$par_names, c("a", "b"))
  expect_named(r$points, c("start", "perturbed"))
  for (nm in names(points)) {
    p <- r$points[[nm]]
    expect_named(p, c("par", "values"))
    expect_identical(as.numeric(p$par), points[[nm]])
    expect_identical(names(p$values), c("objective", "gradient", "seen"))
    expect_identical(p$values$objective, sum(points[[nm]]^2))
    expect_null(names(p$values$gradient))
    expect_null(dim(p$values$gradient))
    expect_identical(p$values$gradient, 2 * points[[nm]])
    expect_identical(p$values$seen, points[[nm]])
  }
  expect_identical(toy$state$log, unname(points))
})

test_that("§11 reference_record reads at its own point after another was evaluated", {
  toy <- spec_toy_obj()
  toy$obj$fn(c(9, 9))
  r <- reference_record(toy$obj, list(start = c(1, 2)), read = toy$read)
  expect_identical(r$points$start$values$seen, c(1, 2))

  used <- reference_objective(spec_opaka_inputs())
  used$fn(used$par + 0.3)
  fresh <- reference_objective(spec_opaka_inputs())
  expect_identical(reference_record(used, reference_points(fresh$par))$points,
                   reference_record(fresh)$points)
})

test_that("§2 reference_record refuses an invalid obj, points or read", {
  toy <- spec_toy_obj()
  spec_names_arg(reference_record(1, list(start = c(1, 2)), read = toy$read), "obj")
  spec_names_arg(reference_record(toy$obj, points = 1, read = toy$read), "points")
  spec_names_arg(reference_record(toy$obj, list(start = c(1, 2)), read = "nope"),
                 "read")
})

test_that("§2/§4 reference_read: section 4's quantities, then the whole report", {
  obj <- reference_objective(spec_opaka_inputs())
  obj$fn(obj$par)
  v <- reference_read(obj)
  rep <- obj$report(obj$env$last.par)
  expect_true(all(setdiff(spec_quantities, c("objective", "gradient")) %in% names(v)))
  expect_true(all(paste0("report$", names(rep)) %in% names(v)))
  direct <- list(
    spawning_biomass = rep$spawning_biomass_y,
    spawning_biomass_unfished = rep$spawning_biomass0_y,
    depletion_static = rep$static_depletion_y,
    depletion_dynamic = rep$dynamic_depletion_y,
    recruitment = rep$number_ysa[, 1, 1],
    recruitment_unfished = rep$number0_ysa[, 1, 1],
    catch_predicted = rep$catch_pred_ysf, B0 = rep$B0)
  for (nm in names(direct)) {
    expect_identical(as.numeric(v[[nm]]), as.numeric(direct[[nm]]), label = nm)
  }
  for (nm in grep("^adreport_", spec_quantities, value = TRUE)) {
    expect_equal(as.numeric(v[[nm]]), as.numeric(direct[[sub("adreport_", "", nm)]]),
                 tolerance = 1e-10, label = nm)
  }
  spec_names_arg(reference_read(list()), "obj")
})

test_that("§2 reference_values: the 0.2.1 record, live; points and invalid values", {
  skip_if_no_reference("opaka")
  r <- reference_values("opaka")
  expect_identical(as.character(r$opal_version), "0.2.1")
  expect_named(r$points, c("start", "perturbed"))
  expect_identical(length(r$par_names), length(r$points$start$par))
  expect_identical(as.numeric(r$points$perturbed$par),
                   as.numeric(reference_points(r$points$start$par)$perturbed))
  expect_true(all(spec_quantities %in% names(r$points$start$values)))
  expect_identical(reference_values("opaka"), r)
  given <- list(only = as.numeric(r$points$perturbed$par))
  s <- reference_values("opaka", points = given)
  expect_named(s$points, "only")
  expect_identical(s$points$only$values$objective, r$points$perturbed$values$objective)
  spec_names_arg(reference_values("nope"), "model")
  spec_names_arg(reference_values(inputs = 1), "inputs")
  spec_names_arg(reference_values("opaka", points = "x"), "points")
})

test_that("§2/C1 reference_stored: a record; an unknown model is an error", {
  r <- reference_stored("opaka")
  # a record; further fields (the input hash) are not ruled out
  expect_true(all(c("opal_version", "par_names", "points") %in% names(r)))
  spec_names_arg(reference_stored("nope"), "model")
})

test_that("§2 reference_compare: the data frame and its arguments", {
  r <- spec_record()
  cmp <- reference_compare(r, r)
  expect_s3_class(cmp, "data.frame")
  expect_true(all(c("point", "quantity", "n", "n_different", "max_abs", "max_rel",
                    "pass", "note") %in% names(cmp)))
  expect_identical(nrow(cmp), 28L)
  expect_setequal(paste(cmp$point, cmp$quantity),
                  paste(rep(c("start", "perturbed"), each = 14), spec_quantities))
  expect_true(all(cmp$pass))
  expect_true(all(cmp$n_different == 0))
  row <- spec_row(cmp, "catch_predicted")
  expect_equal(row$n, 4)

  spec_names_arg(reference_compare(1, r), "current")
  spec_names_arg(reference_compare(r, NULL), "reference")
  spec_names_arg(reference_compare(r, r, quantities = 1), "quantities")
  for (bad in list("a", -1, NA_real_, c(B0 = -1), c(B0 = NA_real_))) {
    spec_names_arg(reference_compare(r, r, tolerance = bad), "tolerance")
  }
})

test_that("§2 expect_matches_reference: give either model or inputs", {
  spec_no_library_env()
  for (out in list(
    spec_outcome(expect_matches_reference(spec_record())),
    spec_outcome(expect_matches_reference(spec_record(), model = "opaka",
                                          inputs = spec_opaka_inputs())))) {
    expect_match(out$error, "Give either model or inputs.", fixed = TRUE)
    expect_null(out$skip)
  }
})

test_that("§2/C1 expect_matches_reference names an invalid argument", {
  spec_no_library_env()
  stored <- reference_stored("opaka")
  spec_names_arg(expect_matches_reference(5, model = "opaka"), "current")
  spec_names_arg(expect_matches_reference(stored, model = "nope"), "model")
  spec_names_arg(expect_matches_reference(stored, model = "opaka", quantities = 1),
                 "quantities")
  for (bad in list("a", -1, NA_real_)) {
    spec_names_arg(expect_matches_reference(stored, model = "opaka", tolerance = bad),
                   "tolerance")
  }
})

test_that("§2 expect_matches_reference refuses invalid inputs or points", {
  skip_if_no_reference("opaka")
  spec_names_arg(expect_matches_reference(spec_record(), inputs = 1), "inputs")
  spec_names_arg(expect_matches_reference(spec_record(), model = "opaka",
                                          points = "x"), "points")
})

# ---- section 3: skips, fallback and errors -----------------------------------

test_that("§3 library usable: the current engine matches 0.2.1 live, no skip", {
  skip_if_no_reference("opaka")
  current <- function() reference_record(reference_objective(reference_inputs("opaka")))
  out <- spec_outcome(expect_matches_reference(current, model = "opaka",
                                               quantities = "all"))
  expect_null(out$error)
  expect_null(out$skip)
  expect_length(out$failures, 0L)
  expect_false(out$visible)
  expect_true(all(out$value$pass))
  expect_true(all(spec_quantities %in% out$value$quantity))
  expect_true(any(startsWith(out$value$quantity, "report$")))
})

test_that("§3 library usable: a live difference fails once, listing every row", {
  skip_if_no_reference("opaka")
  r <- reference_values("opaka")
  r$points$start$values$objective <- spec_nudge(r$points$start$values$objective)
  r$points$perturbed$values$spawning_biomass <-
    spec_nudge(r$points$perturbed$values$spawning_biomass, 2L)
  out <- spec_outcome(expect_matches_reference(r, model = "opaka"))
  expect_null(out$skip)
  expect_length(out$failures, 1L)
  expect_match(out$failures, "Differs from opal 0.2.1 (opaka):", fixed = TRUE)
  expect_match(out$failures, paste0(
    "\n  start objective: 1 of 1 values differ \\(max abs [^,]+, max rel [^)]+\\)"))
  expect_match(out$failures, "\n  perturbed spawning_biomass: 1 of [0-9]+ values differ")
  expect_false(grepl("start spawning_biomass:", out$failures, fixed = TRUE))
})

test_that("§3 on CRAN: skip with the text, nothing evaluated", {
  spec_no_library_env()
  withr::local_envvar(NOT_CRAN = "false")
  skip_if(interactive(), "the CRAN rule applies to non-interactive sessions")
  current <- spec_never()
  out <- spec_outcome(expect_matches_reference(current$fun, model = "opaka"))
  expect_identical(out$skip, "Not compared with opal 0.2.1 (opaka): on CRAN.")
  expect_length(out$failures, 0L)
  out <- spec_outcome(expect_matches_reference(current$fun, inputs = spec_opaka_inputs()))
  expect_identical(out$skip,
    "Not compared with opal 0.2.1 (a model without stored values): on CRAN.")
  expect_false(current$called())
  expect_identical(spec_outcome(skip_if_no_reference("msy"))$skip,
                   "Not compared with opal 0.2.1 (msy): on CRAN.")
})

test_that("§3 no library, stored values: compared with them, then skipped", {
  spec_no_library_env()
  stored <- reference_stored("opaka")
  text <- paste0("Not compared with opal 0.2.1 itself (opaka): ", spec_no_library,
                 " ", spec_stored_only)
  out <- spec_outcome(expect_matches_reference(stored, model = "opaka"))
  expect_identical(out$skip, text)
  expect_null(out$error)
  expect_length(out$failures, 0L)
  off <- stored
  off$points$start$values$objective <- off$points$start$values$objective * (1 + 1e-4)
  out <- spec_outcome(expect_matches_reference(off, model = "opaka"))
  expect_identical(out$skip, text)
  expect_length(out$failures, 1L)
  expect_match(out$failures, "start objective", fixed = TRUE)
})

test_that("§3 stored values: tolerance is max(tolerance, reference_tolerance())", {
  spec_no_library_env()
  off <- reference_stored("opaka")
  off$points$start$values$objective <- off$points$start$values$objective * (1 + 1e-8)
  failures <- function(...) {
    spec_outcome(expect_matches_reference(off, model = "opaka", ...))$failures
  }
  expect_length(failures(), 0L)
  off$points$start$values$objective <- off$points$start$values$objective * (1 + 1e-4)
  expect_length(failures(), 1L)
  expect_length(failures(tolerance = 1e-2), 0L)
  withr::local_envvar(OPAL_REFERENCE_TOL = "0.01")
  expect_length(failures(), 0L)
})

test_that("§3 no library: the current engine reproduces the stored Opakapaka values", {
  spec_no_library_env()
  out <- spec_outcome(expect_matches_reference(
    function() reference_record(reference_objective(reference_inputs("opaka"))),
    model = "opaka"))
  expect_null(out$error)
  expect_length(out$failures, 0L)
  expect_match(out$skip, spec_stored_only, fixed = TRUE)
})

test_that("§3 quantities that are not stored are named in the skip", {
  spec_no_library_env()
  stored <- reference_stored("opaka")
  base <- paste0("Not compared with opal 0.2.1 itself (opaka): ", spec_no_library,
                 " ", spec_stored_only)
  out <- spec_outcome(expect_matches_reference(stored, model = "opaka",
                                               quantities = "all"))
  expect_identical(out$skip, paste0(base, " Not compared: the rest of the report."))
  expect_length(out$failures, 0L)
  out <- spec_outcome(expect_matches_reference(
    stored, model = "opaka",
    quantities = c("objective", "report$M_a", "report$B0")))
  expect_identical(out$skip, paste0(base, " Not compared: report$M_a, report$B0."))
  expect_length(out$failures, 0L)
})

test_that("§3 no library, no stored values: skip with the reason, nothing built", {
  spec_no_library_env()
  current <- spec_never()
  out <- spec_outcome(expect_matches_reference(current$fun, inputs = spec_opaka_inputs()))
  expect_identical(out$skip, paste0(
    "Not compared with opal 0.2.1 (a model without stored values): ", spec_no_library))
  expect_false(current$called())
  expect_length(out$failures, 0L)
})

test_that("§3 heavy models are skipped without OPAL_EXTENDED_TESTS=true", {
  spec_no_library_env()
  withr::local_envvar(OPAL_REFERENCE_LIBRARY = spec_fake_library(withr::local_tempdir()))
  current <- spec_never()
  for (value in c(NA, "false")) {
    withr::local_envvar(OPAL_EXTENDED_TESTS = value)
    for (model in spec_heavy) {
      out <- spec_outcome(expect_matches_reference(current$fun, model = model))
      expect_identical(out$skip, paste0(
        "Not compared with opal 0.2.1 (", model,
        "): set OPAL_EXTENDED_TESTS=true to run this model."))
    }
  }
  expect_false(current$called())
})

test_that("§3 OPAL_REFERENCE_REQUIRED=true without a library is an error", {
  spec_no_library_env()
  withr::local_envvar(OPAL_REFERENCE_REQUIRED = "true")
  text <- paste0("The opal 0.2.1 reference library is required ",
                 "(OPAL_REFERENCE_REQUIRED=true): ", spec_no_library)
  current <- spec_never()
  for (out in list(
    spec_outcome(expect_matches_reference(current$fun, model = "opaka")),
    spec_outcome(expect_matches_reference(current$fun, inputs = spec_opaka_inputs())),
    spec_outcome(skip_if_no_reference("msy")))) {
    expect_match(out$error, text, fixed = TRUE)
    expect_null(out$skip)
  }
})

test_that("§3/C2 an unusable OPAL_REFERENCE_LIBRARY is an error, never a skip", {
  spec_no_library_env()
  dir <- withr::local_tempdir()
  cases <- list(
    "no opal package" = normalizePath(withr::local_tempdir()),
    "opal 0.2.0" = spec_fake_library(file.path(dir, "old"), version = "0.2.0"),
    "opal 0.2.1 without the v0.2.1 commit" =
      spec_fake_library(file.path(dir, "nosha"), sha = NULL),
    "opal 0.2.1 without the v0.2.1 commit" =
      spec_fake_library(file.path(dir, "sha"), sha = strrep("0", 40)))
  for (i in seq_along(cases)) {
    withr::local_envvar(OPAL_REFERENCE_LIBRARY = cases[[i]])
    text <- paste0("OPAL_REFERENCE_LIBRARY (", cases[[i]], ") is not an opal 0.2.1 ",
                   "library: ", names(cases)[i],
                   ". Run Rscript dev/install-reference-library.R.")
    for (out in list(
      spec_outcome(reference_library()),
      spec_outcome(reference_run(function() 1)),
      spec_outcome(expect_matches_reference(spec_record(), model = "opaka")),
      spec_outcome(skip_if_no_reference("msy")))) {
      expect_match(out$error, text, fixed = TRUE)
      expect_null(out$skip)
    }
  }
})

test_that("§3/C8 a child that loads another opal is an error", {
  skip_if_not_installed("callr")
  spec_no_library_env()
  # An empty package called opal, version 0.2.0, installed in its own library.
  src <- file.path(withr::local_tempdir(), "opal")
  dir.create(src)
  writeLines(c("Package: opal", "Version: 0.2.0", "Title: Stand-in",
               "Description: Stand-in.", "License: GPL-3", "Author: a",
               "Maintainer: a <a@b.invalid>"), file.path(src, "DESCRIPTION"))
  file.create(file.path(src, "NAMESPACE"))
  lib <- normalizePath(withr::local_tempdir())
  utils::install.packages(src, lib = lib, repos = NULL, type = "source", quiet = TRUE)
  expect_true(file.exists(file.path(lib, "opal", "Meta", "package.rds")))
  out <- spec_outcome(reference_run(function() 1, library = lib))
  expect_match(out$error, "The reference child loaded opal 0.2.0 from .+, not 0.2.1 from ")
  expect_match(out$error, basename(lib), fixed = TRUE)
})

test_that("C5 the CRAN skip comes before every other case", {
  spec_no_library_env()
  skip_if(interactive(), "the CRAN rule applies to non-interactive sessions")
  unusable <- normalizePath(withr::local_tempdir())
  current <- spec_never()
  for (library in c(NA, unusable)) {
    withr::local_envvar(NOT_CRAN = "false", OPAL_REFERENCE_LIBRARY = library,
                        OPAL_REFERENCE_REQUIRED = "true")
    for (model in c("opaka", "wcpo_bet")) {
      out <- spec_outcome(expect_matches_reference(current$fun, model = model))
      expect_null(out$error)
      expect_identical(out$skip, paste0("Not compared with opal 0.2.1 (", model,
                                        "): on CRAN."))
    }
    expect_match(spec_outcome(skip_if_no_reference("msy"))$skip, "on CRAN.",
                 fixed = TRUE)
  }
  expect_false(current$called())
})

test_that("C5 an unusable library comes before required and heavy", {
  spec_no_library_env()
  withr::local_envvar(OPAL_REFERENCE_LIBRARY = normalizePath(withr::local_tempdir()))
  current <- spec_never()
  for (required in c(NA, "true")) {
    withr::local_envvar(OPAL_REFERENCE_REQUIRED = required)
    out <- spec_outcome(expect_matches_reference(current$fun, model = "wcpo_bet"))
    expect_null(out$skip)
    expect_match(out$error, "is not an opal 0.2.1 library: no opal package",
                 fixed = TRUE)
  }
  expect_false(current$called())
})

test_that("C5 a required library that is missing comes before heavy", {
  spec_no_library_env()
  withr::local_envvar(OPAL_REFERENCE_REQUIRED = "true")
  current <- spec_never()
  out <- spec_outcome(expect_matches_reference(current$fun, model = "wcpo_bet"))
  expect_null(out$skip)
  expect_match(out$error, "reference library is required", fixed = TRUE)
  expect_false(current$called())
})

test_that("C5 heavy without the switch comes before the stored comparison", {
  spec_no_library_env()
  current <- spec_never()
  out <- spec_outcome(expect_matches_reference(current$fun, model = "io_yft"))
  expect_identical(out$skip, paste0(
    "Not compared with opal 0.2.1 (io_yft): ",
    "set OPAL_EXTENDED_TESTS=true to run this model."))
  expect_false(current$called())
})

test_that("C6 the stored tolerance is printed with format(digits = 3)", {
  spec_no_library_env()
  stored <- reference_stored("opaka")
  text <- function(...) {
    spec_outcome(expect_matches_reference(stored, model = "opaka", ...))$skip
  }
  for (tol in c(0.01, 1 / 3, 0.000123456, 2.5e-5)) {
    expect_match(text(tolerance = tol), fixed = TRUE,
                 paste0("(relative tolerance ", format(tol, digits = 3), ")."))
  }
  expect_match(text(tolerance = 1e-9), "(relative tolerance 1e-06).", fixed = TRUE)
  withr::local_envvar(OPAL_REFERENCE_TOL = "0.0012345")
  expect_match(text(), "(relative tolerance 0.00123).", fixed = TRUE)
})

test_that("C9 a named tolerance on the stored path applies by quantity", {
  spec_no_library_env()
  off <- reference_stored("opaka")
  scaled <- function(x, quantity, by) {
    value <- x$points$start$values[[quantity]]
    spec_set(x, quantity, value * (1 + by))
  }
  run <- function(current, tolerance) {
    spec_outcome(expect_matches_reference(current, model = "opaka",
                                          tolerance = tolerance))
  }
  printed <- function(x) paste0("(relative tolerance ", x, ").")
  # an unnamed quantity stays at reference_tolerance(), not at 0
  near <- scaled(off, "objective", 1e-8)
  expect_length(run(near, c(B0 = 1e-3))$failures, 0L)
  # the named quantity is loosened, the others are not
  far <- scaled(scaled(off, "objective", 1e-4), "B0", 1e-4)
  out <- run(far, c(B0 = 1e-3))
  expect_length(out$failures, 1L)
  expect_match(out$failures, "start objective", fixed = TRUE)
  expect_false(grepl("start B0", out$failures, fixed = TRUE))
  expect_match(out$skip, printed("0.001"), fixed = TRUE)
  # a named value below reference_tolerance() is raised to it
  out <- run(scaled(off, "B0", 1e-8), c(B0 = 1e-12))
  expect_length(out$failures, 0L)
  expect_match(out$skip, printed("1e-06"), fixed = TRUE)
})

test_that("§11 skip_if_no_reference: skip, or invisible TRUE with a library", {
  spec_no_library_env()
  out <- spec_outcome(skip_if_no_reference("msy"))
  expect_identical(out$skip, paste0("Not compared with opal 0.2.1 (msy): ",
                                    spec_no_library))
  spec_names_arg(skip_if_no_reference(), "what")
  withr::local_envvar(OPAL_REFERENCE_LIBRARY = spec_fake_library(withr::local_tempdir()))
  out <- spec_outcome(skip_if_no_reference("msy"))
  expect_null(out$skip)
  expect_identical(out$value, TRUE)
  expect_false(out$visible)
})

# ---- section 5: comparison rules ---------------------------------------------

test_that("§5 tolerance 0: identical values after dropping attributes", {
  expect_true(spec_pair(c(1, 2, 3, 4), c(1, 2, 3, 4)))
  expect_true(spec_pair(matrix(c(1, 2, 3, 4), 2), c(a = 1, b = 2, c = 3, d = 4)))
  expect_false(spec_pair(spec_nudge(c(1, 2, 3)), c(1, 2, 3)))
})

test_that("§5 one unit in the last place in one year of many fails, with counts", {
  r <- spec_record()
  r <- spec_set(r, "spawning_biomass_unfished", rep(100, 200))
  cur <- spec_set(r, "spawning_biomass_unfished", spec_nudge(rep(100, 200), 137L))
  cmp <- reference_compare(cur, r)
  row <- spec_row(cmp, "spawning_biomass_unfished")
  expect_false(row$pass)
  expect_equal(row$n, 200)
  expect_equal(row$n_different, 1)
  expect_gt(row$max_abs, 0)
  expect_equal(row$max_rel, row$max_abs / 100)
  expect_identical(sum(!cmp$pass), 1L)
})

test_that("§5 tolerance > 0: max difference against the largest reference value", {
  expect_true(spec_pair(c(1000, 1.0005), c(1000, 1), 1e-6))
  expect_false(spec_pair(c(1000, 1.002), c(1000, 1), 1e-6))
  # one bad year among many: a mean difference would hide it
  ref <- rep(100, 1000)
  cur <- replace(ref, 500L, 100.01)
  expect_false(spec_pair(cur, ref, 1e-6))
  expect_true(spec_pair(cur, ref, 1e-3))
  # magnitudes: a negative reference scales by its absolute value
  expect_true(spec_pair(c(-1000, 1.0005), c(-1000, 1), 1e-6))
})

test_that("§5 the tolerance applies per point", {
  r <- spec_record()
  r <- spec_set(r, "spawning_biomass", c(1e6, 1), "perturbed")
  r <- spec_set(r, "spawning_biomass", c(1, 1), "start")
  cur <- spec_set(r, "spawning_biomass", c(1, 1.5), "start")
  cmp <- reference_compare(cur, r, "spawning_biomass", 1e-6)
  expect_false(spec_row(cmp, "spawning_biomass")$pass)
  expect_true(spec_row(cmp, "spawning_biomass", "perturbed")$pass)
})

test_that("§5 a named tolerance: unnamed quantities stay at 0", {
  r <- spec_record()
  cur <- spec_set(r, "B0", 90 * (1 + 1e-4))
  cur <- spec_set(cur, "objective", 100 * (1 + 1e-4))
  cmp <- reference_compare(cur, r, tolerance = c(B0 = 1e-3))
  expect_true(spec_row(cmp, "B0")$pass)
  expect_false(spec_row(cmp, "objective")$pass)
  cmp <- reference_compare(cur, r, tolerance = c(B0 = 1e-6, objective = 1e-3))
  expect_false(spec_row(cmp, "B0")$pass)
  expect_true(spec_row(cmp, "objective")$pass)
})

test_that("§5 NA, NaN and Inf on both sides match, on one side fail", {
  specials <- list(NA_real_, NaN, Inf, -Inf)
  for (tol in c(0, 1e-6)) {
    for (s in specials) {
      v <- c(1, s, 3)
      expect_true(spec_pair(v, v, tol), label = paste("both", s, "tol", tol))
      expect_false(spec_pair(v, c(1, 2, 3), tol), label = paste("current", s, tol))
      expect_false(spec_pair(c(1, 2, 3), v, tol), label = paste("reference", s, tol))
    }
    expect_false(spec_pair(c(1, Inf), c(1, -Inf), tol))
  }
  expect_false(spec_pair(c(1, NA), c(1, NaN)))
})

test_that("§5 NA, NaN or Inf shared by both sides does not hide a finite difference", {
  for (s in list(NA_real_, NaN, Inf, -Inf)) {
    expect_false(spec_pair(c(s, 2), c(s, 1), 1e-6), label = paste("with", s))
  }
})

test_that("§5 zero reference values", {
  for (tol in c(0, 1e-6)) {
    expect_true(spec_pair(c(0, 0), c(0, 0), tol))
    expect_false(spec_pair(c(0, 1e-300), c(0, 0), tol))
  }
  expect_true(spec_pair(c(5e-4, 1000), c(0, 1000), 1e-6))
  expect_false(spec_pair(c(2e-3, 1000), c(0, 1000), 1e-6))
})

test_that("C3 max_rel is max|current - reference| over max|reference|", {
  r <- spec_record()
  rel <- function(current, reference, tolerance = 0) {
    cmp <- reference_compare(spec_set(r, "B0", current), spec_set(r, "B0", reference),
                             "B0", tolerance)
    spec_row(cmp, "B0")
  }
  row <- rel(c(-200, 12), c(-200, 10))
  expect_equal(row$max_abs, 2)
  expect_equal(row$max_rel, 0.01)
  expect_identical(rel(c(0, 0), c(0, 0))$max_rel, 0)
  row <- rel(c(0, 1), c(0, 0), 1)
  expect_identical(row$max_rel, Inf)
  expect_false(row$pass)
})

test_that("C3 NA, NaN and infinite values match in kind and position", {
  kinds <- list(NA_real_, NaN, Inf, -Inf)
  for (tol in c(0, 1e-6, 10)) {
    for (i in seq_along(kinds)) {
      a <- kinds[[i]]
      same <- c(a, 2, a)
      expect_true(spec_pair(same, same, tol), label = paste("same", a, tol))
      expect_false(spec_pair(c(a, 2), c(2, a), tol), label = paste("moved", a, tol))
      for (b in kinds[-i]) {
        expect_false(spec_pair(c(1, a), c(1, b), tol), label = paste(a, b, tol))
      }
    }
    expect_false(spec_pair(c(NaN, NA, 1), c(NA, NaN, 1), tol))
    expect_false(spec_pair(c(Inf, -Inf, 1), c(-Inf, Inf, 1), tol))
  }
})

test_that("C4 different par_names are an error", {
  r <- spec_record()
  for (names in list(c("a", "b", "d"), c("b", "a", "c"))) {
    other <- r
    other$par_names <- names
    expect_error(reference_compare(other, r))
    expect_error(reference_compare(other, r, tolerance = 1))
  }
})

test_that("§2 wrong length is a failing row with the note", {
  r <- spec_record()
  cur <- spec_set(r, "spawning_biomass", c(50, 50, 50))
  row <- spec_row(reference_compare(cur, r, tolerance = 1), "spawning_biomass")
  expect_false(row$pass)
  expect_identical(row$note, "length 3, reference 4")
  # a shorter vector whose values would recycle
  cur <- spec_set(r, "spawning_biomass", c(50, 50))
  expect_false(spec_passes(cur, r, "spawning_biomass"))
})

test_that("§2 a quantity missing on either side fails; extra ones are ignored", {
  r <- spec_record()
  gone <- spec_set(r, "B0", NULL)
  row <- spec_row(reference_compare(gone, r, tolerance = 1), "B0")
  expect_false(row$pass)
  expect_identical(row$note, "missing in current")
  row <- spec_row(reference_compare(r, gone, "B0"), "B0")
  expect_false(row$pass)
  expect_identical(row$note, "missing in reference")
  row <- spec_row(reference_compare(r, r, "not_a_quantity"), "not_a_quantity")
  expect_false(row$pass)
  expect_identical(row$note, "missing in reference")
  extra <- spec_set(r, "something_new", 1)
  expect_true(all(reference_compare(extra, r, "all")$pass))
  expect_false("something_new" %in% reference_compare(extra, r, "all")$quantity)
  cmp <- reference_compare(r, extra, "all")
  expect_identical(spec_row(cmp, "something_new")$note, "missing in current")
})

test_that("§2 different point names or different par are an error", {
  r <- spec_record()
  renamed <- r
  names(renamed$points) <- c("start", "other")
  expect_error(reference_compare(renamed, r))
  fewer <- r
  fewer$points$perturbed <- NULL
  expect_error(reference_compare(fewer, r))
  moved <- r
  moved$points$perturbed$par <- spec_nudge(moved$points$perturbed$par, 3L)
  expect_error(reference_compare(moved, r))
  # section 12: at tolerance > 0 par may differ by 1e-12 relative, no more
  expect_true(all(reference_compare(moved, r, tolerance = 1)$pass))
  moved$points$perturbed$par[3L] <- r$points$perturbed$par[3L] * (1 + 1e-9)
  expect_error(reference_compare(moved, r, tolerance = 1))
})

test_that("§2 non-numeric report elements are compared whole, at any tolerance", {
  r <- spec_record()
  lambdas <- list(cpue = c(1, 1), lf = 1, prior_mapped_only = FALSE)
  r <- spec_set(r, "report$lambdas", lambdas)
  row <- spec_row(reference_compare(r, r, "report$lambdas"), "report$lambdas")
  expect_true(row$pass)
  expect_equal(row$n, 1)
  other <- lambdas
  other$lf <- 1 + 1e-12
  cur <- spec_set(r, "report$lambdas", other)
  row <- spec_row(reference_compare(cur, r, "report$lambdas", 1), "report$lambdas")
  expect_false(row$pass)
  expect_equal(row$n, 1)
})

# ---- R50 ---------------------------------------------------------------------

test_that("R50 each reported quantity changed alone, at either point, is caught", {
  r <- spec_record()
  for (quantity in setdiff(spec_quantities, c("objective", "gradient"))) {
    for (point in c("start", "perturbed")) {
      value <- r$points[[point]]$values[[quantity]]
      cur <- spec_set(r, quantity, spec_nudge(value, length(value)), point)
      cmp <- reference_compare(cur, r)
      bad <- cmp[!cmp$pass, ]
      expect_identical(paste(bad$point, bad$quantity), paste(point, quantity))
    }
  }
})

test_that("R50 one quantity of the current engine changed, objective unchanged, fails", {
  spec_no_library_env()
  stored <- reference_stored("opaka")
  current <- reference_record(reference_objective(reference_inputs("opaka")))
  for (quantity in setdiff(spec_quantities, c("objective", "gradient"))) {
    cur <- current
    value <- cur$points$perturbed$values[[quantity]]
    i <- which.max(abs(value))
    value[i] <- value[i] * 1.001
    cur <- spec_set(cur, quantity, value, "perturbed")
    out <- spec_outcome(expect_matches_reference(cur, model = "opaka"))
    expect_length(out$failures, 1L)
    expect_match(out$failures, paste0("perturbed ", quantity, ": 1 of"), fixed = TRUE)
    expect_false(grepl("objective|gradient", out$failures), label = quantity)
  }
})

# A copy of the current model whose unfished recruitment ignores the deviates
# (design.md, "Tried locally" and section 7): do_dynamics() with rdev = 0 in the
# one call that fills number0_ysa.
spec_mutant_model <- function() {
  changed <- 0L
  edit <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("<-")) &&
          grepl("^number0_ysa\\[y \\+ 1", paste(deparse(e[[2]]), collapse = ""))) {
      rhs <- e[[3]]
      if (is.call(rhs) && identical(rhs[[1]], as.name("get_recruitment"))) {
        rhs$rdev <- 0
        e[[3]] <- rhs
        changed <<- changed + 1L
        return(e)
      }
    }
    for (i in seq_along(e)) {
      if (is.call(e[[i]])) e[[i]] <- edit(e[[i]])
    }
    e
  }
  model <- opal::opal_model
  env <- new.env(parent = environment(model))
  dynamics <- get("do_dynamics", envir = environment(model))
  body(dynamics) <- edit(body(dynamics))
  environment(dynamics) <- env
  env$do_dynamics <- dynamics
  environment(model) <- env
  testthat::expect_identical(changed, 1L)
  model
}

spec_mutant_rows <- c("spawning_biomass_unfished", "depletion_dynamic",
                      "recruitment_unfished", "adreport_spawning_biomass_unfished",
                      "adreport_depletion_dynamic")

spec_mutant_record <- function() {
  reference_record(reference_objective(reference_inputs("opaka"),
                                       model = spec_mutant_model()))
}

test_that("§7 mutant: only the unfished quantities differ from the current engine", {
  good <- reference_record(reference_objective(reference_inputs("opaka")))
  cmp <- reference_compare(spec_mutant_record(), good)
  # the perturbed vector has non-zero deviates
  bad <- cmp[!cmp$pass & cmp$point == "perturbed", ]
  expect_setequal(bad$quantity, spec_mutant_rows)
  expect_true(all(cmp$pass[!cmp$quantity %in% spec_mutant_rows]))
  expect_gt(max(bad$max_rel), 0.01)
})

spec_mutant_fails <- function(out) {
  testthat::expect_null(out$error)
  testthat::expect_length(out$failures, 1L)
  for (quantity in spec_mutant_rows) {
    testthat::expect_match(out$failures, paste0("perturbed ", quantity, ": "),
                           fixed = TRUE)
  }
  testthat::expect_false(grepl(
    " (objective|gradient|spawning_biomass|depletion_static|recruitment):",
    out$failures))
}

test_that("§7 mutant: fails against the stored values", {
  spec_no_library_env()
  out <- spec_outcome(expect_matches_reference(spec_mutant_record(), model = "opaka"))
  spec_mutant_fails(out)
  expect_match(out$skip, spec_stored_only, fixed = TRUE)
})

test_that("§7 mutant: fails against live 0.2.1", {
  skip_if_no_reference("opaka")
  out <- spec_outcome(expect_matches_reference(spec_mutant_record(), model = "opaka"))
  spec_mutant_fails(out)
  expect_null(out$skip)
})

# ---- section 6: the stored file ----------------------------------------------

spec_stored_path <- function() test_path("_reference", "opal-0.2.1.rds")

test_that("§6 the stored file: list(meta, models) with every bundled model", {
  expect_true(file.exists(spec_stored_path()))
  s <- readRDS(spec_stored_path())
  expect_named(s, c("meta", "models"))
  expect_setequal(names(s$models), spec_models)
  meta <- as.character(unlist(s$meta))
  expect_true(spec_sha %in% meta)
  for (model in spec_models) {
    r <- s$models[[model]]
    expect_identical(as.character(r$opal_version), "0.2.1", label = model)
    expect_named(r$points, c("start", "perturbed"))
    for (p in r$points) {
      expect_true(all(spec_quantities %in% names(p$values)), label = model)
      expect_identical(length(p$par), length(r$par_names))
      expect_identical(length(p$values$gradient), length(p$par))
      expect_true(is.finite(p$values$objective), label = model)
      expect_true(all(is.finite(p$values$gradient)), label = model)
    }
    expect_identical(
      as.numeric(r$points$perturbed$par),
      as.numeric(reference_points(r$points$start$par)$perturbed), label = model)
    expect_identical(reference_stored(model), r)
  }
})

# The stored values are written in another session than the one that reads them,
# so the input hash has to accept the bundled inputs built anew here.
spec_accepts_stored <- function(model) {
  out <- spec_outcome(expect_matches_reference(reference_stored(model), model = model))
  expect_null(out$error, label = paste(model, "error"))
  expect_length(out$failures, 0L)
  expect_match(out$skip, spec_stored_only, fixed = TRUE, label = model)
}

test_that("§6 the input hash accepts the bundled Opakapaka inputs", {
  spec_no_library_env()
  spec_accepts_stored("opaka")
})

test_that("§6 the input hash accepts the bundled heavy models' inputs", {
  skip_unless_extended()
  spec_no_library_env()
  withr::local_envvar(OPAL_EXTENDED_TESTS = "true")
  for (model in spec_heavy) spec_accepts_stored(model)
})

# What the stored comparison of each model does in a process of its own. With
# `build_first`, the inputs are built and evaluated before they are hashed.
spec_stored_in_child <- function(models, build_first) {
  dev <- requireNamespace("pkgload", quietly = TRUE) && pkgload::is_dev_package("opal")
  root <- if (dev) benchmark_root()
  benchmark_child_process(function(dir, root, models, build_first) {
    if (is.null(root)) library(opal) else pkgload::load_all(root, quiet = TRUE)
    library(testthat)
    setwd(dir)
    for (f in list.files(".", "^helper.*[.]R$")) sys.source(f, envir = globalenv())
    lapply(stats::setNames(models, models), function(model) {
      if (build_first) reference_objective(reference_inputs(model))
      tryCatch(
        {
          expect_matches_reference(reference_stored(model), model = model)
          "compared without a skip"
        },
        skip = function(s) conditionMessage(s),
        error = function(e) conditionMessage(e),
        expectation_failure = function(e) conditionMessage(e))
    })
  }, args = list(getwd(), root, models, build_first),
  env = c(TESTTHAT = "true", NOT_CRAN = "true", OPAL_EXTENDED_TESTS = "true",
          OPAL_REFERENCE_LIBRARY = "", OPAL_REFERENCE_REQUIRED = "",
          R_USER_CACHE_DIR = withr::local_tempdir()))
}

spec_two_processes <- function(models) {
  for (build_first in c(FALSE, TRUE)) {
    seen <- spec_stored_in_child(models, build_first)
    for (model in models) {
      expect_match(seen[[model]], spec_stored_only, fixed = TRUE,
                   label = paste(model, "build first:", build_first))
      expect_match(seen[[model]], "^Reason: Not compared with opal 0.2.1 itself",
                   label = model)
    }
  }
}

test_that("C7 the Opakapaka input hash is the same in two processes", {
  skip_if_not_installed("callr")
  spec_two_processes("opaka")
})

test_that("C7 the heavy models' input hashes are the same in two processes", {
  skip_unless_extended()
  skip_if_not_installed("callr")
  spec_two_processes(spec_heavy)
})

test_that("§10(6) stored values for other inputs fail with the message", {
  spec_no_library_env()
  stored <- reference_stored("opaka")
  env <- environment(reference_stored)
  original <- get("reference_inputs", envir = env)
  withr::defer(assign("reference_inputs", original, envir = env))
  assign("reference_inputs", function(model) {
    x <- original(model)
    x$data$spec_changed <- TRUE
    x
  }, envir = env)
  out <- spec_outcome(expect_matches_reference(stored, model = "opaka"))
  expect_match(paste(c(out$failures, out$error), collapse = "\n"), fixed = TRUE, paste0(
    "Stored 0.2.1 values are for other inputs (opaka); ",
    "run Rscript dev/update-reference-values.R."))
})

test_that("§6 the stored Opakapaka values agree with live 0.2.1 at 1e-6", {
  skip_if_no_reference("opaka")
  cmp <- reference_compare(reference_stored("opaka"), reference_values("opaka"),
                           tolerance = 1e-6)
  expect_true(all(cmp$pass))
})

test_that("§6 the stored heavy-model values agree with live 0.2.1 at 1e-6", {
  skip_unless_extended()
  skip_if_no_reference("heavy models")
  for (model in spec_heavy) {
    cmp <- reference_compare(reference_stored(model), reference_values(model),
                             tolerance = 1e-6)
    expect_true(all(cmp$pass), label = model)
  }
})

# ---- random effects and inputs -----------------------------------------------

test_that("§4 a record with random effects: fixed par, report at last.par", {
  inputs <- spec_random_inputs()
  obj <- reference_objective(inputs)
  expect_false("rdev_y" %in% names(obj$par))
  r <- reference_record(obj)
  expect_identical(r$par_names, names(obj$par))
  expect_identical(length(r$points$start$values$gradient), length(obj$par))
  p <- r$points$perturbed
  obj$fn(p$par)
  obj$gr(p$par)
  rep <- obj$report(obj$env$last.par)
  expect_equal(as.numeric(p$values$spawning_biomass),
               as.numeric(rep$spawning_biomass_y), tolerance = 1e-8)
  expect_equal(as.numeric(p$values$recruitment),
               as.numeric(rep$number_ysa[, 1, 1]), tolerance = 1e-8)
  expect_equal(as.numeric(p$values$adreport_spawning_biomass),
               as.numeric(p$values$spawning_biomass), tolerance = 1e-10)
  # the random effects are at their mode, not at their starting values
  expect_false(isTRUE(all.equal(obj$env$last.par[names(obj$env$last.par) == "rdev_y"],
                                rep(0, 75), check.attributes = FALSE)))
})

test_that("§3 a model with random effects matches 0.2.1 live", {
  skip_if_no_reference("a model without stored values")
  inputs <- spec_random_inputs()
  out <- spec_outcome(expect_matches_reference(
    function() reference_record(reference_objective(inputs)),
    inputs = inputs, quantities = "all"))
  expect_null(out$error)
  expect_null(out$skip)
  expect_length(out$failures, 0L)
  expect_true(all(out$value$pass))
})

test_that("§2 inputs given instead of a model: a changed data list, live", {
  skip_if_no_reference("a model without stored values")
  inputs <- spec_opaka_inputs()
  inputs$random <- NULL # a 0.2.0 list without the element
  inputs$parameters$log_B0 <- inputs$parameters$log_B0 + 0.1
  current <- function() reference_record(reference_objective(inputs))
  out <- spec_outcome(expect_matches_reference(current, inputs = inputs))
  expect_null(out$error)
  expect_length(out$failures, 0L)
  # the reference used these inputs, not the bundled ones
  r <- reference_values(inputs = inputs)
  expect_false(identical(r$points$start$values$objective,
                         reference_values("opaka")$points$start$values$objective))
  r <- spec_set(current(), "B0", current()$points$start$values$B0 * 2)
  out <- spec_outcome(expect_matches_reference(r, inputs = inputs))
  expect_match(out$failures,
               "Differs from opal 0.2.1 (a model without stored values):", fixed = TRUE)
})
