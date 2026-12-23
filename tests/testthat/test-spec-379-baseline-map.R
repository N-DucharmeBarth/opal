# Specification tests of #379, point 4: the bundled map and bounds of
# model = "baseline" are not used for another parameter layout, and a message
# says so (id `obj_bundled_map_unused`). Written from the issue and the design
# only. Each build of this model takes seconds, so the builds are few.

spec379_map_id <- "obj_bundled_map_unused"

spec379_kmult <- function() {
  data <- opal_baseline_data
  data$k_mult_ages <- c(2L, 3L)
  list(data = data,
       parameters = spec379_quiet(get_parameters(data = data, model = "opal_baseline")))
}

spec379_sel_free <- function(x) sum(x$build$active_names |> grepl(pattern = "par_sel"))

test_that("K multipliers: one message, and the printed call keeps the bundled map", {
  case <- spec379_kmult()
  out <- spec379_capture(
    opal_build(opal_obj(case$data, case$parameters, model = "baseline")), spec379_map_id)
  expect_identical(out$n, 1L)
  expect_match(out$text, "log_k_mult", fixed = TRUE)
  expect_identical(spec379_sel_free(out$value), 0L)
  # Once per build: nothing on a built object.
  expect_identical(spec379_capture(opal_build(out$value), spec379_map_id)$n, 0L)
  calls <- spec379_calls(out$text, start = "opal_obj(")
  calls <- calls[grepl("opal_baseline_map", calls)]
  expect_identical(length(calls), 1L)
  if (length(calls) != 1L) return(invisible(NULL))  # already failed above
  env <- new.env(parent = globalenv())
  env$data <- case$data
  env$parameters <- case$parameters
  kept <- spec379_capture(opal_build(eval(parse(text = calls), envir = env)), spec379_map_id)
  expect_identical(spec379_sel_free(kept$value), 21L)
  # The map is supplied now: only the bounds are named, and the map call is
  # not offered again.
  expect_identical(kept$n, 1L)
  expect_match(kept$text, "bounds")
  expect_no_match(kept$text, "opal_baseline_map[", fixed = TRUE)
})


test_that("the bundled layout is silent", {
  out <- spec379_capture(opal_build(opal_obj(opal_baseline_data, model = "baseline")),
                         spec379_map_id)
  expect_identical(out$n, 0L)
  expect_identical(spec379_sel_free(out$value), 21L)
})
