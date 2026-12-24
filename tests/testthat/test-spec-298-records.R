# Spec tests of opal #298, part 2 (design.md section 9): records and events. Written from
# dev/ENGINE-SPEC.md and dev/CONFIG-SPEC.md, not from the builder, by another author than the
# builder's. Expected values are worked out by hand in the comments.

r298_quiet <- function(x) suppressMessages(suppressWarnings(x))

r298_bins <- function(fleet, year, count, month = NA_integer_, type = "length",
                      edges = c(10, 20, 30, 40, 50)) {
  data.frame(fleet = fleet, type = type, year = year, month = month,
             bin_lower = edges[-length(edges)], bin_upper = edges[-1], count = count)
}

# The base data: model years 2001-2003; longline and seine (catch in t) and a
# survey (numbers). Length compositions of the longline in every year and of the
# survey in 2002 and 2003, so that steps 2 and 3 have one snapshot each and
# step 1 has none under the legacy preset (ENGINE-SPEC 3.1's event numbers).
r298_counts <- list(longline = list(c(10, 20, 30, 40), c(0, 50, 25, 25), c(5, 5, 80, 10)),
                    survey = list(NULL, c(25, 25, 25, 25), c(10, 40, 40, 10)))

r298_data <- function(seine = c(5, 6, 7), two_indices = FALSE) {
  indices <- data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = c(1, 2, 4),
                        sd_log = 0.2, units = "numbers")
  if (two_indices) {
    indices <- rbind(indices, data.frame(index = "cpue", fleet = "longline", year = 2002:2003,
                                         value = c(5, 8), sd_log = 0.3, units = "t"))
  }
  r298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "seine", "survey"),
                        type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", "numbers")),
    catch = data.frame(fleet = rep(c("longline", "seine"), each = 3), year = rep(2001:2003, 2),
                       value = c(10, 20, 30, seine), units = "t"),
    indices = indices,
    compositions = rbind(
      r298_bins("longline", 2001, r298_counts$longline[[1]]),
      r298_bins("longline", 2002, r298_counts$longline[[2]]),
      r298_bins("longline", 2003, r298_counts$longline[[3]]),
      r298_bins("survey", 2002, r298_counts$survey[[2]]),
      r298_bins("survey", 2003, r298_counts$survey[[3]]))))
}

r298_bio <- function(..., n_age = 5) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(Linf = 40, k = 0.2, t0 = 0), growth_cv = c(0.1, 0.1),
    maturity = c(age_50 = 2, age_95 = 3), length_weight = c(a = 1e-5, b = 3), steepness = 0.8,
    n_age = n_age), list(...), keep.null = TRUE)
  do.call(biology, args)
}

r298_config <- function(data = r298_data(), dt = 1, preset = "legacy", bio = r298_bio(), ...) {
  r298_quiet(opal_config(data, dt = dt, preset = preset, catch_method = "harvest_rate",
                         biology = bio, length_bins = c(start = 10, width = 10, count = 4), ...))
}

# The engine inputs of a configuration that opal_setup() accepts.
r298_inputs <- function(cfg) {
  setup <- r298_quiet(opal_setup(cfg))
  r298_quiet(.opal_engine_inputs(setup$config))
}
# Below setup: for configurations that the 0.2.0 engine cannot run.
r298_build <- function(cfg) r298_quiet(.opal_engine_inputs(cfg))

r298_method <- function(cfg, method) r298_quiet(setting(cfg, "catch_method", method))

# The catch rows of `timing` of a fleet that apply to every step.
r298_catch_row <- function(cfg, fleet) {
  which(cfg$timing$process == "catch" & cfg$timing$target == fleet & is.na(cfg$timing$year))
}

# Two pulses of the longline in step 1: 0.3 at fraction 0 and 0.7 at 0.5.
r298_two_pulses <- function(cfg) {
  row <- cfg$timing[r298_catch_row(cfg, "longline"), ]
  rows <- rbind(row, row)
  rows$step <- 1L
  rows$fraction <- c(0, 0.5)
  rows$share <- c(0.3, 0.7)
  rows$origin <- "user"
  cfg$timing <- rbind(cfg$timing, rows)
  cfg
}

r298_expect_error <- function(expr, class, ...) {
  e <- tryCatch(r298_quiet(expr), error = function(e) e)
  expect_s3_class(e, paste0("opal_", class))
  text <- if (inherits(e, "condition")) conditionMessage(e) else ""
  for (part in c(...)) expect_match(text, part, fixed = TRUE)
  invisible(e)
}

# Tests -------------------------------------------------------------------------------

# Every catch row owns [0, end], with the ends given per fleet.
r298_owned <- function(longline_end, seine_end) {
  cfg <- r298_method(r298_config(), "continuous")
  for (f in list(list("longline", longline_end), list("seine", seine_end))) {
    i <- r298_catch_row(cfg, f[[1]])
    cfg$timing$fraction_end[i] <- f[[2]]
    cfg$timing$origin[i] <- "user"
  }
  cfg
}

test_that("R12: an event inside an owned interval is an error", {
  skip_on_cran()
  cfg <- r298_owned(1, 1)
  cfg$timing$fraction[cfg$timing$process == "index" & cfg$timing$year == 2002] <- 0.5
  r298_expect_error(.opal_engine_inputs(cfg), "setup_catch_interval", "`timing`", "index", "srv",
                    "0.5", "inside the interval")
})

r298_index_config <- function() {
  cfg <- r298_config(r298_data(two_indices = TRUE))
  set <- function(parameter, target, value) {
    i <- which(cfg$parameters$parameter == parameter & cfg$parameters$target == target)
    stopifnot(length(i) == 1L)
    cfg$parameters$init[i] <<- value
    cfg$parameters$lower[i] <<- 0
    cfg$parameters$upper[i] <<- Inf
    cfg$parameters$prior[i] <<- "none"
  }
  set("index_creep", "srv", 0.01)
  set("index_creep", "cpue", 0.02)
  set("index_extra_sd", "srv", 0.1)
  set("index_extra_sd", "cpue", 0.2)
  set("index_hyperstability", "srv", 1)
  set("index_hyperstability", "cpue", 0.8)
  cfg$likelihood$lambda[cfg$likelihood$component == "index" &
                          cfg$likelihood$target == "cpue"] <- 0.5
  cfg
}

test_that("3.4: creep_step follows time, not the order of the rows", {
  skip_on_cran()
  cfg <- r298_index_config()
  cfg$data$indices <- cfg$data$indices[c(4, 2, 5, 3, 1), ]
  x <- r298_build(cfg)
  r <- x$index_records
  d <- cfg$data$indices[r$row, ]
  expect_equal(x$index_obs[r$obs], log(d$value))
  expect_equal(r$creep_step, d$year - ifelse(d$index == "cpue", 2002L, 2001L))
})

# Several rows of a series in one step (review of part 2): the order is that of their
# midpoints, not of month or season numbers.
r298_series <- function(rows, ...) {
  catch <- data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t")
  indices <- data.frame(index = "cpue", fleet = "longline", rows, value = 1, sd_log = 0.2,
                        units = "t")
  quarters <- data.frame(season = rep(1:4, each = 3), month = 1:12)
  r298_config(r298_quiet(opal_data(catch = catch, indices = indices, seasons = quarters)), ...)
}

test_that("3.4: creep_step follows time within a step", {
  skip_on_cran()
  # Model years from July: November 2001 comes before February 2002, both in model year 2002.
  rows <- data.frame(year = c(2001, 2002, 2002, 2003), month = c(11, 2, 11, 2))
  cfg <- r298_series(rows, year_start_month = 7)
  r <- r298_build(cfg)$index_records
  expect_equal(r$creep_step[order(r$row)], 0:3)
  # Model years from January: the first quarter (midpoint mid-February) comes before November.
  rows <- data.frame(year = c(2001, 2001, 2002, 2002), month = c(11, NA, 11, NA),
                     season = c(NA, 1, NA, 1))
  cfg <- r298_series(rows)
  r <- r298_build(cfg)$index_records
  expect_equal(r$creep_step[order(r$row)], c(1, 0, 3, 2))
  # The 0.2.0 inputs count creep in the order November, first quarter (not changed before #301).
  data <- r298_quiet(opal_setup(cfg))$inputs$data
  expect_equal(data$cpue_data$month, c(11, NA, 11, NA))
})

test_that("R17: length and weight samples of one fleet and time share an accumulator", {
  skip_on_cran()
  weights <- c(0, 0.5, 1)
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2002, value = 10, units = "t"),
    compositions = rbind(
      r298_bins("longline", 2001, c(1, 2, 3, 4)), r298_bins("longline", 2002, c(4, 3, 2, 1)),
      r298_bins("longline", 2001, c(5, 5), type = "weight", edges = weights),
      r298_bins("longline", 2002, c(6, 4), type = "weight", edges = weights))))
  cfg <- r298_config(data)
  # The 0.2.0 engine maps weight compositions only with the weight grid settings
  # (two bins of 0.5 kg from 0); the three come together.
  rows <- cfg$settings[rep(1L, 3L), ]
  rows$setting <- c("weight_bin_start", "weight_bin_width", "weight_bin_count")
  rows$value <- list(0, 0.5, 2L)
  cfg$settings <- rbind(cfg$settings, rows)
  x <- r298_inputs(cfg)
  r <- x$composition_records
  expect_equal(nrow(r), 4L)
  expect_equal(nrow(x$accumulators), 2L)
  for (year in 2001:2002) {
    a <- r$accumulator[r$year == year]
    expect_equal(sort(r$type[r$year == year]), c("length", "weight"))
    expect_equal(a[1], a[2])
  }
  expect_false(r$accumulator[r$year == 2001][1] == r$accumulator[r$year == 2002][1])
})

test_that("invariant 8: shuffled rows give the same events and records", {
  skip_on_cran()
  cfg <- r298_two_pulses(r298_index_config())
  y_cfg <- cfg
  reverse <- function(t) if (is.data.frame(t) && nrow(t) > 1L) t[rev(seq_len(nrow(t))), ] else t
  for (name in setdiff(names(y_cfg), c("data", "legacy", "calendar"))) {
    y_cfg[[name]] <- reverse(y_cfg[[name]])
  }
  for (name in c("catch", "indices", "compositions")) {
    y_cfg$data[[name]] <- reverse(y_cfg$data[[name]])
  }
  x <- r298_build(cfg)
  y <- r298_build(y_cfg)
  for (name in c("steps", "events", "removals", "versions", "accumulators",
                 "composition_records", "schemes", "index_obs", "comp_obs", "parameters",
                 "settlement", "deviation_map")) {
    expect_equal(y[[name]], x[[name]], ignore_attr = "row.names", label = name)
  }
  others <- setdiff(names(x$index_records), "row")
  expect_equal(y$index_records[others], x$index_records[others], ignore_attr = "row.names")
  key <- function(data, row) paste(data$index, data$year)[row]
  expect_equal(key(y_cfg$data$indices, y$index_records$row),
               key(cfg$data$indices, x$index_records$row))
})
