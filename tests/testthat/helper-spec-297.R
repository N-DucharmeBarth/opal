# Fixtures of test-spec-297-forms.R (opal #297, one form registry). The slot
# conversions below are typed from dev/CONFIG-SPEC.md section 5.12a, not taken
# from the package.

spec297_data <- function(compositions = TRUE) {
  data <- list(
    fleets = data.frame(fleet = c("ll", "ps"), type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(c("ll", "ps"), each = 3), year = rep(2001:2003, 2),
                       value = c(120, 135, 110, 50, 60, 55), units = "t"),
    indices = data.frame(index = "cpue", fleet = "ll", year = 2001:2003,
                         value = c(1.2, 1, 0.8), sd_log = 0.2))
  if (compositions) {
    data$compositions <- data.frame(
      fleet = rep(c("ll", "ps"), each = 8), type = "length", year = 2002L,
      bin_lower = rep(seq(10, 80, 10), 2), bin_upper = rep(seq(20, 90, 10), 2),
      count = c(1, 3, 10, 30, 40, 20, 8, 2, 5, 20, 40, 30, 10, 5, 2, 1))
  }
  do.call(opal_data, data)
}

# Ten 10 cm bins (midpoints 15 to 105) and ages 1 to 15, default preset.
spec297_config <- function(compositions = TRUE, biology_inputs = TRUE, grid = TRUE) {
  args <- list(spec297_data(compositions), dt = 1, catch_method = "harvest_rate")
  if (biology_inputs) {
    args$biology <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                            growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                            length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = 15)
  }
  if (grid) args$length_bins <- c(start = 10, width = 10, count = 10)
  suppressMessages(suppressWarnings(do.call(opal_config, args)))
}

spec297_mids <- seq(15, 105, 10)
spec297_mu <- mean(spec297_mids)
spec297_s <- stats::sd(spec297_mids)

# Engine slot value `p` of a slot of `kind` as its natural value (5.12a).
spec297_natural <- function(p, kind, mu = spec297_mu, s = spec297_s) {
  mapply(function(p, kind) {
    switch(kind, loc = mu + p * s, width = exp(p) * s, dnwidth = s * sqrt(log(2) * exp(p)),
           prob = 1 / (1 + exp(-p)), shape = exp(p), unused = p)
  }, p, kind, USE.NAMES = FALSE)
}

spec297_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# The value of `expr` and the conditions it raised.
spec297_capture <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      seen[[length(seen) + 1L]] <<- e
      NULL
    }),
    message = function(m) {
      seen[[length(seen) + 1L]] <<- m
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
  list(value = value, conditions = seen)
}

# The text of the condition of class `opal_<id>` raised by `expr`, or
# character() when none was.
spec297_text <- function(expr, id) {
  seen <- spec297_capture(expr)$conditions
  hit <- Filter(function(x) inherits(x, paste0("opal_", id)), seen)
  vapply(hit, function(x) sub("\n$", "", conditionMessage(x)), character(1))
}

# The condition opal_setup() stops with (NULL when it does not).
spec297_setup_error <- function(cfg) {
  tryCatch({
    spec297_quiet(opal_setup(cfg))
    NULL
  }, error = function(e) e)
}

spec297_rows <- function(cfg, version = "ll", quantity = "selectivity_length") {
  p <- cfg$parameters
  out <- p[p$quantity == quantity & p$version %in% version, , drop = FALSE]
  row.names(out) <- NULL
  out
}

spec297_which <- function(cfg, parameter, version = "ll") {
  which(cfg$parameters$parameter == parameter & cfg$parameters$version %in% version)
}

# Registers a form for the rest of the calling test (design.md section 4).
spec297_local_form <- function(quantity, form, entry, env = parent.frame()) {
  ns <- asNamespace("opal")
  forms <- get(".opal_forms", ns)
  forms[[quantity]]$forms[[form]] <- entry
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

spec297_two_slot <- function(...) {
  .opal_form_entry(
    parameters = "selectivity",
    engine = function(x, par) stats::plogis((x - par[1]) / exp(par[2])),
    slots = .opal_form_slot_table(slot = c("mid", "spread"), kind = c("loc", "width"),
                                  estimate = TRUE), ...)
}

# Option rows set the count; a form with options is called as
# f(x, par, options) (design.md section 9.2).
spec297_knots <- function(knots = c(30, 60, 90), ...) {
  .opal_form_entry(
    parameters = "toy_value", count = "toy_knot", options = list(toy_knot = knots),
    estimate = "toy_value",
    engine = function(x, par, options) stats::approx(options$toy_knot, par, x, rule = 2)$y, ...)
}
