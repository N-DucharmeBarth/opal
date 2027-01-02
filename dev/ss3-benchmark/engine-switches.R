# opal's new engine with catch, sizes and the commercial index within the year, for the fits of the
# article. This is NOT opal: it rewrites the engine's table of events and replaces one function of
# the loaded package, for this session only. Stage 6 of dev/DESIGN.md is to do it properly.

.switch <- local({
  namespace <- asNamespace("opal")
  original <- get(".opal_engine_curves", namespace)
  check <- get(".opal_engine_check", namespace)
  put <- function(name, value) {
    unlockBinding(name, namespace)
    assign(name, value, envir = namespace)
    lockBinding(name, namespace)
  }
  list(
    on = function() {
      # Biology 1 is that of the start of the year, biology 2 with growth half a year on.
      put(".opal_engine_curves", function(parameters, inputs, with_maturity = FALSE) {
        if (is.null(inputs$two_biologies)) return(original(parameters, inputs, with_maturity))
        start <- inputs
        start$events$biology[!is.na(start$events$biology)] <- 1L
        middle <- start
        middle$options$first_growth_age <- middle$options$first_growth_age + 0.5
        curves <- original(parameters, start, with_maturity)
        later <- original(parameters, middle, with_maturity)
        for (name in c("biology", "selectivity", "selected_weight")) {
          curves[[name]] <- c(curves[[name]][1], later[[name]][1])
        }
        curves
      })
      put(".opal_engine_check", function(inputs) invisible())
    },
    off = function() {
      put(".opal_engine_curves", original)
      put(".opal_engine_check", check)
    })
})

# The engine's inputs with the catch in `pulses` equal parts, at (k - 1/2) / pulses of the year and
# with the sizes of its middle, and the index `late_index` in the middle of the year.
within_year <- function(inputs, pulses, late_index) {
  events <- inputs$events
  index <- inputs$index_records
  late <- which(index$index == late_index)
  at <- (seq_len(pulses) - 0.5) / pulses
  new <- removals <- list()
  renumbered <- rep(NA_integer_, max(events$event))      # by the old number
  add <- function(row, fraction, until = NA, biology = row$biology) {
    id <- length(new) + 1L
    renumbered[row$event] <<- id
    row[c("event", "fraction", "fraction_end", "biology")] <- list(id, fraction, until, biology)
    new[[id]] <<- row
    id
  }
  for (rows in split(events, events$step)) {
    of <- function(kind) rows[rows$kind %in% kind, ]
    each <- function(x, ...) for (i in seq_len(nrow(x))) add(x[i, ], ...)
    survival <- of("survival")
    if (!nrow(survival)) {                               # before the first year
      for (i in seq_len(nrow(rows))) add(rows[i, ], rows$fraction[i], rows$fraction_end[i])
      next
    }
    seen <- of("index")
    each(seen[!seen$ref %in% late, ], 0)
    each(of("snapshot"), 0)
    last <- 0
    until <- function(time) if (time > last) {
      add(survival, last, time)
      last <<- time
    }
    for (time in sort(unique(c(at, 0.5)))) {
      until(time)
      if (time == 0.5) each(seen[seen$ref %in% late, ], 0.5, biology = 2L)
      if (time %in% at) {
        removal <- of("removal")
        taken <- inputs$removals[inputs$removals$event == removal$event, ]
        taken$event <- add(removal, time, biology = 2L)
        taken$catch <- taken$catch / pulses
        removals[[length(removals) + 1L]] <- taken
      }
    }
    until(1)
    rest <- rows[!rows$kind %in% c("index", "snapshot", "removal", "survival"), ]
    for (i in seq_len(nrow(rest))) add(rest[i, ], rest$fraction[i], rest$fraction_end[i])
  }
  inputs$two_biologies <- TRUE
  inputs$events <- do.call(rbind, new)
  inputs$removals <- do.call(rbind, removals)
  inputs$index_records$event <- renumbered[index$event]
  inputs$settlement$event <- renumbered[inputs$settlement$event]
  for (i in seq_len(nrow(inputs$accumulators))) {
    number <- inputs$accumulators$accumulator[i]
    by <- c(inputs$removals$event[which(inputs$removals$accumulator == number)],
            inputs$events$event[inputs$events$kind == "snapshot" & inputs$events$ref == number])
    inputs$accumulators[i, c("open", "close")] <- range(by)
  }
  inputs
}

# The best fit of `inputs` from several starts around `start`, with the map and the bounds of the
# opal_obj `x`.
fit_engine <- function(x, inputs, start = x$parameters, map = x$map, n_jitter = 3L) {
  objective <- getFromNamespace(".opal_engine_objective", "opal")
  once <- function(start) {
    tape <- RTMB::MakeADFun(function(p) objective(p, inputs), start, map = map, silent = TRUE)
    # The object's own bounds, without those of a parameter that `map` holds.
    bounds <- lapply(opal_build(x)$bounds[c("lower", "upper")], function(b) {
      b[sub("\\[.*", "", names(b)) %in% names(tape$par)]
    })
    control <- list(eval.max = 1e4, iter.max = 1e4)
    par <- tape$par
    for (tolerance in c(1e-10, 1e-13)) {
      par <- nlminb(par, tape$fn, tape$gr, lower = bounds$lower, upper = bounds$upper,
                    control = c(control, rel.tol = tolerance))$par
    }
    # Newton steps until they no longer move a parameter: with a very small SD of the indices the
    # objective is so steep that its gradient cannot be made small, but the estimates still settle.
    for (k in 1:20) {
      hessian <- tape$he(par)
      step <- solve(hessian, as.numeric(tape$gr(par)))
      par <- par - step
      if (max(abs(step)) < 1e-9) break
    }
    parameters <- tape$env$parList(par)
    walk <- getFromNamespace(".opal_engine", "opal")(parameters, inputs)
    list(objective = tape$fn(par), gradient = max(abs(tape$gr(par))), step = max(abs(step)),
         positive_hessian = all(eigen(hessian, TRUE, TRUE)$values > 0), par = par, parameters = parameters,
         B0 = exp(parameters$log_B0), spawning = as.numeric(walk$spawning_output)[1:75])
  }
  free <- if (is.null(map$par_sel)) seq_along(start$par_sel) else which(!is.na(map$par_sel))
  starts <- c(list(start), lapply(seq_len(n_jitter), function(seed) {
    set.seed(seed)
    start$par_sel[free] <- start$par_sel[free] + rnorm(length(free), 0, 0.3)
    start
  }))
  fits <- lapply(starts, function(s) tryCatch(suppressWarnings(once(s)), error = function(e) NULL))
  fits <- Filter(function(f) !is.null(f) && is.finite(f$objective) && f$step < 1e-5 && f$positive_hessian,
                 fits)
  objectives <- vapply(fits, `[[`, 0, "objective")
  best <- fits[[which.min(objectives)]]
  # How many of the starts end there.
  best$same <- sprintf("%d of %d", sum(objectives - min(objectives) < 1e-4), length(starts))
  best
}
