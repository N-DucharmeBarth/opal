# Helpers of the spec tests for #359 and #368. Written from the brief and the
# accepted design only.

# Runs `expr`, muffling and keeping every warning and message.
spec359_conditions <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(expr,
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      seen[[length(seen) + 1L]] <<- m
      invokeRestart("muffleMessage")
    })
  list(value = value, conditions = seen)
}

# The conditions of class opal_<id> that `expr` raises.
spec359_raised <- function(expr, id) {
  Filter(function(c) inherits(c, paste0("opal_", id)), spec359_conditions(expr)$conditions)
}

# A start of an object path fit that only has to begin.
spec359_start <- function(x) {
  opal_fit(x, n_passes = 1L, control = list(iter.max = 1L, eval.max = 2L), check = FALSE)
}
