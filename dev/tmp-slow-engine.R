# THROWAWAY (#301): makes the tape of the engine "event_walk" about a quarter slower.
f <- "R/engine-objective.R"; x <- readLines(f)
at <- which(x == "  Reduce(`+`, objective_terms)"); stopifnot(length(at) == 1L)
x[at] <- paste("  pad <- sum(parameters$rdev_est); big <- length(unlist(parameters)) > 300;",
  "for (i in seq_len(if (big) SLOWBIG else SLOWSMALL)) pad <- sin(pad);",
  "Reduce(`+`, objective_terms) + 1e-30 * pad")
x <- sub("SLOWBIG", "120000L", sub("SLOWSMALL", "12000L", x)); writeLines(x, f)
