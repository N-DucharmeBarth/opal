# Throwaway (PR 402): Opakapaka with random = "rdev_y", this opal against 0.2.1 in a child, many times.
a <- commandArgs(TRUE); root <- normalizePath(a[1]); label <- a[2]; n <- as.integer(a[3])
suppressMessages(pkgload::load_all(root, quiet = TRUE, helpers = FALSE))
setwd(file.path(root, "tests/testthat")); library(testthat)
for (f in list.files(".", "^helper.*R$")) source(f)
inputs <- reference_inputs("opaka"); inputs$random <- "rdev_y"
rec <- function(inputs) {
  obj <- reference_objective(inputs); r <- reference_record(obj)
  # the gradient at the last point again, after the values were read
  r$again <- as.vector(obj$gr(r$points$perturbed$par)); r
}
show <- function(x, y, what) {
  bad <- FALSE
  for (p in names(x$points)) for (q in names(x$points[[p]]$values)) {
    u <- unlist(x$points[[p]]$values[[q]]); v <- unlist(y$points[[p]]$values[[q]])
    if (!identical(as.vector(u), as.vector(v))) { bad <- TRUE
      same <- length(u) == length(v) && is.numeric(u) && is.numeric(v)
      cat("  DIFF", label, what, p, q, if (same) c(sum(u != v, na.rm = TRUE), "of", length(u), "max abs",
          max(abs(u - v), na.rm = TRUE)) else "not comparable", "\n") }
  }
  bad
}
cnt <- c(this_vs_child = 0, child_vs_child = 0, this_vs_this = 0, again = 0); first <- NULL
for (i in seq_len(n)) {
  s <- rec(inputs); o <- reference_run(rec, list(inputs)); o2 <- reference_run(rec, list(inputs))
  if (is.null(first)) first <- s
  cnt <- cnt + c(show(s, o, "this-child"), show(o, o2, "child-child"), show(s, first, "this-first"),
                 any(s$again != s$points$perturbed$values$gradient))
}
cat("COUNT", label, "n", n, paste(names(cnt), cnt), "digest", digest::digest(lapply(first$points, `[[`, "values")), "\n")
