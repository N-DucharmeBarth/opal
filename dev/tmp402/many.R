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
    u <- x$points[[p]]$values[[q]]; v <- y$points[[p]]$values[[q]]
    if (!identical(as.numeric(u), as.numeric(v))) { bad <- TRUE
      cat("  DIFF", label, what, p, q, sum(u != v), "of", length(u), "max abs", max(abs(u - v)), "\n") }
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
