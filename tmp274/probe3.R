# Temporary (#274 investigation): never merge.
# Under the step's BLAS settings: a BLAS self-check and the start evaluation.
suppressPackageStartupMessages(library(opal))
cat("LAPACK:", La_library(), "\n")
set.seed(1)
for (n in c(8, 40, 120)) {
  A <- matrix(rnorm(n * n), n); B <- matrix(rnorm(n * n), n)
  ref <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) ref[i, j] <- sum(A[i, ] * B[, j])
  S <- crossprod(A)
  refS <- matrix(0, n, n); for (i in 1:n) for (j in 1:n) refS[i, j] <- sum(A[, i] * A[, j])
  ch <- tryCatch(max(abs(crossprod(chol(S + diag(n))) - (S + diag(n)))), error = function(e) NA)
  cat(sprintf("BLAS n=%d gemm err=%.3g syrk err=%.3g chol err=%.3g\n", n,
              max(abs(A %*% B - ref)), max(abs(S - refS)), ch))
}
inputs <- opaka_quickstart_inputs(); map <- inputs$map; parameters <- inputs$parameters
map$log_sigma_r <- NULL; parameters$rdev_y[] <- 0
x <- opal_obj(inputs$data, parameters, map, random = "rdev_y")
data <- opal:::.opal_runtime_data(x$data, x$map, x$parameters)
obj <- RTMB::MakeADFun(opal:::cmb(opal:::opal_model, data), x$parameters, map = x$map,
  random = x$random, silent = TRUE, inner.control = list(maxit = 1000))
try(stop("marker"), silent = TRUE)
t0 <- proc.time()[[3]]; f <- obj$fn(obj$par)
cat(sprintf("START fn=%.17g %.1fs %s\n", f, proc.time()[[3]] - t0,
            if (is.finite(f)) "" else trimws(sub("(?s)^.*\\) : ", "", geterrmessage(), perl = TRUE))))
