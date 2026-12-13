# Temporary (#274 investigation): never merge.
# On the failing CPU: which inner settings make the start evaluation succeed?
suppressPackageStartupMessages({library(opal); library(Matrix)})
cat("BLAS:", extSoftVersion()[["BLAS"]], " LAPACK:", La_library(), "\n")
print(sessionInfo()$BLAS); print(sessionInfo()$LAPACK)
inputs <- opaka_quickstart_inputs(); map <- inputs$map; parameters <- inputs$parameters
map$log_sigma_r <- NULL; parameters$rdev_y[] <- 0
x <- opal_obj(inputs$data, parameters, map, random = "rdev_y")
data <- opal:::.opal_runtime_data(x$data, x$map, x$parameters)
make <- function(ic) RTMB::MakeADFun(opal:::cmb(opal:::opal_model, data), x$parameters,
  map = x$map, random = x$random, silent = TRUE, inner.control = ic)
variants <- list(
  default = list(maxit = 1000),
  tol10 = list(maxit = 1000, tol10 = -Inf),
  super_false = list(maxit = 1000, super = FALSE),
  super_false_tol10 = list(maxit = 1000, super = FALSE, tol10 = -Inf),
  default_again = list(maxit = 1000))
for (nm in names(variants)) {
  obj <- make(variants[[nm]])
  t0 <- proc.time()[[3]]
  try(stop("marker"), silent = TRUE)
  f <- obj$fn(obj$par)
  err <- if (!is.finite(f)) geterrmessage() else ""
  g <- if (is.finite(f)) obj$gr(obj$par) else NA
  cat(sprintf("VARIANT %-18s fn=%.17g gr_finite=%s %.1fs %s\n", nm, f, all(is.finite(g)),
              proc.time()[[3]] - t0, trimws(err)))
}
# Is the Hessian at the (default-CPU) inner optimum positive definite here?
obj <- make(list(maxit = 1000, super = FALSE)); f <- obj$fn(obj$par)
env <- obj$env; H <- env$spHess(env$last.par.best, random = TRUE)
cat("eigen range (LAPACK):", range(eigen(as.matrix(H), symmetric = TRUE, only.values = TRUE)$values), "\n")
for (s in c(TRUE, FALSE)) {
  L <- Cholesky(H, super = s, perm = TRUE, LDL = FALSE)
  ok <- tryCatch({L2 <- update(L, H); TRUE}, error = function(e) conditionMessage(e))
  cat("Cholesky super =", s, ":", ok, "\n")
}
# The first damped step: H + t I factorisations around t = 1/u - 1.
p0 <- env$par; p0[env$random] <- 0
H0 <- env$spHess(p0, random = TRUE)
ev0 <- eigen(as.matrix(H0), symmetric = TRUE, only.values = TRUE)$values
cat("start eigen range:", range(ev0), "\n")
for (s in c(TRUE, FALSE)) {
  L <- Cholesky(H0 + Diagonal(nrow(H0)) * 100, super = s)
  for (t in c(30, 40, 42, 43, 44, 45, 50, 60, 100)) {
    ok <- tryCatch({update(L, H0, mult = t); "ok"}, error = function(e) "FAIL")
    cat(sprintf("super=%s t=%g %s; ", s, t, ok))
  }
  cat("\n")
}
