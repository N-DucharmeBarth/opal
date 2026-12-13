# Temporary (#274 investigation): never merge.
# Inner Newton path of the phased-estimation `random` start, and opal_build().
suppressPackageStartupMessages(library(opal))
inputs <- opaka_quickstart_inputs(); map <- inputs$map; parameters <- inputs$parameters
map$log_sigma_r <- NULL; parameters$rdev_y[] <- 0
x <- opal_obj(inputs$data, parameters, map, random = "rdev_y")
data <- opal:::.opal_runtime_data(x$data, x$map, x$parameters)
for (rep in 1:3) {
  obj <- RTMB::MakeADFun(opal:::cmb(opal:::opal_model, data), x$parameters, map = x$map,
    random = x$random, silent = FALSE, inner.control = list(maxit = 1000, trace = 1))
  out <- capture.output(f <- obj$fn(obj$par))
  cat(sprintf("rep %d fn=%.17g iterations=%d\n", rep, f, length(grep("^iter:", out))))
  if (rep == 1 || !is.finite(f)) writeLines(paste("  ", out))
  g <- obj$gr(obj$par)
  cat(sprintf("rep %d gr finite=%s sum=%.17g\n", rep, all(is.finite(g)), sum(g)))
  b <- tryCatch({opal_build(x); "ok"}, error = function(e) conditionMessage(e))
  cat("rep", rep, "opal_build:", b, "\n")
}
