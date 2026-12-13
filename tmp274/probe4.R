# Temporary (#274 investigation): never merge.
suppressPackageStartupMessages(library(opal))
cat("OPENBLAS_CORETYPE=", Sys.getenv("OPENBLAS_CORETYPE"), "\n")
cat("faults:", opal:::.opal_blas_faulty(), "\n")
inputs <- opaka_quickstart_inputs(); map <- inputs$map; parameters <- inputs$parameters
map$log_sigma_r <- NULL; parameters$rdev_y[] <- 0
x <- opal_obj(inputs$data, parameters, map, random = "rdev_y")
b <- tryCatch(opal_build(x), error = function(e) e)
if (inherits(b, "error")) cat("BUILD ERROR:", conditionMessage(b), "\n") else {
  cat("BUILD ok", b$build$objective, "\n")
  # The article's random chunk.
  fit_one <- opal_fit(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map)), check = FALSE)
  parameters <- fit_one$fit$parameters; parameters$rdev_y[] <- 0
  parameters$log_sigma_r <- inputs$parameters$log_sigma_r
  random <- opal_build(opal_obj(inputs$data, parameters, map, random = "rdev_y"))
  random <- opal_update(random, phases = opal_phases(random, log_sigma_r = 2, rdev_y = 2))
  fit_random <- opal_fit(random, check = FALSE)
  print(opal_phase_records(fit_random)[, c("phase", "free", "objective")])
  cat("sigma_R", exp(fit_random$fit$opt$par[["log_sigma_r"]]), "\n")
}
