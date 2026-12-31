# THROWAWAY (#301): cost of a model with random recruitment deviations. args: model engine compress
suppressMessages(library(opal)); a <- commandArgs(TRUE); k <- as.integer(a[3])
Sys.setenv(OPAL_BENCHMARK_ROOT = getwd()); source("tests/testthat/helper-benchmark.R")
quiet <- function(x) suppressMessages(suppressWarnings(x))
say <- function(...) { cat("LAPLACE", a, ..., "\n"); flush(stdout()) }
hwm <- function() round(benchmark_hwm() / 1024^2)
assignInNamespace(".opal_with_tape_settings", eval(bquote(function(code) {
  old <- TMB::config(DLL = "RTMB"); on.exit(do.call(TMB::config, c(old, list(DLL = "RTMB"))))
  TMB::config(tmbad.sparse_hessian_compress = .(k), DLL = "RTMB"); code })), "opal")
invisible(capture.output(TMB::config(tmbad.sparse_hessian_compress = k, DLL = "RTMB")))
i <- benchmark_inputs(a[1])
cal <- if (a[1] == "opaka") list(first_year = 1949, dt = 1) else list(first_year = 1, dt = 0.25)
cfg <- quiet(opal_from_legacy(i$data, cal, i$parameters, i$map, random = "rdev_y"))
x <- quiet(opal_obj(opal_setup(cfg, engine = a[2])))
tm <- function(e) system.time(e)[["elapsed"]]
say("build", tm(o <- quiet(opal_rtmb(x, fresh = TRUE))), "MB", hwm())
p <- o$par; say("first fn", tm(v <- o$fn(p)), "gr", tm(o$gr(p)), "value", format(as.numeric(v), digits = 12), "fixed", length(p), "random", length(o$env$random))
n <- if (a[1] == "opaka") 40 else 5
for (r in 1:3) say("round", r, "fn", tm(for (j in 1:n) o$fn(p + j * 1e-10)) / n, "gr", tm(for (j in 1:n) o$gr(p + j * 1e-10)) / n)
calls <- table(character()); f <- o$env$f
o$env$f <- function(..., order = 0, type = "ADdouble") { key <- paste0(type, order); calls[key] <<- (if (is.na(calls[key])) 0 else calls[key]) + 1; f(..., order = order, type = type) }
try({ o$gr(p + 1e-6); say("inner calls of one gr:", paste(names(calls), calls, collapse = ", ")) })
o$env$f <- f; say("MB", hwm())
rm(o); invisible(gc())
opal_clear_cache()
t <- tm(fit <- quiet(opal_fit(x)))
say("fit s", t, "objective", format(fit$fit$opt$objective, digits = 12), "convergence", fit$fit$opt$convergence, "evaluations", fit$fit$opt$evaluations, "MB", hwm())
