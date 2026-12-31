# THROWAWAY (#301): memory and time of the build against the number of random deviations. args: model n compress
suppressMessages(library(opal)); a <- commandArgs(TRUE); n <- as.integer(a[2]); k <- as.integer(a[3])
Sys.setenv(OPAL_BENCHMARK_ROOT = getwd()); source("tests/testthat/helper-benchmark.R")
quiet <- function(x) suppressMessages(suppressWarnings(x)); tm <- function(e) round(system.time(e)[["elapsed"]], 3)
assignInNamespace(".opal_with_tape_settings", eval(bquote(function(code) {
  old <- TMB::config(DLL = "RTMB"); on.exit(do.call(TMB::config, c(old, list(DLL = "RTMB"))))
  TMB::config(tmbad.sparse_hessian_compress = .(k), DLL = "RTMB"); code })), "opal")
invisible(capture.output(TMB::config(tmbad.sparse_hessian_compress = k, DLL = "RTMB")))
i <- benchmark_inputs(a[1])
cal <- if (a[1] == "opaka") list(first_year = 1949, dt = 1) else list(first_year = 1, dt = 0.25)
cfg <- quiet(opal_from_legacy(i$data, cal, i$parameters, i$map, random = "rdev_y"))
rows <- which(cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$estimate)
if (n < length(rows)) cfg$parameters$estimate[rows[-round(seq(1, length(rows), length.out = n))]] <- FALSE
x <- quiet(opal_obj(opal_setup(cfg, engine = "event_walk"))); before <- benchmark_hwm() / 1024^2
b <- tm(o <- quiet(opal_rtmb(x, fresh = TRUE))); built <- benchmark_hwm() / 1024^2
p <- o$par; f1 <- tm(o$fn(p)); g1 <- tm(o$gr(p)); f <- tm(for (j in 1:3) o$fn(p + j * 1e-10)) / 3; g <- tm(for (j in 1:3) o$gr(p + j * 1e-10)) / 3
H <- o$env$spHess(o$env$last.par.best, random = TRUE)
ops <- .Call(get("InfoADFunObject", asNamespace("RTMB")), o$env$ADFun$ptr)$opstack_size
cat("MEMORY", a, "random", length(o$env$random), "nonzero", length(H@x), "ops", ops, "before MB", round(before), "built MB", round(built), "peak MB", round(benchmark_hwm() / 1024^2), "build s", b, "first", f1, g1, "fn", round(f, 3), "gr", round(g, 3), "\n")
