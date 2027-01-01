# The gate's own child process (benchmark_child_process(), benchmark_child()), one at a time, with
# an allocation held before the case, a collection at every n allocations while the object is
# built, or a real rise of 25 MB. Rscript child.R <BASE library> <HEAD library> [quick]
a <- commandArgs(TRUE)
Sys.setenv(OPAL_BENCHMARK_LAYER = "timing-ab", OPAL_BENCHMARK_ROOT = normalizePath("."))
source("tests/testthat/helper-benchmark.R")
one <- function(library, extra = 0, every = 0, rise = "none", idle = FALSE, case = "io_yft_fn") {
  out <- benchmark_child_process(function(root, library, extra, every, rise, idle, case) {
    source(file.path(root, "tests/testthat/helper-benchmark.R"), local = globalenv())
    original <- benchmark_operation
    benchmark_operation <<- function(case, ...) {
      held <<- if (extra > 0) lapply(seq_len(extra * 1024), function(i) numeric(114))
      if (every > 0) { gctorture2(every); on.exit(gctorture2(0)) }
      risen <<- switch(rise, none = NULL, r = lapply(1:100, function(i) rep(1, 32768)),
        native = RTMB::MakeTape(function(x) { for (i in 1:45) x <- sin(x) * 1.01; sum(x) },
                                rep(0.1, 12000)))
      original(case, ...)
    }
    x <- benchmark_child(if (!idle) case, library, 20L, idle, FALSE)
    (if (idle) x$hwm else x$value[x$metric == "peak_rss_bytes"]) / 1024^2
  }, args = list(benchmark_root(), library, extra, every, rise, idle, case),
  env = c(OPAL_BENCHMARK_ROOT = benchmark_root(), TMPDIR = tempdir()))
  cat(sprintf("child,%s,%s,%g,%d,%s,%.1f\n", basename(library), if (idle) "idle" else case,
              extra, as.integer(every), rise, out))
}
both <- function(...) for (l in a[1:2]) one(l, ...)
if (length(a) > 2) { both(idle = TRUE); both(); both(every = 1e5); both(every = 1e5, rise = "r"); quit() }
for (i in 1:8) both(idle = TRUE)
for (i in 1:5) { both(); both(every = 1e5) }
for (e in c(0.25, 0.5, 1, 2, 4, 8)) for (i in 1:2) both(extra = e)
for (e in c(0.5, 2, 8)) both(extra = e, every = 1e5)
for (r in c("r", "native")) for (i in 1:3) { both(rise = r); both(every = 1e5, rise = r) }
