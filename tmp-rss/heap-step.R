# Peak memory of building the object of a case, which is where the cases *_fn and *_gr reach their
# peak RSS: one fresh process, as benchmark_child() in the timing A/B up to its first call.
# Rscript heap-step.R <root of the harness> <library> <case> <extra MB held before the case>
#   <collect every n allocations during the build; 0: when R wants> <none|r|native: a real rise>
a <- commandArgs(TRUE)
Sys.setenv(OPAL_BENCHMARK_LAYER = "timing-ab", OPAL_BENCHMARK_ROOT = a[1])
source(file.path(a[1], "tests/testthat/helper-benchmark.R"))
benchmark_load(a[2]); invisible(loadNamespace("bench"))
cells <- function(g, column) g[, which(colnames(g) == column)] * c(56, 8) / 1024^2
mb <- function(g, column) sum(cells(g, column))
g0 <- gc(); idle <- benchmark_hwm() / 1024^2
extra <- as.numeric(a[4]); every <- as.integer(a[5]); rise <- a[6]
# Held like code and data: many small vectors.
ballast <- if (extra > 0) lapply(seq_len(extra * 1024), function(i) numeric(114))
before <- gc(reset = TRUE)
if (every > 0) invisible(gctorture2(every))
# A rise of about 25 MB that is held from the start of the build.
held <- switch(rise, none = NULL, r = lapply(1:100, function(i) rep(1, 32768)),
  native = RTMB::MakeTape(function(x) { for (i in 1:45) x <- sin(x) * 1.01; sum(x) }, rep(0.1, 12000)))
run <- benchmark_operation(a[3])
if (every > 0) invisible(gctorture2(0))
built <- benchmark_hwm() / 1024^2
top <- gc(); invisible(run()); called <- benchmark_hwm() / 1024^2
cat(sprintf("%s,%s,%g,%d,%s,%s,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f\n",
  basename(a[2]), a[3], extra, every, rise, Sys.getenv("R_GC_MEM_GROW", "default"), idle, built - idle,
  called - idle, mb(g0, "used"), mb(before, "used"), mb(top, "used"), mb(top, "max used"),
  mb(top, "max used") - mb(before, "used")))
