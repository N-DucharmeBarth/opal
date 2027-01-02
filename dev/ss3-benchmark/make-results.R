# The stored results of vignettes/opal-ss3-benchmark.qmd, inst/extdata/opaka_ss3_benchmark.rds.
# From the package root, with opal installed:
#   Rscript dev/ss3-benchmark/make-results.R <folder with Report.sso of the estimation model>
#
# The folder is the run behind opaka_truth$em (Opaka_simulation project, 26 May 2026, without
# growth platoons, fitted to 1949-2048); it is not in the package. The model of the article is not
# repeated here: its code is read from the article.
library(opal)
here <- "dev/ss3-benchmark"
for (file in c("ss3-report.R", "test-model.R", "engine-switches.R")) source(file.path(here, file))
quiet <- function(x) suppressWarnings(suppressMessages(x))
em <- read_em(commandArgs(TRUE)[1])
ss3 <- list(B0 = 4785.86, numbers_1949 = em$N[1, ], recruits = em$ts[2:76, "recruits"],
            spawning = em$ts[1:75, "ssb"])
stopifnot(max(abs(ss3$spawning / opaka_truth$em$sprseries$SSB[match(1949:2023,
                                   opaka_truth$em$sprseries$Yr)] - 1)) < 1e-4)

# The chunks of the article that build and prepare its model.
code <- tempfile(fileext = ".R")
knitr::purl("vignettes/opal-ss3-benchmark.qmd", code, documentation = 1L, quiet = TRUE)
lines <- readLines(code)
chunk <- function(label) {
  from <- grep(paste0("label: ", label, "$"), lines)
  to <- c(grep("^## ----", lines), length(lines) + 1L)
  eval(parse(text = lines[from:(min(to[to > from]) - 1L)]), globalenv())
}
quiet(for (label in c("data", "model", "put-in", "to-fit")) chunk(label))

# 1. At the estimates of Stock Synthesis: the test model, one change at a time ----------------
test_model <- function(catch, sizes, width = 1) {
  tails <- if (catch == "continuous" && sizes == 0.5) "accumulate" else "renormalise"
  run(em$N[1, ], ss3$recruits, em$ts[1:75, c("dead1", "dead2")], em$bio$matfec,
      fleet_curves(sizes, width, "selected", tails), catch)
}
calculation <- list(opal = test_model("start", 0), catch = test_model("middle", 0),
                    sizes = test_model("start", 0.5), both = test_model("middle", 0.5),
                    ss3 = test_model("continuous", 0.5))
# With all its choices it is Stock Synthesis: numbers at age, catch at age.
agreement <- c(numbers = max(abs(calculation$ss3$N / em$N - 1)),
               catch = max(abs(calculation$ss3$catch[[1]][, 3:44] / em$catch[[1]][, 3:44] - 1)))
stopifnot(agreement < 5e-4)
at_estimates <- quiet(with_ss3_numbers(opaka_model(1, TRUE)))
# ... and with opal's it is opal.
stopifnot(max(abs(calculation$opal$ssb[1:75] / at_estimates$spawning - 1)) < 2e-3)

# 2. Fits ------------------------------------------------------------------------------------
object <- quiet(opal_obj(opal_setup(to_fit(at_estimates$cfg), engine = "event_walk")))
inputs <- object$engine_inputs
.switch$on()
today <- fit_engine(object, inputs)
later <- within_year(inputs, pulses = 2, late_index = "commercial_index")
within <- fit_engine(object, later, today$parameters)
exact <- within
for (sd in c(0.03, 0.01, 0.005)) {
  later$index_records$sd_log[] <- sd
  exact <- fit_engine(object, later, exact$parameters)
}
fits <- list(today = today, within = within, exact = exact)

# 3. What the data say of the scale: B0 held, all else estimated ----------------------------------
map <- object$map
map$log_B0 <- factor(NA)
held <- data.frame(B0 = c(3700, 4000, 4300, 4600, 4900, 5200, 5600))
held <- cbind(held, do.call(rbind, lapply(held$B0, function(B0) {
  start <- today$parameters
  start$log_B0 <- log(B0)
  f <- fit_engine(object, inputs, start, map, 0L)
  data.frame(worse = f$objective - today$objective, spawning = mean(f$spawning / ss3$spawning))
})))

# 4. Starts: opal's own engine, from eight --------------------------------------------------------
.switch$off()
object <- quiet(opal_build(object))
starts <- quiet(opal_multistart(object, opal_jitter(object, n = 7L, seed = 174L), newton_steps = 5L))
starts <- starts$table[c("objective", "check_passed")]

results <- list(
  title_version = "0.2.9003", ss3 = ss3, agreement = agreement,
  calculation = vapply(calculation, function(x) x$ssb[1:75], numeric(75)),
  fits = lapply(fits, function(f) f[c("objective", "gradient", "B0", "spawning")]), held = held, starts = starts,
  made_by = "dev/ss3-benchmark/make-results.R")
print(agreement)
print(round(rbind(mean = colMeans(results$calculation / ss3$spawning),
                  apply(results$calculation / ss3$spawning, 2, range)), 4))
truth <- opaka_truth$om$sprseries$SSB[match(1949:2023, opaka_truth$om$sprseries$Yr)]
print(t(vapply(fits, function(f) c(f$objective, f$gradient, f$B0, mean(f$spawning / ss3$spawning),
                                   mean(f$spawning / truth)), numeric(5))), digits = 6)
print(held, digits = 5)
print(starts)
saveRDS(results, "inst/extdata/opaka_ss3_benchmark.rds", version = 3)
