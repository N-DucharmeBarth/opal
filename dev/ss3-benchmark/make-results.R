# The stored results of vignettes/opal-ss3-benchmark.qmd, inst/extdata/opaka_ss3_benchmark.rds.
# From the package root, with opal installed (about 6 minutes):
#   Rscript dev/ss3-benchmark/make-results.R <folder with Report.sso and ss3.dat of the SS3 model>
#
# The folder is the run behind opaka_truth$em (Opaka_simulation project, 26 May 2026, without
# growth platoons, fitted to 1949-2048); it is not in the package. The model of the article is not
# repeated here: its code is read from the article.
library(opal)
here <- "dev/ss3-benchmark"
for (file in c("ss3-report.R", "test-model.R", "engine-switches.R")) source(file.path(here, file))
quiet <- function(x) suppressWarnings(suppressMessages(x))
folder <- commandArgs(TRUE)[1]
em <- read_em(folder)
ss3 <- list(B0 = 4785.86, numbers_1949 = em$N[1, ], recruits = em$ts[2:76, "recruits"],
            spawning = em$ts[1:75, "ssb"])
series <- function(x) x$sprseries$SSB[match(1949:2023, x$sprseries$Yr)]
stopifnot(max(abs(ss3$spawning / series(opaka_truth$em) - 1)) < 1e-4)

# The chunks of the article that build and prepare its model. They read `stored`, made below.
results <- list(title_version = "0.2.9003", ss3 = ss3, made_by = file.path(here, "make-results.R"))
code <- tempfile(fileext = ".R")
knitr::purl("vignettes/opal-ss3-benchmark.qmd", code, documentation = 1L, quiet = TRUE)
lines <- readLines(code)
chunk <- function(label) {
  from <- grep(paste0("label: ", label, "$"), lines)
  to <- c(grep("^## ----", lines), length(lines) + 1L)
  text <- lines[from:(min(to[to > from]) - 1L)]
  eval(parse(text = text[!grepl("^(stored|ss3) <- ", text)]), globalenv())
}
quiet(for (label in c("data", "model", "put-in", "to-fit")) chunk(label))

# 1. At the estimates of SS3: the test model, one change at a time ---------------------------
test_model <- function(catch, sizes) {
  tails <- if (catch == "continuous" && sizes == 0.5) "accumulate" else "renormalise"
  run(em$N[1, ], ss3$recruits, em$ts[1:75, c("dead1", "dead2")], em$bio$matfec,
      fleet_curves(sizes, 1, "selected", tails), catch)
}
calculation <- list(opal = test_model("start", 0), catch = test_model("middle", 0),
                    sizes = test_model("start", 0.5), both = test_model("middle", 0.5),
                    ss3 = test_model("continuous", 0.5))
# With all its choices it is SS3: numbers at age, catch at age.
agreement <- c(numbers = max(abs(calculation$ss3$N / em$N - 1)),
               catch = max(abs(calculation$ss3$catch[[1]][, 3:44] / em$catch[[1]][, 3:44] - 1)))
stopifnot(agreement < 5e-4)
at_estimates <- quiet(with_ss3_numbers(opaka_model(observed)))
# ... and with opal's it is opal.
stopifnot(max(abs(calculation$opal$ssb[1:75] / at_estimates$spawning - 1)) < 2e-3)

# 2. The data to 2048 -----------------------------------------------------------------------
dat <- strsplit(trimws(sub("#.*", "", readLines(file.path(folder, "ss3.dat")))), "\\s+")
dat <- lapply(dat, function(x) suppressWarnings(as.numeric(x)))
rows_of <- function(n) {
  do.call(rbind, Filter(function(x) length(x) == n && !anyNA(x) && x[1] %in% 1949:2048, dat))
}
five <- rows_of(5)                                   # year, month, fleet, value, SE
taken <- five[five[, 5] == 0.005, ]
seen <- five[five[, 5] == 1e-4, ]
measured <- rows_of(23)                              # ..., sample size, 17 proportions
stopifnot(nrow(taken) == 200L, nrow(seen) == 107L, nrow(measured) == 107L)
observed_100 <- opal_data(
  catch = data.frame(fleet = fleets[taken[, 3]], year = taken[, 1], value = taken[, 4],
                     units = "t"),
  indices = data.frame(index = paste0(fleets[seen[, 3]], "_index"), fleet = fleets[seen[, 3]],
                       year = seen[, 1], month = seen[, 2], value = seen[, 4], sd_log = 0.1,
                       units = "t"),
  compositions = data.frame(
    fleet = fleets[measured[, 3]], type = "length", year = measured[, 1],
    month = measured[, 2], bin_lower = rep(seq(5, 85, 5), each = 107),
    bin_upper = rep(seq(10, 90, 5), each = 107),
    count = c(measured[, 7:23] * measured[, 6] / rowSums(measured[, 7:23]))))
# SS3's recruits to 2048; those of 2049 come after the last data, so any value does.
time <- grep("^1 20(2[4-9]|3[0-9]|4[0-8]) TIME 1 ", readLines(file.path(folder, "Report.sso")),
             value = TRUE)
later_recruits <- as.numeric(vapply(strsplit(time, "\\s+"), `[`, "", 8L))
stopifnot(length(later_recruits) == 25L)

# 3. Fits ------------------------------------------------------------------------------------
object_75 <- quiet(to_fit(at_estimates$cfg))
ss3_75 <- ss3
ss3$recruits <- c(ss3$recruits[1:74], later_recruits, mean(later_recruits))
object_100 <- quiet(to_fit(with_ss3_numbers(opaka_model(observed_100))$cfg))
ss3 <- ss3_75

# From the SD of the article down to the SE that SS3 was given, each from the fit before; the
# last also from other starts.
index_sd <- c(0.1, 0.03, 0.01, 0.005, 0.002, 0.001, 5e-4, 2e-4, 1e-4)
truth <- series(opaka_truth$om)
steps <- function(object, timing) {
  inputs <- object$engine_inputs
  if (timing == "within") inputs <- within_year(inputs, 2, "commercial_index")
  start <- object$parameters
  fits <- list()
  for (sd in index_sd) {
    inputs$index_records$sd_log[] <- sd
    fits[[as.character(sd)]] <- fit_engine(object, inputs, start,
                                           n_jitter = if (sd %in% c(0.1, 1e-4)) 5L else 0L)
    start <- fits[[length(fits)]]$parameters
  }
  fits
}
.switch$on()
fits <- list(today_75 = steps(object_75, "today"), within_75 = steps(object_75, "within"),
             today_100 = steps(object_100, "today"), within_100 = steps(object_100, "within"))
table <- do.call(rbind, lapply(names(fits), function(name) {
  do.call(rbind, lapply(names(fits[[name]]), function(sd) {
    f <- fits[[name]][[sd]]
    data.frame(model = name, sd = as.numeric(sd), objective = f$objective,
               gradient = f$gradient, step = f$step, starts = f$same, B0 = f$B0,
               over_ss3 = mean(f$spawning / ss3$spawning), over_truth = mean(f$spawning / truth))
  }))
}))

# 4. What the data say of the scale: B0 held, all else estimated ----------------------------------
map <- object_75$map
map$log_B0 <- factor(NA)
best <- fits$today_75[["0.1"]]
held <- data.frame(B0 = c(3900, 4200, 4500, 4800, 5100, 5400, 5700, 6000, 6300))
held <- cbind(held, do.call(rbind, lapply(held$B0, function(B0) {
  start <- best$parameters
  start$log_B0 <- log(B0)
  f <- fit_engine(object_75, object_75$engine_inputs, start, map, 0L)
  data.frame(worse = f$objective - best$objective, spawning = mean(f$spawning / ss3$spawning))
})))

# 5. Starts: opal's own engine, from eight --------------------------------------------------------
.switch$off()
built <- quiet(opal_build(object_75))
starts <- quiet(opal_multistart(built, opal_jitter(built, n = 7L, seed = 174L),
                                newton_steps = 5L))
starts <- starts$table[c("objective", "check_passed")]

results <- c(results, list(
  agreement = agreement,
  calculation = vapply(calculation, function(x) x$ssb[1:75], numeric(75)),
  fits = table, spawning = lapply(fits, function(f) vapply(f, `[[`, numeric(75), "spawning")),
  # Where the article starts its fit with the SE of SS3.
  exact_start = unlist(fits$today_75[["1e-04"]]$par), held = held, starts = starts))
print(agreement)
print(round(colMeans(results$calculation / ss3$spawning), 4))
print(table, digits = 5)
print(held, digits = 5)
print(starts)
saveRDS(results, "inst/extdata/opaka_ss3_benchmark.rds", version = 3, compress = "xz")
