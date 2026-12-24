# The reference of issue #340, part A: the refined Indian Ocean yellowfin model
# of the article "io-yft-new-interface" fitted with penalised recruitment
# deviations, with random deviations (Laplace approximation) and with MCMC, on
# the engine of opal 0.2.x.
#
# Run one stage at a time, from the repository root (R without the repository's
# .Rprofile, which activates renv), with opal installed from this checkout:
#   Rscript --no-init-file data-raw/generate-io-yft-random-effects-reference.R <stage> <work directory>
# A stage writes its result to the work directory, and the later stages read it
# from there, so an interrupted run continues with the stage that is missing.
#
# stage               needs                       result
# penalised           -                           pen-b1, pen (sigma_R 0.6)
# laplace-fixed       penalised                   laplace-fixed (sigma_R 0.6)
# laplace-estimated   penalised                   laplace-estimated
# nuts-fixed          penalised                   nuts-fixed (sigma_R 0.6)
# nuts-estimated      laplace-estimated           nuts-estimated
#
# Times and the machine are in the article.

suppressPackageStartupMessages({
  library(opal)
  library(RTMB)
})
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
work <- args[2]
dir.create(work, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(work, paste0(name, ".rds"))
save_out <- function(x, name) {
  tmp <- paste0(out(name), ".tmp")
  saveRDS(x, tmp, compress = "xz")
  file.rename(tmp, out(name))
}
say <- function(...) cat(format(Sys.time(), "%H:%M:%S "), sprintf(...), "\n", sep = "")
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
timed <- function(expr) {
  seconds <- system.time(value <- expr)[["elapsed"]]
  list(value = value, seconds = seconds)
}

# Without this TMB option the tape of the random-effect Hessian (256 x 256,
# dense) needs more than 14 GB for this model; with it 1.5 GB, and the values
# are the same (measured on 40 deviations in the prototype of #340).
invisible(utils::capture.output(
  TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB")))

# The model ------------------------------------------------------------------------
# The article's own chunks, without its bias adjustment ramp (b stays 1).
article_config <- function() {
  qmd <- readLines("vignettes/io-yft-new-interface.qmd")
  env <- new.env(parent = globalenv())
  for (label in c("data", "r-biology", "r-weights", "r-q", "r-selectivity", "r-mirror",
                  "r-growth")) {
    start <- which(qmd == paste0("#| label: ", label))
    end <- start + which(qmd[-seq_len(start)] == "```")[1]
    code <- qmd[(start + 1L):(end - 1L)]
    quiet(utils::capture.output(eval(parse(text = code[!grepl("^#\\|", code)]), env)))
  }
  env$cfg_r
}
# sigma_R estimated: a prior is needed, or the posterior has no finite integral
# (the likelihood does not go to 0 as sigma_R does). SD 1 on the log scale is
# the width of opal's default prior on B0.
sigma_r_prior <- list(centre = 0.6, sd = 1)
make_config <- function(sigma_r = c("fixed", "estimated"), random = FALSE, value = 0.6) {
  sigma_r <- match.arg(sigma_r)
  cfg <- article_config()
  row <- cfg$parameters$parameter == "sigma_r"
  cfg$parameters$init[row] <- value
  if (sigma_r == "estimated") {
    cfg$parameters$estimate[row] <- TRUE
    cfg <- priors(cfg, "sigma_r", prior = "lognormal", par1 = sigma_r_prior$centre,
                  par2 = sigma_r_prior$sd)
  }
  cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"] <- random
  cfg
}
make_object <- function(...) quiet(opal_obj(opal_setup(make_config(...))))
# the object with another fit's estimates as its starting values
with_start <- function(x, parameters, sigma_r = NULL) {
  start <- x$parameters
  for (name in c("log_B0", "log_cpue_q", "par_sel", "rdev_y")) start[[name]][] <- parameters[[name]]
  if (!is.null(sigma_r)) start$log_sigma_r <- log(sigma_r)
  quiet(opal_update(x, parameters = start))
}

# Penalised fits -------------------------------------------------------------------
if (stage == "penalised") {
  x <- make_object("fixed")
  start <- readRDS("inst/extdata/io_yft_new_interface_cache.rds")$refined$opt$par
  first <- timed(quiet(opal_fit(x, start = start, newton_steps = 5L)))
  say("b = 1: %.6f in %.0f s", first$value$fit$opt$objective, first$seconds)
  save_out(first, "pen-b1")
  adjusted <- timed(opal_bias_adjust(first$value, max_refits = 10L, newton_steps = 5L))
  say("bias adjusted: %.6f in %.0f s", adjusted$value$fit$opt$objective, adjusted$seconds)
  print(adjusted$value$fit$diagnostics$bias_adjustment[c("n_refits", "max_change", "tolerance_met")])
  save_out(adjusted, "pen")
}

# Laplace fits ---------------------------------------------------------------------
# opal_fit()'s unscaled nlminb() needs over 100 gradients of this model (15 to
# 30 s each), so the fit is made here in coordinates scaled by the penalised
# fit's covariance, inside the object's bounds, and finished with Newton steps
# on a Hessian from central differences of the exact Laplace gradient. The
# objective, the inner optimisation and the checks are opal's and TMB's own.
laplace_fit <- function(sigma_r, cores = 2L, start_sigma_r = 0.6) {
  pen <- readRDS(out("pen-b1"))$value
  x <- with_start(make_object(sigma_r, random = TRUE), pen$fit$parameters, start_sigma_r)
  stopifnot(identical(x$random, "rdev_y"), all(x$data$bias_adj_y == 1))
  built <- timed(quiet(opal_rtmb(x)))
  obj <- built$value
  par <- obj$par
  say("built in %.0f s, %d fixed effects, %d random", built$seconds, length(par),
      length(obj$env$random))
  lower <- x$bounds$lower
  upper <- x$bounds$upper
  joint <- quiet(opal_rtmb(pen, fresh = TRUE))
  V <- solve(joint$he(pen$fit$opt$par))
  keep <- names(pen$fit$opt$par) != "rdev_y"
  S <- diag(0.1^2, length(par))
  other <- names(par) != "log_sigma_r"
  stopifnot(identical(names(par)[other], names(pen$fit$opt$par)[keep]))
  S[other, other] <- V[keep, keep]
  L <- t(chol((S + t(S)) / 2))
  clamp <- function(p) pmin(pmax(p, lower), upper)
  at <- function(z) stats::setNames(clamp(par + as.numeric(L %*% z)), names(par))
  trace <- NULL
  t0 <- proc.time()[["elapsed"]]
  fn <- function(z) {
    value <- tryCatch(as.numeric(obj$fn(at(z))), error = function(e) NaN)
    if (is.finite(value)) value else NaN
  }
  gr <- function(z) {
    p <- at(z)
    g <- as.numeric(obj$gr(p))
    trace <<- rbind(trace, data.frame(seconds = proc.time()[["elapsed"]] - t0,
      objective = obj$env$value.best, max_gradient = max(abs(g)),
      sigma_r = if (all(other)) 0.6 else exp(p[!other])))
    say("gradient %d: best %.6f, max |g| %.3g, sigma_R %.4f", nrow(trace),
        utils::tail(trace$objective, 1), utils::tail(trace$max_gradient, 1), utils::tail(trace$sigma_r, 1))
    as.numeric(t(L) %*% g)
  }
  opt <- stats::nlminb(rep(0, length(par)), fn, gr, control = list(iter.max = 200, eval.max = 400))
  p <- at(opt$par)
  say("nlminb: %s, %.6f", opt$message, opt$objective)
  save_out(list(p = p, opt = opt, trace = trace, last = obj$env$last.par.best),
           paste0("laplace-", sigma_r, "-nlminb"))
  # Hessian of the Laplace objective, by central differences of its gradient
  se <- sqrt(diag(S))
  hessian <- function(p) {
    value <- as.numeric(obj$fn(p))
    mode <- obj$env$last.par
    column <- function(j) {
      g <- lapply(c(1, -1), function(s) {
        q <- p
        q[j] <- q[j] + s * 0.05 * se[j]
        obj$env$last.par.best <- mode       # start every inner optimisation here
        obj$env$value.best <- Inf
        as.numeric(obj$gr(q))
      })
      (g[[1]] - g[[2]]) / (0.1 * se[j])
    }
    H <- do.call(cbind, parallel::mclapply(seq_along(p), column, mc.cores = cores,
                                           mc.preschedule = FALSE))
    obj$env$last.par.best <- mode
    obj$env$value.best <- value
    (H + t(H)) / 2
  }
  H <- hessian(p)
  say("Hessian: smallest eigenvalue %.3g", min(eigen(H, only.values = TRUE)$values))
  polish <- NULL
  for (step in 1:4) {
    g <- as.numeric(obj$gr(p))
    polish <- c(polish, max(abs(g)))
    say("Newton step %d: max |g| %.3g", step - 1L, max(abs(g)))
    if (max(abs(g)) < 1e-6) break
    p <- clamp(p - solve(H, g))
  }
  names(p) <- names(par)
  value <- as.numeric(obj$fn(p))
  gradient <- as.numeric(obj$gr(p))
  last <- obj$env$last.par
  result <- list(par = p, objective = value, gradient = gradient, hessian = H, last_par = last,
                 opt = opt, trace = trace, newton = polish, seconds = proc.time()[["elapsed"]] - t0,
                 build_seconds = built$seconds, at_bound = p <= lower | p >= upper,
                 inner_gradient = max(abs(obj$env$f(last, order = 1)[obj$env$random])),
                 random_hessian = range(eigen(as.matrix(Matrix::forceSymmetric(
                   obj$env$spHess(last, random = TRUE), "L")), only.values = TRUE)$values))
  save_out(result, paste0("laplace-", sigma_r))
  say("done: %.6f, max |g| %.3g, inner max |g| %.3g, %.0f s", value, max(abs(gradient)),
      result$inner_gradient, result$seconds)
}
if (stage == "laplace-fixed") laplace_fit("fixed")
if (stage == "laplace-estimated") laplace_fit("estimated", start_sigma_r = 0.4)

# NUTS -----------------------------------------------------------------------------
# The covariance of all parameters (fixed effects and deviations) that a Laplace
# fit implies: the uncertainty of the deviations given the fixed effects, plus
# that of the fixed effects carried over to them.
laplace_covariance <- function(fit, joint) {
  H <- joint$he(fit$last_par)
  r <- names(fit$last_par) == "rdev_y"
  Vf <- solve(fit$hessian)
  Hrr <- solve(H[r, r])
  J <- -Hrr %*% H[r, !r]
  V <- matrix(0, length(r), length(r))
  V[!r, !r] <- Vf
  V[r, !r] <- J %*% Vf
  V[!r, r] <- t(V[r, !r])
  V[r, r] <- Hrr + J %*% Vf %*% t(J)
  (V + t(V)) / 2
}
# The object that is sampled, its starting point and its metric
nuts_target <- function(sigma_r) {
  if (sigma_r == "fixed") {
    pen <- readRDS(out("pen-b1"))$value
    x <- with_start(make_object("fixed"), pen$fit$parameters)
    centre <- pen$fit$opt$par
  } else {
    fit <- readRDS(out("laplace-estimated"))
    x <- make_object("estimated")
    centre <- fit$last_par
    start <- quiet(opal_rtmb(x))$env$parList(par = centre)
    x <- quiet(opal_update(x, parameters = start))
  }
  joint <- quiet(opal_rtmb(x, fresh = TRUE))
  stopifnot(identical(names(joint$par), names(centre)), all(x$data$bias_adj_y == 1))
  Qinv <- if (sigma_r == "fixed") solve(joint$he(centre)) else laplace_covariance(fit, joint)
  list(x = x, joint = joint, centre = centre, Qinv = (Qinv + t(Qinv)) / 2)
}
# Starting points: the centre plus twice the spread that the metric gives
nuts_starts <- function(target, chains, seed, spread = 2) {
  set.seed(seed)
  R <- chol(target$Qinv)
  lapply(seq_len(chains), function(i) {
    for (try in 1:50) {
      p <- as.numeric(target$centre + spread * crossprod(R, stats::rnorm(length(target$centre))))
      if (is.finite(target$joint$fn(p)) && all(is.finite(target$joint$gr(p)))) return(p)
    }
    stop("no finite starting point in 50 tries")
  })
}
run_nuts <- function(name, sigma_r, metric = "dense", chains = 4L, warmup = 500L, draws = 1000L,
                     adapt_delta = 0.9, seed = 20261224L, bounded = FALSE) {
  target <- nuts_target(sigma_r)
  x <- target$x
  if (!bounded) {     # SparseNUTS takes bounds with the metrics "stan" and "unit" only
    free <- stats::setNames(rep(Inf, length(target$centre)), names(target$centre))
    x <- quiet(opal_update(x, bounds = list(lower = -free, upper = free)))
  }
  settings <- list(metric = metric, chains = chains, cores = chains, num_warmup = warmup,
                   num_samples = draws, seed = seed, control = list(adapt_delta = adapt_delta),
                   init = nuts_starts(target, chains, seed), refresh = 100L, print = FALSE)
  if (metric == "dense") settings$Qinv <- target$Qinv
  if (metric == "sparse") settings$Q <- Matrix::Matrix(solve(target$Qinv), sparse = TRUE)
  run <- timed(do.call(opal_mcmc, c(list(x, check = FALSE), settings)))
  save_out(list(x = run$value, seconds = run$seconds, name = name,
                settings = settings[c("metric", "chains", "num_warmup", "num_samples", "seed",
                                      "control")]), name)
  say("%s: %.0f s", name, run$seconds)
}
if (stage == "nuts-fixed") run_nuts("nuts-fixed", "fixed")
if (stage == "nuts-estimated") run_nuts("nuts-estimated", "estimated", seed = 20261225L)
