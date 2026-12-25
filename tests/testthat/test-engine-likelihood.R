# The composition likelihoods in the new engine (#300; dev/ENGINE-SPEC.md section 6):
# R/engine-likelihood.R through the walk, with random effects, and against opal 0.2.0. The
# hand-worked values of one sample are in test-spec-300-likelihoods.R.

# A model with multinomial samples of two fleets, 2001 to 2005, and the parts of the
# objective that they need.
likelihood_inputs <- function() {
  cfg <- engine_config(engine_biology(), engine_data(fleets = c("alpha_f", "beta_f")))
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <- "multinomial"
  engine_quiet(.opal_engine_inputs(cfg))
}
likelihood_objective <- function(p, inputs) {
  deviations <- sum(RTMB::dnorm(p$rdev_y, 0, 0.6, log = TRUE))
  comp_obs <- inputs$comp_obs
  comp_obs <- RTMB::OBS(comp_obs)
  walk <- .opal_engine(p, inputs)
  sum(.opal_composition_terms(comp_obs, walk, p, inputs)) + walk$penalty - deviations
}
# The sizes of the samples made `n`, with the rest of the records to match.
likelihood_sizes <- function(e, n) {
  r <- e$composition_records
  n <- rep_len(n, nrow(r))
  obs <- lapply(seq_len(nrow(r)), function(i) {
    x <- e$comp_obs[r$obs_start[i]:r$obs_end[i]]
    x / sum(x) * n[i]
  })
  r[c("cells", "log_norm")] <- .opal_composition_constants(obs, n, rep(FALSE, nrow(r)))
  r$n <- n
  e$composition_records <- r
  e$comp_obs <- unlist(obs)
  e
}

test_that("io_yft's composition terms equal 0.2.0's", {
  skip_on_cran()
  both <- walk_both(walk_config("io_yft"))
  p <- walk_perturbed(both)
  old <- old_engine(p, both$data)
  new <- walk_parameters(both, p)
  terms <- .opal_composition_terms(both$e$comp_obs, .opal_engine(new, both$e), new, both$e)
  expect_length(terms, 1114)
  expect_equal(sort(terms), sort(as.numeric(old$lp_lf[old$lp_lf != 0])), tolerance = 1e-12)
})

test_that("the batched prediction equals the plain one, with and without parameters in a key", {
  set.seed(1)
  A <- lapply(1:3, function(i) matrix(stats::runif(8), 4, 2))
  key <- list(matrix(stats::runif(20), 5, 4), matrix(stats::runif(20), 5, 4))
  other <- matrix(stats::runif(20), 5, 4)
  schemes <- list(list(rebin = diag(5)), list(rebin = rbind(c(1, 1, 0, 0, 0), c(0, 0, 1, 1, 0.5))))
  wanted <- data.frame(accumulator = c(3, 1, 1, 2, 3), biology = c(1, 1, 2, 1, 1),
                       scheme = c(1, 2, 2, 2, 2))
  keys <- list(key, other)
  plain <- lapply(1:5, function(i) {
    a <- A[[wanted$accumulator[i]]]
    at_length <- if (wanted$biology[i] == 1) key[[1]] %*% a[, 1] + key[[2]] %*% a[, 2] else
      other %*% (a[, 1] + a[, 2])
    drop(schemes[[wanted$scheme[i]]]$rebin %*% at_length)
  })
  expect_equal(.opal_composition_binned(wanted, A, keys, schemes), plain, tolerance = 1e-14)
  # On the tape, with a scale on the numbers, or also on the keys.
  for (taped_key in c(FALSE, TRUE)) {
    f <- function(z) {
      k <- if (taped_key) list(lapply(key, `*`, z), other * z) else keys
      "c" <- RTMB::ADoverload("c")
      do.call(c, .opal_composition_binned(wanted, lapply(A, `*`, z), k, schemes))
    }
    tape <- RTMB::MakeTape(f, 1)
    power <- if (taped_key) 2 else 1
    expect_equal(tape(2), 2^power * unlist(plain), tolerance = 1e-14)
    expect_equal(drop(tape$jacobian(2)), power * 2^(power - 1) * unlist(plain), tolerance = 1e-13)
  }
  expect_identical(RTMB::TapeConfig()[["matmul"]], "plain")
})

test_that("the weight multiplies the term; a weight of 0 gives a constant 0", {
  e <- likelihood_inputs()
  walk <- .opal_engine(e$parameters, e)
  terms <- function(e) .opal_composition_terms(e$comp_obs, walk, e$parameters, e)
  one <- terms(e)
  e$composition_records$lambda <- rep(c(0.5, 0, 4), length.out = length(one))
  expect_equal(terms(e), one * e$composition_records$lambda, tolerance = 1e-14)
  # Not 0 times a term that is infinite.
  e$composition_records$lambda <- rep(0, length(one))
  e$composition_records$log_norm <- rep(Inf, length(one))
  expect_identical(terms(e), rep(0, length(one)))
})

test_that("samples of one accumulator and scheme keep their own constant", {
  records <- data.frame(accumulator = 1L, biology = 1L, scheme = 1L, constant = c(0, 0.5, 0.5),
                        constant_form = c("proportions", "proportions", "numbers"),
                        distribution = "multinomial")
  walk <- list(compositions = list(cbind(c(1, 3))), biology = list(list(key = diag(2))))
  e <- .opal_composition_expected(records, walk, list(schemes = list(list(rebin = diag(2)))))
  # Proportions (1, 3) / 4; with 0.5 on the proportions, (0.75, 1.25) / 2; on the numbers,
  # (1.5, 3.5) / 5.
  expect_equal(lapply(e, `[[`, "p"), list(c(0.25, 0.75), c(0.375, 0.625), c(0.3, 0.7)))
  expect_equal(e[[2]]$p_draw(), c(0.25, 0.75))
})

test_that("the copy in whole fish has its own size, cells and constants", {
  e <- likelihood_sizes(likelihood_inputs(), 7.4)
  data <- .opal_residual_data(e$composition_records, e$comp_obs)
  r <- data$records
  for (i in seq_len(nrow(r))) {
    x <- data$comp_obs[r$obs_start[i]:r$obs_end[i]]
    expect_identical(c(r$n[i], sum(x)), c(7, 7))
    expect_identical(r$cells[[i]], which(x > 0))
    expect_equal(r$log_norm[i], lfactorial(7) - sum(lfactorial(x)))
  }
})

test_that("simulated samples follow the walk, n and the weight, before the constant", {
  e <- likelihood_sizes(likelihood_inputs(), c(2000, 7.4))
  r <- e$composition_records
  e$composition_records$constant <- 0.5
  e$composition_records$lambda <- ifelse(r$fleet == "beta_f", 0.5, 1)
  obj <- .opal_engine_object(e, likelihood_objective, silent = TRUE)
  value <- obj$fn()
  set.seed(1)
  x <- lapply(1:40, function(i) obj$simulate()$comp_obs)
  set.seed(1)
  expect_identical(obj$simulate()$comp_obs, x[[1]])
  expect_identical(obj$fn(), value)
  n <- e$composition_records$n * e$composition_records$lambda
  y <- .opal_composition_expected(e$composition_records, .opal_engine(e$parameters, e), e)
  for (i in seq_len(nrow(r))) {
    cells <- r$obs_start[i]:r$obs_end[i]
    draws <- vapply(x, function(v) v[cells], numeric(length(cells)))
    expect_true(all(colSums(draws) %in% c(floor(n[i]), ceiling(n[i]))))
    if (n[i] < 100) next
    p <- y[[i]]$p_draw()
    # Five standard errors of the mean share of 40 samples.
    expect_true(all(abs(rowMeans(draws) / n[i] - p) <= 5 * sqrt(p * (1 - p) / (40 * n[i])) + 1e-12))
  }
})

test_that("residuals without random effects: whole fish, the fitted proportions, the choice", {
  e <- likelihood_sizes(likelihood_inputs(), c(40, 7.4, 0.9))
  # The residuals are those of the fitted proportions, the constant included.
  e$composition_records$constant <- 0.05
  r <- e$composition_records
  residuals <- function(...) {
    set.seed(2)
    suppressMessages(.opal_engine_composition_residuals(e, likelihood_objective, e$parameters, ...))
  }
  full <- residuals()
  p <- .opal_composition_expected(r, .opal_engine(e$parameters, e), e)
  expect_identical(sort(unique(full$fish)), c(7, 40))
  for (i in which(r$n > 1)) {
    x <- full$observed[full$record == i]
    z <- full$residual[full$record == i]
    for (k in which(!is.na(z))) {
      left <- sum(x[k:length(x)])
      q <- p[[i]]$p[k] / sum(p[[i]]$p[k:length(x)])
      expect_gte(stats::pnorm(z[k]), stats::pbinom(x[k] - 1, left, q) - 1e-12)
      expect_lte(stats::pnorm(z[k]), stats::pbinom(x[k], left, q) + 1e-12)
    }
  }
  expect_true(all(full$reason[full$record == 3] == "sample size below 1"))
  some <- residuals(fleets = "beta_f", years = 2002:2003)
  row <- r[some$record, ]
  chosen <- row$fleet == "beta_f" & row$year %in% 2002:2003
  expect_true(any(some$include) && !any(some$include[!chosen]))
  expect_identical(some[chosen, ], full[chosen, ])
})

# Samples of 3 bins whose expected numbers are exp(a + b u), with u ~ N(0, 1) random.
likelihood_random <- function(samples, a, b) {
  bins <- length(a)
  end <- bins * seq_along(samples)
  n <- vapply(samples, sum, 1)
  records <- data.frame(record = seq_along(n), accumulator = 1L, n = n, scheme = 1L,
                        obs_start = end - bins + 1L, obs_end = end, distribution = "multinomial",
                        constant = 0, constant_form = "proportions", dispersion = NA_integer_,
                        biology = 1L, lambda = 1, fleet = "f", type = "length",
                        year = seq_along(n))
  records[c("cells", "log_norm")] <-
    .opal_composition_constants(samples, n, rep(FALSE, length(n)))
  inputs <- list(composition_records = records, comp_obs = unlist(samples),
                 schemes = list(list(rebin = diag(bins))))
  data <- .opal_residual_data(records, inputs$comp_obs)
  inputs$composition_records <- data$records
  inputs$comp_obs <- data$comp_obs
  object <- RTMB::MakeADFun(function(p) {
    prior <- RTMB::dnorm(p$u, 0, 1, log = TRUE)
    comp_obs <- inputs$comp_obs
    comp_obs <- RTMB::OBS(comp_obs)
    y <- exp(a + b * p$u)
    dim(y) <- c(bins, 1L)
    walk <- list(compositions = list(y), biology = list(list(key = diag(bins))))
    sum(.opal_composition_terms(comp_obs, walk, p, inputs)) - prior + p$fixed^2
  }, list(u = 0, fixed = 0), random = "u", silent = TRUE)
  list(data = data, object = object)
}
# The exact probabilities of fewer fish in bin k of sample i than observed, and of as many
# or fewer, given all before it: integrals over u.
likelihood_exact <- function(samples, a, b, i, k) {
  before <- function(u) {
    p <- exp(a + b * u)
    p <- p / sum(p)
    v <- stats::dnorm(u)
    for (j in seq_len(i - 1L)) v <- v * stats::dmultinom(samples[[j]], prob = p)
    x <- samples[[i]]
    for (j in seq_len(k - 1L)) {
      v <- v * stats::dbinom(x[j], sum(x[j:length(x)]), p[j] / sum(p[j:length(x)]))
    }
    v * stats::dbinom(0:sum(x[k:length(x)]), sum(x[k:length(x)]), p[k] / sum(p[k:length(x)]))
  }
  P <- rowSums(rbind(vapply(seq(-9, 9, by = 0.01), before,
                            numeric(sum(samples[[i]][k:length(a)]) + 1L))))
  x <- samples[[i]][k]
  c(sum(P[seq_len(x)]), sum(P[seq_len(x + 1)])) / sum(P)
}

test_that("residuals with random effects against integration over them", {
  a <- log(c(0.3, 0.5, 0.2))
  b <- c(0.8, 0, -0.6)
  # Sizes that differ, one fish, and all fish in the first or last bin.
  samples <- list(c(3, 5, 2), c(0, 0, 4), c(30, 0, 0), c(0, 1, 0), c(1, 6, 8), c(60, 0, 0))
  m <- likelihood_random(samples, a, b)
  logs <- NULL
  set.seed(1)
  table <- .opal_composition_residuals(m$data, predict = function(cells) {
    logs <<- .opal_predict_counts(m$object, cells, integer(), 60)
  })
  total <- rowSums(exp(logs))
  range <- cbind(exp(logs[, "below"]), exp(logs[, "below"]) + exp(logs[, "at"])) / total
  k <- which(table$include)
  exact <- t(vapply(k, function(j) likelihood_exact(samples, a, b, table$record[j], table$bin[j]),
                    numeric(2)))
  # The error of the Laplace approximation, as probability.
  expect_lt(max(abs(range - exact)), 0.005)
  u <- stats::pnorm(table$residual[k])
  expect_true(all(u >= range[, 1] - 1e-9 & u <= range[, 2] + 1e-9))
  # The bins that are certain have none.
  expect_identical(table$bin[table$record == 3 & table$include], 1L)
  expect_identical(table$reason[table$record == 3],
                   c("", "exhausted counts", "constrained final bin"))
  # A choice of samples: the same probabilities, given all before them.
  cells <- 3L * (table$record - 1L) + table$bin
  some <- k[table$record[k] %in% c(2, 5)]
  others <- setdiff(k, some)
  again <- .opal_predict_counts(m$object, cells[some], cells[others], 60)
  expect_equal(again, logs[match(some, k), ], tolerance = 1e-6)
})

test_that("the largest sample with all its fish in one bin: the upper end is 1", {
  a <- log(c(0.7, 0.2, 0.1))
  b <- c(0.5, 0, 0)
  samples <- list(c(1, 1, 1), c(4, 0, 0))
  m <- likelihood_random(samples, a, b)
  logs <- .opal_predict_counts(m$object, 4L, c(1L, 2L), 4)
  expect_identical(logs[, "above"], c(above = -Inf))
  below <- likelihood_exact(samples, a, b, 2, 1)[1]
  expect_equal(exp(logs[, "below"]) / (exp(logs[, "below"]) + 1), below, tolerance = 0.005,
               ignore_attr = TRUE)
})

test_that("an outlier among random effects: from the smaller tail, or blank with a reason", {
  a <- log(c(0.5, 0.5))
  # Almost no random effect, so the binomial is exact.
  m <- likelihood_random(list(c(200, 0), c(3000, 0)), a, c(1e-6, 0))
  table <- .opal_composition_residuals(m$data, predict = function(cells) {
    .opal_predict_counts(m$object, cells, integer(), 3000)
  })
  z <- table$residual[1]
  high <- stats::qnorm(200 * log(0.5), lower.tail = FALSE, log.p = TRUE)
  expect_true(z > high - 1e-3 && z < high + 1)
  expect_identical(table$reason[3], "extreme outlier: beyond the calculation")
  expect_true(is.na(table$residual[3]))
  expect_false(table$include[3])
})

test_that("residuals with random recruitment through the engine", {
  e <- likelihood_sizes(likelihood_inputs(), c(12, 3.4, 0.4))
  e$random <- "rdev_y"
  obj <- .opal_engine_object(e, likelihood_objective, silent = TRUE)
  obj$fn()
  parameters <- obj$env$parList()
  run <- function(...) {
    set.seed(3)
    suppressMessages(.opal_engine_composition_residuals(e, likelihood_objective, parameters, ...))
  }
  all <- run()
  expect_true(all(is.finite(all$residual[all$include])))
  expect_setequal(unique(all$reason[!all$include]),
                  intersect(c("sample size below 1", "exhausted counts", "constrained final bin"),
                            all$reason))
  some <- run(fleets = "alpha_f")
  chosen <- e$composition_records$fleet[some$record] == "alpha_f"
  expect_equal(some[chosen, ], all[chosen, ], tolerance = 1e-5)
  expect_true(all(is.na(some$residual[!chosen])))
})
