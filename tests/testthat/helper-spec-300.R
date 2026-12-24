# Spec tests of opal #300 (test-spec-300-likelihoods.R): the calls to the code.
#
# The multinomial, the prediction, the samples and the configuration wrappers run on the
# engine; a deliberate error (below) uses the stand-in. The rest DOES NOT EXIST YET: every
# other function `s300_*()` below stands for the code and
# runs on a STAND-IN in plain R, written from dev/ENGINE-SPEC.md only to show that the
# tests run, can pass and can fail. The stand-in is not the source of any expected value:
# those are worked out in the test file. To test the engine, replace the body of each
# `s300_*()` by a call to it, keeping arguments and value; do not change the tests.
# Where a wrapper already calls opal code (the configuration wrappers at the end), it
# says so.
#
# `S300_BREAK=<name>` puts one deliberate error into the stand-in (s300_broken()).

s300_broken <- function(name) identical(Sys.getenv("S300_BREAK"), name)

# Index --------------------------------------------------------------------------------
# One row per index value of the rows that use one catchability version. `V`: vulnerable
# quantity (the 1e-6 included), `value`: observed index, `sd_log`, `creep` (c), `creep_step`,
# `omega`, `tau`, `q` on their natural scales, `lambda` of the index's likelihood row.
# Value: `pred` (log prediction) and `terms` (weighted negative log density per row).
s300_index <- function(V, value, sd_log, creep = 0, creep_step = seq_along(V) - 1,
                       omega = 1, tau = 0, q = 1, lambda = 1, centred = FALSE) {
  mult <- if (s300_broken("idx_creep_compound")) (1 + creep)^creep_step else 1 + creep * creep_step
  pred <- log(mult) + omega * log(V)
  if (s300_broken("idx_omega_on_creep")) pred <- omega * log(mult * V)
  if (centred && !s300_broken("idx_no_centre")) {
    centre <- if (s300_broken("idx_centre_of_logs")) mean(pred) else log(mean(exp(pred)))
    pred <- pred - centre
  }
  pred <- pred + log(q)
  sigma <- if (s300_broken("idx_sd_added")) sd_log + tau else sqrt(sd_log^2 + tau^2)
  terms <- -stats::dnorm(log(value), pred, sigma, log = TRUE)
  if (s300_broken("idx_jacobian")) terms <- terms + log(value)
  if (!s300_broken("idx_no_lambda")) terms <- lambda * terms
  list(pred = pred, terms = terms)
}

# The multinomial runs on the engine's code (R/engine-likelihood.R) ---------------------
# `samples` as records of the engine, with the walk's results that they need: `y`, the
# binned prediction (one age class for each bin, a key of 1 on the diagonal); `obs`, `n`,
# `add_to_comp`, `legacy`, `lambda`, `fleet`, `type`, `year`.
s300_engine <- function(samples) {
  get <- function(name, default) {
    unlist(lapply(samples, function(s) s[[name]] %||% default))
  }
  obs <- lapply(samples, `[[`, "obs")
  K <- lengths(obs)
  bins <- unique(K)
  end <- cumsum(K)
  n <- as.numeric(get("n", NA))
  constants <- .opal_composition_constants(obs, n, rep(FALSE, length(obs)))
  records <- data.frame(
    record = seq_along(obs), accumulator = seq_along(obs), n = n, scheme = match(K, bins),
    obs_start = end - K + 1L, obs_end = end, distribution = "multinomial",
    constant = get("add_to_comp", 1e-8),
    constant_form = ifelse(get("legacy", FALSE), "numbers", "proportions"),
    dispersion = NA_integer_, biology = match(K, bins), lambda = get("lambda", 1),
    fleet = get("fleet", ""), type = get("type", "length"), year = get("year", 0))
  records$cells <- constants$cells
  records$log_norm <- constants$log_norm
  list(inputs = list(composition_records = records, comp_obs = unlist(obs),
                     schemes = lapply(bins, function(k) list(rebin = diag(k)))),
       walk = list(compositions = lapply(samples, function(s) structure(s$y, dim = c(length(s$y), 1L))),
                   biology = lapply(bins, function(k) list(key = diag(k)))))
}
# The records simulated `times` times: the flat vectors, one after the other.
s300_engine_draw <- function(e, times = 1L) {
  inputs <- e$inputs
  obj <- RTMB::MakeADFun(function(p) {
    comp_obs <- inputs$comp_obs
    comp_obs <- RTMB::OBS(comp_obs)
    sum(.opal_composition_terms(comp_obs, e$walk, list(), inputs)) + p$a^2
  }, list(a = 0), silent = TRUE)
  unlist(lapply(seq_len(times), function(i) obj$simulate()$comp_obs))
}
s300_mult_breaks <- function(...) any(vapply(c(...), s300_broken, TRUE))

# Compositions: the prediction ---------------------------------------------------------
# `A`: numbers at age of the accumulator, [age, partition]; `key`: a list, one [length,
# age] matrix per partition; `rebin`: [bin, length]. `legacy` selects the constant in
# numbers. Value: p.
s300_expected <- function(A, key, rebin, add_to_comp, legacy = FALSE) {
  A <- as.matrix(A)
  if (s300_broken("pred_first_partition")) {
    A <- A[, 1L, drop = FALSE]
    key <- key[1L]
  }
  y <- .opal_composition_binned(data.frame(accumulator = 1L, biology = 1L, scheme = 1L),
                                list(A), list(key), list(list(rebin = rebin)))[[1L]]
  s300_add_constant(y, add_to_comp, legacy)
}

s300_add_constant <- function(y, a, legacy) {
  if (s300_broken("pred_numbers_always")) legacy <- TRUE
  if (s300_broken("pred_proportions_always")) legacy <- FALSE
  .opal_composition_proportions(y, a, if (legacy) "numbers" else "proportions",
                                if (s300_broken("pred_no_guard")) 0 else 1e-30)
}

# Compositions: the density ------------------------------------------------------------
# The log density as fitted (counts `x`, proportions for the Dirichlet; `p` sums to 1),
# with all constants. The wrapper is the fitting branch: whatever cells and constants of
# the data the code passes to its density, it derives them from `x` here.
s300_logdens <- function(x, n, p, theta = NA, distribution) {
  if (s300_broken("fit_random_draw")) n <- floor(n) + (stats::runif(1L) < n - floor(n))
  if (distribution == "dirichlet") {
    conc <- n * theta * p
    if (s300_broken("dens_dir_no_n")) conc <- theta * p
    return(lgamma(sum(conc)) - sum(lgamma(conc)) + sum((conc - 1) * log(x)))
  }
  if (s300_broken("dens_round_counts")) x <- round(x)
  if (distribution == "multinomial" && !s300_mult_breaks("dens_all_cells_log", "dens_no_norm")) {
    k <- .opal_composition_constants(list(x), n, FALSE)
    return(.opal_multinomial(x, p, NULL, list(n = n, cells = k$cells[[1L]],
                                              log_norm = k$log_norm, lambda = 1)))
  }
  cells <- if (s300_broken("dens_all_cells_log")) seq_along(x) else which(x > 0)
  norm <- lgamma(n + 1) - sum(lgamma(x + 1))
  if (s300_broken("dens_no_norm")) norm <- 0
  if (distribution == "multinomial") return(norm + sum(x[cells] * log(p[cells])))
  th <- if (s300_broken("dens_dm_linear")) n * theta else theta
  x <- x[cells]
  p <- p[cells]
  norm + lgamma(th) - lgamma(n + th) + sum(lgamma(x + th * p) - lgamma(th * p))
}

# Value and gradient of minus the log density in c(log y, log theta), taped, where y is
# the binned prediction and p follows from it with the constant `a`. `scale` multiplies y
# (0 gives the all-zero prediction).
s300_comp_gradient <- function(x, y, theta, a, distribution, legacy = FALSE, scale = 1) {
  n <- sum(x)
  if (distribution == "dirichlet") n <- 10
  f <- function(par) {
    "[<-" <- RTMB::ADoverload("[<-")
    "c" <- RTMB::ADoverload("c")
    z <- exp(par[seq_along(y)]) * scale
    if (distribution == "multinomial" && !s300_mult_breaks(
      "dens_all_cells_log", "dens_no_norm", "fit_random_draw", "dens_round_counts",
      "pred_no_guard", "pred_numbers_always", "pred_proportions_always")) {
      e <- s300_engine(list(list(y = z, obs = x, n = n, add_to_comp = a, legacy = legacy)))
      return(sum(.opal_composition_terms(x, e$walk, list(), e$inputs)))
    }
    p <- s300_add_constant(z, a, legacy)
    -s300_logdens(x, n, p, exp(par[length(y) + 1L]), distribution)
  }
  at <- c(log(y), log(if (is.na(theta)) 1 else theta))
  tape <- RTMB::MakeTape(f, at)
  list(value = tape(at), gradient = drop(tape$jacobian(at)))
}

# Compositions: the data ---------------------------------------------------------------
# One sample: `count` on bins `edges`, the model's length bins `model_edges`, the fields of
# its likelihood row, and `theta` aside. NULL when the sample is not used. Value: `n`, the
# effective sample size; `obs`, the counts scaled to it (proportions for the Dirichlet);
# `edges`, the bins kept; `rebin`, [bin kept, model bin].
s300_sample <- function(count, edges, model_edges = edges, distribution = "multinomial",
                        n_cap = NA, var_adjust = 1, add_to_comp = 1e-8, min_size = NA,
                        max_size = NA, tails = "accumulate", legacy = FALSE,
                        units = model_units, model_units = "cm", tol = NULL) {
  if (!startsWith(Sys.getenv("S300_BREAK"), "data_") &&
      !s300_mult_breaks("units_ignored", "tol_ignored", "whole_random", "whole_cellwise")) {
    grid <- list(source = model_edges, grid = model_edges, width = min(diff(model_edges)),
                 tol = tol %||% (1e-8 * min(diff(model_edges))), units = model_units)
    if (units != model_units) edges <- .opal_unit_convert(edges, units, model_units)
    x <- .opal_engine_scheme("length", edges, grid, min_size, max_size,
                             if (legacy && tails == "truncate") "truncate_predicted" else tails,
                             legacy)
    if (is.null(x$scheme)) return(NULL)
    lik <- list(distribution = distribution, n_cap = n_cap, var_adjust = var_adjust,
                add_to_comp = add_to_comp)
    y <- .opal_engine_observed(count, x$first, x$last, lik,
                               if (legacy && tails == "truncate") "truncate_predicted" else tails,
                               legacy)
    if (is.null(y)) return(NULL)
    return(list(n = y$n, obs = y$obs, edges = x$scheme$edges, rebin = x$scheme$rebin))
  }
  # `units` of `edges`, `model_units` of `model_edges`, `min_size` and `max_size`; edges
  # within `tol` of a model edge are on it.
  size <- c(cm = 1, mm = 0.1, "in" = 2.54, kg = 1, lb = 0.45359237, g = 0.001)
  if (s300_broken("units_ignored")) units <- model_units
  edges <- edges * size[[units]] / size[[model_units]]
  if (is.null(tol) || s300_broken("tol_ignored")) tol <- 1e-8 * min(diff(model_edges))
  edges <- vapply(edges, function(e) {
    near <- model_edges[which.min(abs(model_edges - e))]
    if (abs(near - e) <= tol) near else e
  }, 1)
  k <- seq_along(count)
  lower <- edges[k]
  first <- if (is.na(min_size)) 1L else match(min_size, lower)
  last <- if (is.na(max_size)) length(count) else match(max_size, lower)
  inside <- first:last
  observed <- tails
  if (legacy && tails == "truncate") observed <- "accumulate"
  if (s300_broken("data_truncate_pools")) observed <- "accumulate"
  if (observed == "accumulate") {
    y <- count[inside]
    m <- length(y)
    y[1L] <- y[1L] + sum(count[k < first])
    y[m] <- y[m] + sum(count[k > last])
  } else {
    y <- count[inside]
  }
  total <- sum(y)
  if (observed != tails && s300_broken("data_legacy_drop_n")) total <- sum(count[inside])
  if (total == 0) return(NULL)
  n <- if (s300_broken("data_cap_after_adjust")) {
    min(total / var_adjust, n_cap, na.rm = TRUE)
  } else {
    min(total, n_cap, na.rm = TRUE) / var_adjust
  }
  if (s300_broken("data_n_before_truncate") && tails == "truncate") {
    n <- min(sum(count), n_cap, na.rm = TRUE) / var_adjust
  }
  add <- function(p) (p + add_to_comp) / sum(p + add_to_comp)
  p <- y / sum(y)
  if (distribution == "dirichlet_multinomial") {
    if (!legacy) {
      if (s300_broken("data_dm_adds_constant")) p <- add(p)
      if (s300_broken("data_dm_rounds_always")) {
        return(s300_sample(count, edges, model_edges, distribution, n_cap, var_adjust,
                           add_to_comp, min_size, max_size, tails, TRUE))
      }
      obs <- p * n
    } else {
      size <- floor(n + 0.5)
      if (s300_broken("data_round_half_even")) size <- round(n)
      if (size == 0) return(NULL)
      obs <- s300_whole(if (s300_broken("data_legacy_dm_no_constant")) p * n else add(p) * n, size)
      n <- size
    }
  } else {
    if (!(distribution == "multinomial" && s300_broken("data_mult_no_constant"))) p <- add(p)
    if (distribution == "multinomial") obs <- p * n else {
      obs <- if (legacy && !s300_broken("data_dir_once")) add(p) else p
      if (s300_broken("data_dir_twice_always")) obs <- add(add(y / sum(y)))
    }
  }
  # The model's bins to the sample's bins kept, by overlap, uniform within a model bin.
  from <- edges[first:(last + 1L)]
  fish_out <- tails == "accumulate" && !s300_broken("data_pred_truncated")
  if (fish_out) {
    from[1L] <- min(from[1L], model_edges[1L])
    from[length(from)] <- max(from[length(from)], model_edges[length(model_edges)])
  }
  rebin <- outer(seq_along(inside), seq_len(length(model_edges) - 1L), Vectorize(function(b, l) {
    max(0, min(from[b + 1L], model_edges[l + 1L]) - max(from[b], model_edges[l])) /
      (model_edges[l + 1L] - model_edges[l])
  }))
  list(n = n, obs = obs, edges = edges[first:(last + 1L)], rebin = rebin)
}

# Whole counts for rounded fits and residuals (R56): largest remainders to `size`.
s300_whole <- function(obs, n) {
  size <- floor(n + 0.5)
  if (s300_broken("whole_random")) size <- floor(n) + (stats::runif(1L) < n - floor(n))
  if (size == 0 || sum(obs) == 0) return(numeric(length(obs)))
  if (!s300_mult_breaks("whole_random", "whole_cellwise")) {
    return(.opal_integerize_composition(obs, n)$counts)
  }
  scaled <- obs / sum(obs) * size
  if (s300_broken("whole_cellwise")) return(floor(scaled + 0.5))
  counts <- floor(scaled)
  o <- order(-(scaled - counts), seq_along(counts))
  i <- o[seq_len(size - sum(counts))]
  counts[i] <- counts[i] + 1
  counts
}

# Deviations, priors, penalty ----------------------------------------------------------
# The weighted term of the recruitment deviations `z` (SD `sigma_r`); `b` is the bias
# adjustment of each, `lambda` the weight of the component.
s300_recruitment <- function(z, sigma_r, b = rep(1, length(z)), lambda = 1) {
  term <- -sum(stats::dnorm(z, 0, sigma_r, log = TRUE))
  if (s300_broken("rec_bias_in_density")) {
    term <- -sum(stats::dnorm(z, -b * sigma_r^2 / 2, sigma_r, log = TRUE))
  }
  if (s300_broken("rec_no_constant")) term <- term - length(z) * log(sqrt(2 * pi))
  if (s300_broken("rec_b_scales_sd")) term <- -sum(stats::dnorm(z, 0, sigma_r * b, log = TRUE))
  if (s300_broken("rec_no_lambda")) lambda <- 1
  if (s300_broken("lambda_capped_at_one")) lambda <- min(lambda, 1)
  lambda * term
}
s300_initial <- function(dev, sigma_r, b = rep(1, length(dev)), lambda = 1) {
  if (s300_broken("init_omitted") || !length(dev)) return(0)
  if (s300_broken("init_sd_one")) sigma_r <- 1
  s300_recruitment(dev, sigma_r, b, lambda)
}

# Priors by element on the estimation scale, as the `priors` table: `distribution`,
# `par1`, `par2`, `lambda`, `use`; `lambda_prior` is the weight of the component.
s300_prior <- function(x, distribution, par1, par2, lambda = 1, use = TRUE, lambda_prior = 1) {
  n <- length(x)
  if (!n) return(0)
  distribution <- rep_len(distribution, n)
  par1 <- rep_len(par1, n)
  par2 <- rep_len(par2, n)
  lambda <- rep_len(lambda, n)
  use <- rep_len(use, n)
  if (s300_broken("prior_no_lambda")) lambda[] <- 1
  if (s300_broken("prior_ignores_use")) use[] <- TRUE
  lp <- vapply(seq_len(n), function(i) {
    z <- (x[i] - par1[i]) / par2[i]
    switch(distribution[i],
      normal = stats::dnorm(x[i], par1[i], par2[i], log = TRUE) -
        (if (s300_broken("prior_jacobian")) x[i] else 0),
      student = stats::dt(z, if (s300_broken("prior_student_df")) 4 else 3, log = TRUE) -
        log(par2[i]),
      beta = {
        a <- par1[i] * par2[i]
        b <- (1 - par1[i]) * par2[i]
        if (s300_broken("prior_beta_shapes")) {
          a <- par1[i]
          b <- par2[i]
        }
        stats::dbeta(x[i], a, b, log = TRUE)
      })
  }, numeric(1))
  if (s300_broken("lambda_capped_at_one")) lambda_prior <- min(lambda_prior, 1)
  -sum((lambda * lp)[use]) * lambda_prior
}
s300_penalty <- function(penalty, lambda_penalty = 1) {
  if (s300_broken("penalty_no_lambda")) lambda_penalty <- 1
  if (s300_broken("lambda_capped_at_one")) lambda_penalty <- min(lambda_penalty, 1)
  lambda_penalty * sum(penalty)
}

# The objective ------------------------------------------------------------------------
# `m`: `index` (list of argument lists of s300_index()), `compositions` (list of records:
# `component`, `x`, `n`, `p`, `theta`, `distribution`, `lambda`), `z`, `b`, `sigma_r`,
# `init_dev`, `prior` (argument list of s300_prior(), without lambda_prior), `penalty`,
# and `lambda`, the weights of the four scalar components. Value: `objective` and
# `terms`, the seven weighted components by name.
s300_objective <- function(m) {
  lambda <- utils::modifyList(list(recruitment = 1, initial_recruitment = 1, prior = 1,
                                   penalty = 1), as.list(m$lambda))
  comp <- function(component) {
    sum(vapply(m$compositions, function(r) {
      if (r$component != component) return(0)
      -(r$lambda %||% 1) * s300_logdens(r$x, r$n, r$p, r$theta %||% NA, r$distribution)
    }, numeric(1)))
  }
  terms <- c(
    recruitment = s300_recruitment(m$z, m$sigma_r, lambda = lambda$recruitment),
    initial_recruitment = s300_initial(m$init_dev, m$sigma_r,
                                       lambda = lambda$initial_recruitment),
    prior = do.call(s300_prior, c(m$prior, lambda_prior = lambda$prior)),
    penalty = s300_penalty(m$penalty, lambda$penalty),
    index = sum(unlist(lapply(m$index, function(i) do.call(s300_index, i)$terms))),
    length_composition = comp("length_composition"),
    weight_composition = comp(if (s300_broken("obj_weight_as_length")) "length_composition" else
      "weight_composition"))
  objective <- if (s300_broken("obj_no_penalty")) sum(terms[names(terms) != "penalty"]) else
    sum(terms)
  list(objective = objective, terms = terms)
}

# Simulation ---------------------------------------------------------------------------
# `R` draws, one per row, of a sample with binned prediction `y` (before the constant),
# effective sample size `n`, dispersion `theta` and constant `add_to_comp`, under the
# preset. Value: counts (proportions for the Dirichlet). The caller sets the seed.
# `lambda`: the weight of the sample's likelihood row; `name`: its fleet, for warnings.
s300_draw <- function(R, y, n, theta = NA, add_to_comp = 1e-8, distribution, legacy = FALSE,
                      lambda = 1, name = "") {
  if (distribution == "multinomial" && !startsWith(Sys.getenv("S300_BREAK"), "sim_") &&
      !startsWith(Sys.getenv("S300_BREAK"), "lambda_")) {
    s <- list(y = y, obs = y * 0 + n / length(y), n = n, add_to_comp = add_to_comp,
              legacy = legacy, lambda = lambda, fleet = name)
    # RTMB copies the whole simulated vector for each sample: not all R at once.
    m <- min(R, 200)
    x <- matrix(s300_engine_draw(s300_engine(rep(list(s), m)), ceiling(R / m)),
                ncol = length(y), byrow = TRUE)
    return(x[seq_len(R), , drop = FALSE])
  }
  weighted <- distribution == "multinomial" ||
    (distribution == "dirichlet_multinomial" && s300_broken("lambda_on_dm"))
  if (lambda == 0 || (!weighted && lambda != 1)) {
    warning("Simulated without the weight: '", name, "'.", call. = FALSE)
  }
  factor <- if (weighted && lambda > 0) lambda else 1
  if (!s300_broken("lambda_after_rounding")) n <- n * factor
  fitted <- s300_add_constant(y, add_to_comp, legacy)
  plain <- if (sum(y) > 0) y / sum(y) else rep(1 / length(y), length(y))
  # The size of each draw: n rounded up with its fraction as probability (2026-12-24).
  f <- n - floor(n)
  up <- stats::runif(R)
  size <- floor(n) + (up < f)
  if (s300_broken("sim_round_nearest")) size <- rep(floor(n + 0.5), R)
  if (s300_broken("sim_round_up")) size <- rep(ceiling(n), R)
  if (s300_broken("sim_round_reversed")) size <- ceiling(n) - (up < f)
  if (s300_broken("lambda_after_rounding")) size <- floor(size * factor + 0.5)
  K <- length(y)
  gammas <- function(shape) {
    g <- matrix(stats::rgamma(R * K, rep(shape, each = R)), R, K)
    if (!s300_broken("sim_dir_zeros")) g[g == 0] <- .Machine$double.xmin
    g / rowSums(g)
  }
  if (distribution == "dirichlet") {
    return(gammas(n * theta * if (s300_broken("sim_dir_no_constant")) plain else fitted))
  }
  if (distribution == "multinomial" || (legacy && !s300_broken("sim_legacy_dm_fitted"))) {
    p <- if (s300_broken("sim_constant_again")) fitted else plain
    probs <- matrix(p, R, K, byrow = TRUE)
    if (distribution == "dirichlet_multinomial") probs <- gammas(theta * p)
  } else {
    p <- if (s300_broken("sim_dm_no_constant")) plain else fitted
    probs <- if (s300_broken("sim_dm_as_mult")) matrix(p, R, K, byrow = TRUE) else gammas(theta * p)
  }
  t(vapply(seq_len(R), function(i) drop(stats::rmultinom(1L, size[i], probs[i, ])),
           numeric(K)))
}
# One simulation of a whole set of compositions at once, as `simulate()` on a model
# (#403). `samples`: one list per composition sample of the data, in order: `y` (binned
# prediction), `n`, `theta`, `distribution`, `add_to_comp`, `use` (FALSE: its fleet's
# likelihood row says so, so setup makes no record). The code must run one setup and one
# simulation for the set, not one per sample. Value: `records`, a data.frame with
# `sample` (position in `samples`), `obs_start` and `obs_end`, one row per record; and
# `comp_obs`, the simulated flat vector.
s300_simulate_set <- function(samples, legacy = FALSE) {
  used <- which(vapply(samples, function(s) s$use, TRUE))
  bins <- vapply(samples[used], function(s) length(s$y), 1L)
  end <- cumsum(bins)
  records <- data.frame(sample = used, obs_start = end - bins + 1L, obs_end = end)
  if (all(vapply(samples[used], `[[`, "", "distribution") == "multinomial") &&
      !startsWith(Sys.getenv("S300_BREAK"), "sim_")) {
    e <- s300_engine(lapply(samples[used], function(s) {
      c(s, list(obs = 0 * s$y + s$n / length(s$y), legacy = legacy))
    }))
    return(list(records = cbind(sample = used,
                                e$inputs$composition_records[c("obs_start", "obs_end")]),
                comp_obs = s300_engine_draw(e)))
  }
  draws <- lapply(samples[used], function(s) {
    drop(s300_draw(1L, s$y, s$n, s$theta, s$add_to_comp, s$distribution, legacy,
                   s$lambda %||% 1, s$fleet %||% ""))
  })
  empty <- vapply(draws, function(x) sum(x) == 0, TRUE)
  if ((length(used) < length(samples) || any(empty)) && s300_broken("sim_set_all_lost")) {
    return(list(records = records, comp_obs = numeric(0)))
  }
  if (s300_broken("sim_set_shifted")) draws <- draws[!empty]
  comp_obs <- unlist(draws)
  # Positions counted over every sample of the data, the unused ones too.
  if (s300_broken("sim_set_shifted") && length(used) < length(samples)) {
    all_end <- cumsum(vapply(samples, function(s) length(s$y), 1L))
    records$obs_end <- all_end[used]
    records$obs_start <- records$obs_end - bins + 1L
  }
  list(records = records, comp_obs = comp_obs)
}
# The SD of a normal term under its weight: SD / sqrt(lambda); unweighted at lambda 0.
s300_weighted_sd <- function(sd, lambda) {
  if (lambda == 0) return(sd)
  if (s300_broken("lambda_sd_times")) sd * sqrt(lambda) else sd / sqrt(lambda)
}
# `R` draws of the `n_z` recruitment or initial-age deviations, one per row.
s300_draw_deviations <- function(R, n_z, sigma_r, b = rep(1, n_z), lambda = 1) {
  if (lambda == 0) warning("Deviations simulated without the weight 0.", call. = FALSE)
  sigma_r <- s300_weighted_sd(sigma_r, lambda)
  mean <- if (s300_broken("sim_dev_bias")) -b * sigma_r^2 / 2 else rep(0, n_z)
  matrix(stats::rnorm(R * n_z, mean, sigma_r), R, n_z, byrow = TRUE)
}
# `R` draws of the log index values with log predictions `pred`.
s300_draw_index <- function(R, pred, sd_log, tau = 0, lambda = 1) {
  sigma <- if (s300_broken("sim_index_no_tau")) sd_log else sqrt(sd_log^2 + tau^2)
  if (lambda == 0) warning("Index values simulated without the weight 0.", call. = FALSE)
  sigma <- s300_weighted_sd(sigma, lambda)
  matrix(stats::rnorm(R * length(pred), pred, sigma), R, length(pred), byrow = TRUE)
}

# Residuals ----------------------------------------------------------------------------
# One-step-ahead residuals of one sample, cells in bin order: whole counts `x`
# (proportions for the Dirichlet). The caller sets the seed.
s300_residual <- function(x, n, p, theta = NA, distribution) {
  K <- length(x)
  if (distribution == "multinomial" && !startsWith(Sys.getenv("S300_BREAK"), "resid_")) {
    e <- s300_engine(list(list(y = p, obs = x, n = n)))$inputs
    data <- .opal_residual_data(e$composition_records, e$comp_obs)
    return(.opal_composition_residuals(data, list(p), list(NULL))$residual)
  }
  vapply(seq_len(K), function(k) {
    if (k == K) return(stats::rnorm(1L))
    before <- sum(x[seq_len(k - 1L)])
    rest <- if (s300_broken("resid_marginal")) 1 else sum(p[k:K])
    later <- sum(p[(k + 1L):K])
    if (distribution == "dirichlet") {
      conc <- n * theta * p
      left <- if (s300_broken("resid_dir_marginal")) 1 else 1 - before
      return(stats::qnorm(stats::pbeta(x[k] / left, conc[k], sum(conc[(k + 1L):K]))))
    }
    size <- n - before
    if (s300_broken("resid_marginal")) size <- n
    if (size == 0) return(stats::rnorm(1L))
    d <- 0:size
    pd <- if (distribution == "multinomial" || s300_broken("resid_dm_as_mult")) {
      stats::dbinom(d, size, if (s300_broken("resid_marginal")) p[k] else p[k] / rest)
    } else {
      a <- theta * p[k]
      b <- theta * later
      exp(lchoose(size, d) + lbeta(d + a, size - d + b) - lbeta(a, b))
    }
    lo <- sum(pd[d < x[k]])
    hi <- lo + pd[d == x[k]]
    if (s300_broken("resid_upper_end")) return(stats::qnorm(min(1, hi + 0.01)))
    u <- stats::runif(1L, lo, hi)
    stats::qnorm(min(max(u, .Machine$double.xmin), 1 - 1e-16))
  }, numeric(1))
}

# The composition residuals of one call, as `opal_osa()` gives them (decisions of
# 2026-12-24). `samples`: one list per sample: `type` ("length" or "weight"), `fleet`,
# `year`, `x`, the observed counts (proportions times the total for the Dirichlet), `p`
# (with the constant), `theta`, `distribution`, `n_cap`, `var_adjust`, `lambda`. The
# sample's size is min(sum(x), n_cap) / var_adjust, times lambda for the multinomial; the
# code must work that out. `fleets`, `years`: what is chosen (NULL: all). Value: a
# data.frame, one row per sample and bin, with `sample` (position in `samples`), `bin`,
# `fish` (the whole number the residual is taken with; NA for the Dirichlet and for a
# sample without residuals), `residual`, `include` and `reason`. What the user is told
# comes as a message(), a warning as a warning(). The caller sets the seed.
s300_residual_table <- function(samples, fleets = NULL, years = NULL) {
  if (all(vapply(samples, `[[`, "", "distribution") == "multinomial") &&
      !grepl("^(osa|lambda|resid|whole)_", Sys.getenv("S300_BREAK"))) {
    e <- s300_engine(lapply(samples, function(s) {
      lik <- list(distribution = s$distribution, n_cap = s$n_cap, var_adjust = s$var_adjust,
                  add_to_comp = s$add_to_comp %||% 1e-8)
      s[c("n", "obs")] <- .opal_engine_observed(s$x, 1L, length(s$x), lik, "accumulate",
                                                isTRUE(s$legacy))[c("n", "obs")]
      c(s, list(y = s$p))
    }))$inputs
    data <- .opal_residual_data(e$composition_records, e$comp_obs, fleets, years)
    p <- lapply(samples[data$records$record], `[[`, "p")
    out <- .opal_composition_residuals(data, p, vector("list", length(p)))
    names(out)[names(out) == "record"] <- "sample"
    return(out[c("sample", "bin", "fish", "residual", "include", "reason")])
  }
  info <- lapply(samples, function(s) {
    lambda <- s$lambda %||% 1
    dm <- s$distribution == "dirichlet_multinomial"
    weighted <- s$distribution == "multinomial" || (dm && s300_broken("lambda_on_dm"))
    total <- sum(s$x)
    size <- min(total, s$n_cap, na.rm = TRUE) / s$var_adjust
    n <- if (weighted && lambda > 0) size * lambda else size
    if (weighted && lambda > 0 && s300_broken("lambda_before_cap")) {
      n <- min(total * lambda, s$n_cap, na.rm = TRUE) / s$var_adjust
    }
    if (weighted && lambda > 0 && s300_broken("lambda_after_rounding")) {
      n <- floor(size + 0.5) * lambda
    }
    used <- if (s300_broken("osa_limit_before_adjust")) total else n
    if (s300_broken("lambda_limit_without")) used <- size
    limit <- if (s300_broken("osa_limit_half")) 0.5 else 1
    if (!s300_broken("osa_no_tolerance")) limit <- limit - 1e-9
    counted <- s$distribution != "dirichlet" || s300_broken("osa_dirichlet_too")
    list(n = n, lambda = lambda, counted = counted && lambda > 0,
         small = counted && lambda > 0 && used < limit,
         warn = lambda > 0 && lambda != 1 && s$distribution != "multinomial")
  })
  rows <- lapply(seq_along(samples), function(i) {
    s <- samples[[i]]
    d <- info[[i]]
    K <- length(s$x)
    out <- data.frame(sample = rep(i, K), bin = seq_len(K), fish = NA_real_,
                      residual = NA_real_, include = TRUE, reason = "")
    none <- if (d$lambda == 0) "lambda = 0" else if (d$small) "sample size below 1" else ""
    if (d$small && s300_broken("osa_small_takes_a_draw")) stats::runif(1L)
    if (nzchar(none)) {
      out$include <- FALSE
      out$reason <- none
      return(out)
    }
    if (s$distribution == "dirichlet") {
      out$residual <- s300_residual(s$x / sum(s$x), d$n, s$p, s$theta, s$distribution)
      conc <- if (s300_broken("dir_blank_on_p")) s$p else d$n * s$theta * s$p
      blank <- which(conc < 1e-4)
      if (length(blank) && s300_broken("dir_blank_shifts")) {
        later <- seq_len(K) > blank[1]
        out$residual[later] <- c(out$residual[-1L], NA)[later]
      }
      out$residual[blank] <- NA
      out$include[blank] <- FALSE
      out$reason[blank] <- "concentration below 1e-4"
    } else {
      o <- s$x / sum(s$x)
      a <- s$add_to_comp %||% 1e-8
      # The data take the constant (R54), but not under the default preset's
      # Dirichlet-multinomial.
      if ((s$distribution == "multinomial" || isTRUE(s$legacy)) &&
          !s300_broken("resid_without_constant")) o <- (o + a) / (1 + K * a)
      x <- s300_whole(d$n * o, d$n)
      out$fish <- sum(x)
      out$residual <- s300_residual(x, sum(x), s$p, s$theta, s$distribution)
    }
    out
  })
  table <- do.call(rbind, rows)
  chosen <- vapply(samples, function(s) {
    (is.null(fleets) || (s$fleet %||% "") %in% fleets) &&
      (is.null(years) || (s$year %||% 0) %in% years)
  }, TRUE)
  off <- !chosen[table$sample]
  table$residual[off] <- NA
  table$include[off] <- FALSE
  table$reason[off] <- "not chosen"
  small <- vapply(info, function(d) d$small, TRUE)
  if (any(small)) {
    counted <- vapply(info, function(d) d$counted, TRUE)
    type <- vapply(samples, function(s) s$type, "")
    n <- vapply(info, function(d) d$n, 1)
    share <- if (s300_broken("osa_percent_of_samples")) sum(small) / sum(counted) else
      sum(n[small]) / sum(n[counted])
    message(sprintf(paste(
      "%d of %d length samples and %d of %d weight samples count as less than one fish",
      "(after n_cap and var_adjust), so they have no residual; together they hold %s%% of",
      "the sample size. The fit still uses them."),
      sum(small & type == "length"), sum(counted & type == "length"),
      sum(small & type == "weight"), sum(counted & type == "weight"),
      format(signif(100 * share, 2))))
  }
  warn <- vapply(info, function(d) d$warn, TRUE)
  if (any(warn)) {
    warning("Residuals without the weight: ",
            paste(unique(vapply(samples[warn], function(s) s$fleet %||% "", "")),
                  collapse = ", "), call. = FALSE)
  }
  table
}

# The residuals of index values as `opal_osa()` gives them, with a choice of fleets and
# years. One row per value, in the order of the observations (by time, then index). The
# model is that of s300_index_residuals(). Value: `residual`, `include`, `reason`.
s300_index_osa <- function(logvalue, sd, mu, fleet, year, fleets = NULL, years = NULL) {
  chosen <- (is.null(fleets) | fleet %in% fleets) & (is.null(years) | year %in% years)
  residual <- rep(NA_real_, length(logvalue))
  if (s300_broken("osa_unchosen_left_out")) {
    residual[chosen] <- s300_index_residuals(logvalue[chosen], sd, mu)
  } else {
    residual[chosen] <- s300_index_residuals(logvalue, sd, mu)[chosen]
  }
  data.frame(residual = residual, include = chosen,
             reason = ifelse(chosen, "", "not chosen"))
}

# Setup's message for Dirichlet compositions with empty bins. `samples`: one list per
# sample: `fleet`, `count` on bins `edges`, `distribution`, `min_size`, `max_size`,
# `tails`, `add_to_comp`. Value: nothing; the message comes as a message().
s300_dirichlet_setup <- function(samples) {
  empty <- vapply(samples, function(s) {
    if (s$distribution != "dirichlet") return(0)
    if (s300_broken("empty_before_pooling")) return(sum(s$count == 0))
    x <- s300_sample(s$count, s$edges, add_to_comp = 0, min_size = s$min_size,
                     max_size = s$max_size, tails = s$tails)
    if (is.null(x)) 0 else sum(x$obs == 0)
  }, 1)
  fleet <- vapply(samples, function(s) s$fleet, "")
  for (f in unique(fleet[empty > 0])) {
    message(sprintf(paste(
      "Dirichlet compositions of '%s' have %d empty bins. Pool the tails with min_size",
      "and max_size (tails = \"accumulate\"), or raise add_to_comp."),
      f, sum(empty[fleet == f])))
  }
  invisible(NULL)
}

# One-step-ahead residuals of index values whose log prediction is `mu` + u, with one
# random effect u ~ N(0, re_sd) and observation SD `sd`: the index density inside an
# RTMB model, as the engine runs it.
# `lambda`: the weight of the index; NA values at lambda 0.
s300_index_residuals <- function(logvalue, sd, mu = 0, re_sd = 1, lambda = 1) {
  if (lambda == 0) return(rep(NA_real_, length(logvalue)))
  sd <- s300_weighted_sd(sd, lambda)
  data <- list(y = logvalue)
  f <- function(par) {
    y <- data$y
    y <- RTMB::OBS(y)
    nll <- -RTMB::dnorm(par$u, 0, re_sd, log = TRUE)
    sigma <- if (s300_broken("resid_index_wrong_sd")) sd * 1.1 else sd
    nll - sum(RTMB::dnorm(y, mu + par$u, sigma, log = TRUE))
  }
  environment(f) <- list2env(list(data = data, mu = mu, sd = sd, re_sd = re_sd,
                                  s300_broken = s300_broken), parent = globalenv())
  obj <- RTMB::MakeADFun(f, list(u = 0), random = "u", silent = TRUE)
  if (s300_broken("resid_index_unconditional")) return((logvalue - mu) / sqrt(sd^2 + re_sd^2))
  obj$fn(obj$par)
  RTMB::oneStepPredict(obj, observation.name = "y", method = "oneStepGaussianOffMode",
                       trace = FALSE)$residual
}

# Configurations (these call opal) -----------------------------------------------------
s300_quiet <- function(x) suppressMessages(suppressWarnings(x))

# The engine's `priors` table of a configuration and its engine parameters (opal's code).
# The breaks of R57 undo what it did.
s300_inputs <- function(cfg) {
  broken <- function(name) s300_broken(name) && .opal_setting(cfg, "preset") != "legacy"
  if (s300_broken("r57_legacy_once")) {
    cfg$settings$value[cfg$settings$setting == "preset"] <- list("default")
  }
  if (broken("r57_no_check")) {
    k <- !is.na(cfg$parameters$share)
    cfg$parameters$prior_par1[k] <- cfg$parameters$prior_par1[k][1]
  }
  if (broken("r57_default_per_element")) {
    cfg$settings$value[cfg$settings$setting == "preset"] <- list("legacy")
  }
  e <- s300_quiet(.opal_engine_inputs(cfg))
  # Errors put into what opal's setup gives, for the settings not at their defaults.
  dt <- .opal_setting(cfg, "dt")
  if (s300_broken("prior_dt_ignored")) {
    k <- e$priors$parameter %in% c("log_init_F_f", "log_k")
    e$priors$par1[k] <- e$priors$par1[k] - log(dt)
  }
  if (s300_broken("prior_mapped_only_ignored")) e$priors$use[] <- TRUE
  if (s300_broken("prior_theta_default")) {
    k <- e$priors$parameter == "log_lf_tau"
    e$priors$par1[k] <- 0
    e$priors$par2[k] <- 2
  }
  if (s300_broken("prior_length_in_cm")) {
    k <- e$priors$parameter %in% c("log_L1", "log_L2")
    e$priors$par1[k] <- e$priors$par1[k] - log(10)
  }
  if (s300_broken("theta_bounds_default")) {
    k <- e$bounds$parameter == "log_lf_tau"
    e$bounds$lower[k] <- log(exp(-9))
    e$bounds$upper[k] <- 9
  }
  e
}
# Minus the log prior of a configuration, every parameter moved by `shift` from its start.
s300_prior_of <- function(cfg, shift = 0) {
  e <- s300_inputs(cfg)
  p <- e$priors
  x <- vapply(seq_len(nrow(p)), function(i) e$parameters[[p$parameter[i]]][p$position[i]], 1)
  s300_prior(x + shift, p$distribution, p$par1, p$par2, p$lambda, p$use,
             e$options$lambda_prior)
}
# The number of prior terms of one engine parameter.
s300_prior_count <- function(cfg, parameter) {
  p <- s300_inputs(cfg)$priors
  sum(p$parameter == parameter & p$use & p$lambda > 0)
}
# Setup of a configuration, as a user runs it.
s300_setup <- function(cfg) {
  if (s300_broken("r57_no_check") || s300_broken("r57_default_per_element")) {
    return(s300_inputs(cfg))
  }
  s300_quiet(opal_setup(cfg))
}
# The records of the observations and the weights of the scalar components that setup
# makes (opal's code, #298).
s300_records <- function(cfg) {
  e <- s300_quiet(.opal_engine_inputs(cfg))
  names <- c("recruitment", "initial_recruitment", "prior", "penalty")
  comps <- e$composition_records
  if (s300_broken("records_theta_by_appearance")) {
    fleets <- unique(cfg$data$compositions$fleet)
    comps$dispersion <- match(comps$fleet, fleets)
  }
  obs <- e$comp_obs
  if (s300_broken("records_in_row_order")) obs <- cfg$data$compositions$count
  index_obs <- e$index_obs
  if (s300_broken("index_in_row_order")) index_obs <- log(cfg$data$indices$value)
  list(compositions = comps, index = e$index_records, comp_obs = obs, index_obs = index_obs,
       parameters = e$parameters,
       weights = setNames(e$options[paste0("lambda_", names)], names))
}
