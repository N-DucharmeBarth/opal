# The process functions and curves of the new engine (#299): R/engine-curves.R.

process <- function(quantity, form) .opal_form_function(quantity, form, "engine")

test_that("every form that runs has its function in the registry", {
  # Catchability belongs to the likelihood (#300, #302), and "none" is no process.
  for (q in setdiff(.opal_form_quantities(reserved = FALSE), c("catchability", "survival"))) {
    for (f in setdiff(.opal_form_names(q), "none")) {
      if (.opal_form(q, f)$stage == "1a") {
        expect_true(is.function(process(q, f)), info = paste(q, f))
      }
    }
  }
})

growth_values <- list(log_L1 = log(20), log_L2 = log(80), log_k = log(log(2)), A1 = 1, A2 = 3)

test_that("growth, its SD and K multipliers equal the hand calculation", {
  vb <- process("growth", "von_bertalanffy")
  options <- list(first_age = 1, plus_group = "none")
  g <- vb(1:3, growth_values, options)
  # With exp(-k) = 1/2 the curve has gone 0, (1/2) / (3/4) and all of the way at age 1 to 3.
  expect_equal(g$length, 20 + 60 * c(0, 0.5 / 0.75, 1), tolerance = 1e-12)
  expect_equal(g$reference_length, list(20, 80), tolerance = 1e-12)
  expect_identical(g$reference_age, list(1, 3))
  sd_options <- c(list(age = 1:3), g[c("reference_age", "reference_length")])
  # The CV goes from 0.1 to 0.2 with length, so it is 1/6 at 60.
  expect_equal(process("growth_variability", "cv")(
    g$length, list(log_CV1 = log(0.1), log_CV2 = log(0.2)), sd_options),
    c(20 * 0.1, 60 * (0.1 + 0.1 * 40 / 60), 80 * 0.2), tolerance = 1e-12)
  expect_equal(process("growth_variability", "sd")(
    g$length, list(log_SD1 = log(2), log_SD2 = log(8)), sd_options),
    c(2, 2 + 6 * 40 / 60, 8), tolerance = 1e-12)
  # Below and from the reference ages on, the SD is constant.
  wide <- vb(0:4, growth_values, options)
  expect_equal(process("growth_variability", "sd")(
    wide$length, list(log_SD1 = log(2), log_SD2 = log(8)),
    list(age = 0:4, reference_age = list(1, 3), reference_length = list(20, 80)))[c(1, 4, 5)],
    c(2, 8, 8), tolerance = 1e-12)

  # K doubles from the age of the multiplier with index 2: 2 when the first age is 1, and 1
  # when it is 0. Linf comes from the K of the oldest age.
  k <- c(growth_values, list(log_k_mult = log(2)))
  Linf <- 20 + 60 / (1 - 1 / 16)
  options$index <- list(log_k_mult = 2)
  expect_equal(vb(1:3, k, options)$length,
               c(20, Linf - (Linf - 20) / 2, Linf - (Linf - 20) / 2 / 4), tolerance = 1e-12)
  options$first_age <- 0
  expect_equal(vb(1:3, k, options)$length,
               c(20, Linf - (Linf - 20) / 4, Linf - (Linf - 20) / 16), tolerance = 1e-12)
})

test_that("Richards, cessation and the plus-group length are get_growth()'s", {
  options <- list(first_age = 1, plus_group = "none")
  g <- process("growth", "richards")(1:6, c(growth_values, list(richards_b = -0.7)), options)
  expect_identical(g$length, get_growth(6, 1, 3, exp(log(20)), exp(log(80)), log(log(2)),
                                        growth_model = "richards", b = -0.7))
  par <- list(A1 = 2, A2 = 5, log_L0 = log(15), log_rmax = log(9), log_k_gc = log(0.6),
              t50_gc = 4, growth_age_offset = -0.5)
  g <- process("growth", "cessation")(1:6, par, options)
  expect_equal(g$length, get_growth(6, 2, 5, growth_model = "cessation", L0 = 15,
                                    log_rmax = log(9), log_k_gc = log(0.6), t50 = 4,
                                    age_offset = -0.5), tolerance = 1e-14)
  expect_identical(g$reference_length, list(g$length[2], g$length[5]))
  par$growth_age_offset <- NULL
  expect_gt(process("growth", "cessation")(1:6, par, options)$length[1], g$length[1])
  options$plus_group <- "ss3_approximation"
  expect_equal(process("growth", "von_bertalanffy")(1:6, growth_values, options)$length,
               get_growth(6, 1, 3, 20, 80, log(log(2)), plus_group_adjust = TRUE),
               tolerance = 1e-14)
})

test_that("Beverton-Holt, weight and vectors", {
  sr <- process("stock_recruit", "beverton_holt")(
    NULL, list(log_B0 = log(150), log_h = log(0.6), log_sigma_r = 0),
    list(spawning_per_recruit = 1.5))
  expect_equal(unlist(sr[c("B0", "R0", "alpha", "beta")], use.names = FALSE),
               c(150, 100, 120, 30), tolerance = 1e-12)
  # R0 at B0 and h R0 at a fifth of it; the unfished stock maintains R0.
  expect_equal(sr$recruits(c(150, 30)), c(100, 60), tolerance = 1e-12)
  expect_equal(sr$equilibrium(1.5), 100, tolerance = 1e-12)
  expect_equal(process("length_weight", "power")(c(10, 20), list(lw_a = 1e-5, lw_b = 3), NULL),
               1e-5 * c(10, 20)^3)
  for (q in c("natural_mortality", "maturity", "fecundity", "weight", "sex_ratio",
              "spawning_potential")) {
    expect_identical(process(q, "vector")(1:2, list(v = c(0.3, 0.4)), list()), c(0.3, 0.4))
  }
})

test_that("a vector at length is converted by the key, by its basis and not its length", {
  # Bins 0-20-40-60, mean lengths 20 and 40, SD 10.
  P <- stats::pnorm
  key <- cbind(c(P(0) - P(-2), P(2) - P(0), P(4) - P(2)),
               c(P(-2) - P(-4), P(0) - P(-2), P(2) - P(0)))
  key <- key / rep(colSums(key) + 1e-12, each = 3)
  expect_equal(get_pla(c(0, 20, 40), c(20, 40, 60), c(20, 40), c(10, 10)), key,
               tolerance = 1e-14)
  expect_equal(.opal_engine_at_age(key, c(0.4, 0.2, 0.1)),
               c(sum(key[, 1] * c(0.4, 0.2, 0.1)), sum(key[, 2] * c(0.4, 0.2, 0.1))))

  # A length grid with as many bins as age classes: only `basis` says which one M is at.
  cfg <- engine_config()
  cfg$settings$value[[which(cfg$settings$setting == "length_bin_count")]] <- 6L
  cfg$settings$value[[which(cfg$settings$setting == "length_bin_width")]] <- 20
  at_age <- .opal_engine_inputs(cfg)
  at_age$constants$M <- seq(0.1, 0.35, by = 0.05)
  at_length <- at_age
  at_length$versions$basis[at_length$versions$quantity == "natural_mortality"] <- "length"
  a <- .opal_engine_curves(at_age$parameters, at_age)$biology[[1]]
  l <- .opal_engine_curves(at_length$parameters, at_length)$biology[[1]]
  expect_identical(dim(a$key), c(6L, 6L))
  expect_identical(a$natural_mortality, at_age$constants$M)
  expect_equal(l$natural_mortality, colSums(l$key * at_age$constants$M), tolerance = 1e-14)
})

test_that("a curve is made once per version, and a key once per growth", {
  e <- .opal_engine_inputs(engine_late_mortality())
  expect_identical(nrow(e$biology), 2L)
  calls <- new.env()
  calls$n <- c(key = 0, sel = 0)
  key <- get_pla
  logistic <- sel_logistic
  local_mocked_bindings(
    get_pla = function(...) { calls$n["key"] <- calls$n["key"] + 1; key(...) },
    sel_logistic = function(...) { calls$n["sel"] <- calls$n["sel"] + 1; logistic(...) })
  curves <- .opal_engine_curves(e$parameters, e)
  expect_identical(calls$n, c(key = 1, sel = 2))
  M <- lapply(curves$biology, `[[`, "natural_mortality")
  expect_equal(M, list(rep(0.2, 6), rep(0.4, 6)))
  expect_identical(curves$selectivity[[1]], curves$selectivity[[2]])
})
