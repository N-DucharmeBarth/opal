# Specification tests of #348: objective, gradient and stored values are
# unchanged. The numbers were computed with upstream `dev` at b2fa93c0.

unchanged348 <- list(
  opaka_quickstart_fit.rds = list(names = c("log_B0", "log_cpue_q[1]", "log_cpue_q[2]"),
    objective = 1832.4121283811298, par = 41.3551511304671,
    gradient = c(186.6361200761946, 96.960149839007158, 7.0738835156689817)),
  io_yft_age_sf_fit.rds = list(names = c("log_B0", "log_cpue_q[1]", "log_cpue_q[2]"),
    objective = 15601.987152563617, par = 157.90226508298642,
    gradient = c(118.88883928060173, 109.28983976650517, 95.744763501077145)),
  assessment_example.rds = list(names = c("log_B0", "log_cpue_q[1]", "log_cpue_q[2]"),
    objective = 240.37832306051087, par = 11.871516120618297,
    gradient = c(0.1290773378263293, 14.639556211835817, 14.639667512797995)))

unchanged348_configured <- list(objective = 394.44205718903436,
  gradient = c(-1.3997365540425284, -1.1685334054435825, -22.331293685149284,
               -0.97154897528115702, 9.406737272981994),
  target = "e8e1b4014126f4168d3bdf51fc5dae44")

test_that("the bundled stored fits reproduce their objective and gradient", {
  stored <- function(file) {
    suppressWarnings(opal_read(system.file("extdata", file, package = "opal")))
  }
  for (file in names(unchanged348)) {
    x <- stored(file)
    runtime <- spec348_quiet(opal:::.opal_refit_runtime(x))
    par <- x$fit$opt$par
    want <- unchanged348[[file]]
    expect_identical(spec348_names(par)[seq_len(3)], want$names, info = file)
    expect_equal(as.numeric(runtime$fn(par)), want$objective, tolerance = 1e-8, info = file)
    expect_equal(sum(abs(par)), want$par, tolerance = 1e-10, info = file)
    expect_equal(as.numeric(runtime$gr(par + 0.01))[seq_len(3)], want$gradient,
                 tolerance = 1e-6, info = file)
  }
})

test_that("a configured model has the objective, gradient and identity it had", {
  obj <- spec348_obj(spec348_config())
  runtime <- opal:::.opal_refit_runtime(obj)
  par <- runtime$par
  expect_equal(as.numeric(runtime$fn(par)), unchanged348_configured$objective, tolerance = 1e-8)
  expect_equal(as.vector(runtime$gr(par))[c(1, 2, 4, 7, 23)], unchanged348_configured$gradient,
               tolerance = 1e-6)
  expect_identical(obj$identity$target, unchanged348_configured$target)
})
