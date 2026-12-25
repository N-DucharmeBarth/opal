# Spec tests of opal #299: the demand of the penalty on high rates under the default preset
# (`penalty_reads = "largest_rate"`), after the second review (finding S1, 2026-12-25). The
# rate that would take the whole catch is
#   demand = catch s_max / (V + 1e-40),   V the vulnerable stock, s_max the largest selectivity,
# and the lost-catch term keeps its 1e-24:
#   L = log((V + 1e-6) / (V + 1e-24)),   lost = (L - 1e-6)^2 / eps.
# Every value here is from those two lines and the penalty on a demand, by hand.
#
# 100 fish in three ages, (40, 30, 30), a catch in numbers and selectivity s at every age:
# V = 100 s, and demand = catch s / (100 s + 1e-40), which is catch / 100 down to s of about
# 1e-38.

s299d_options <- list(penalty_reads = "largest_rate", cap_eps = 0.001,
                      catch_penalty_eps = 0.001)
s299d_total <- function(s, catch) {
  "c" <- RTMB::ADoverload("c")
  .opal_harvest_rate_removal(matrix(c(40, 30, 30), 3, 1), catch, FALSE, list(c(s, s, s)),
                             c(1, 1, 1), NULL, s299d_options)$penalty
}
# The penalty on a demand (posfun of 1 - demand), and on the share of the catch found.
s299d_rate <- function(demand) {
  z <- (0.001 - (1 - demand)) / 0.001
  (0.001 * (max(z, 0) + log1p(exp(-abs(z)))))^2 / 0.001
}
s299d_lost <- function(V) max(0, log((V + 1e-6) / (V + 1e-24)) - 1e-6)^2 / 0.001
s299d_equal <- function(x, y, tolerance = 1e-9) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance)
}

test_that("a catch of 20 times the fish: moving off them never lowers the penalty", {
  # s from 1 to 1e-35 in steps of a quarter of a factor of 10.
  s <- 10^-seq(0, 35, by = 0.25)
  total <- vapply(s, s299d_total, numeric(1), catch = 2000)
  expect_true(all(is.finite(total)))
  # Far off the fish both terms are level, but for the guard itself: at s = 1e-35, V = 1e-33,
  # it takes 1e-7 off the demand and 2e-8 off the total.
  expect_gt(min(diff(total) / total[-1L]), -1e-7)
})

test_that("a catch of 20 times the fish at s of 1e-25, 1e-27 and 1e-42, by hand", {
  # Demand 20 at both, V = 1e-23 and 1e-25: 361038.001 on the rate.
  s299d_equal(s299d_total(1e-25, 2000), 19.001^2 / 0.001 + s299d_lost(1e-23))
  s299d_equal(s299d_total(1e-27, 2000), 19.001^2 / 0.001 + s299d_lost(1e-25))
  # V = 1e-40, the guard itself: demand 2000e-42 / 2e-40 = 10, and L = log(1e18).
  s299d_equal(s299d_total(1e-42, 2000), 9.001^2 / 0.001 + (18 * log(10) - 1e-6)^2 / 0.001)
})

test_that("the slope in log(s) at 1e-26 is that of the lost catch, and negative", {
  tape <- RTMB::MakeTape(function(p) s299d_total(exp(p[1]), 2000), log(1e-26))
  slope <- c(tape$jacobian(log(1e-26)))
  expect_lt(slope, 0)
  # V = 1e-24: the demand stays at 20, V / (V + 1e-24) = 1/2 and V / (V + 1e-6) = 1e-18.
  L <- log(1e-6 / 2e-24) - 1e-6
  s299d_equal(slope, -2 * L / 0.001 * (0.5 - 1e-18), tolerance = 1e-7)
})

# A control: the same with 1e-24.
test_that("a catch of 1.2 times the fish at an ordinary V", {
  # V = 100: demand 1.2, nothing lost. 0.201^2 / 0.001.
  s299d_equal(s299d_total(1, 120), 40.401)
})

# A control: the limit that stays, the same with 1e-24.
test_that("at s of 0 the total is the lost-catch term alone, finite with a finite slope", {
  lost <- (18 * log(10) - 1e-6)^2 / 0.001
  s299d_equal(s299d_total(0, 4300), lost)
  # Less than on the fish, where the demand is 43.
  s299d_equal(s299d_total(1, 4300), 42.001^2 / 0.001)
  expect_lt(s299d_total(0, 4300), s299d_total(1, 4300))
  for (built in c(0, 0.5)) {
    tape <- RTMB::MakeTape(function(p) s299d_total(p[1], 4300), built)
    s299d_equal(tape(0), lost)
    expect_true(is.finite(c(tape$jacobian(0))), label = paste("tape built at", built))
  }
})
