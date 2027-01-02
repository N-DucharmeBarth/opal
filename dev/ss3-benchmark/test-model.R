# A test model with the choices of Stock Synthesis, one switch for each: an annual model of one sex with two fisheries.
# It is not opal. With every switch as in Stock Synthesis it gives that run's numbers at age (make-results.R checks it).
L_at <- function(age) 67.5 - 61.5 * exp(-0.242 * age)
bins <- function(width) if (width == 5) 5 + 5 * (0:16) else 1:94
key <- function(age, width, tails) {          # [length, age]
  lo <- bins(width); up <- c(lo[-1], tail(lo, 1) + width); L <- L_at(age); s <- 0.085 * L
  P <- vapply(seq_along(L), function(a) pnorm(up, L[a], s[a]) - pnorm(lo, L[a], s[a]), numeric(length(lo)))
  if (tails == "accumulate") { P[1, ] <- P[1, ] + pnorm(lo[1], L, s); n <- length(lo); P[n, ] <- P[n, ] + 1 - pnorm(tail(up, 1), L, s); P } else t(t(P) / (colSums(P) + 1e-12))
}
# The curves at length with SS3's estimates: logistic for the two fisheries.
at_length <- function(fleet, mid) { p <- list(c(36.0793, 3.96382), c(40, 11))[[fleet]]; 1 / (1 + exp(-log(19) * (mid - p[1]) / p[2])) }
weight <- function(mid) 1.75e-5 * mid^2.99
# Selectivity and mean weight of the selected fish at age. `offset`: age within the year.
fleet_curves <- function(offset, width, within, tails) lapply(1:2, function(f) {
  mid <- bins(width) + width / 2; P <- key(0:43 + offset, width, tails); s <- at_length(f, mid); sel <- colSums(P * s); wbar <- colSums(P * weight(mid))
  list(sel = sel, w = if (within == "selected") colSums(P * s * weight(mid)) / pmax(sel, 1e-300) else wbar)
})
run <- function(N1, recruits, catch, potential, curves, timing, M = 0.135, n_pulse = 50) {
  N <- N1; out <- matrix(NA, nrow(catch) + 1, 44); CA <- list(out[-1, ], out[-1, ]); out[1, ] <- N; z0 <- exp(-M)
  take <- function(N, C) { u <- vapply(1:2, function(f) C[f] / sum(N * curves[[f]]$sel * curves[[f]]$w), 0); lapply(1:2, function(f) N * u[f] * curves[[f]]$sel) }
  for (y in seq_len(nrow(catch))) {
    C <- catch[y, ]
    if (timing == "continuous") {             # Baranov, F at every age constant over the year
      g <- function(lf) { Fa <- exp(lf[1]) * curves[[1]]$sel + exp(lf[2]) * curves[[2]]$sel; Z <- M + Fa; a <- N * (1 - exp(-Z)) / Z; vapply(1:2, function(f) sum(a * exp(lf[f]) * curves[[f]]$sel * curves[[f]]$w), 0) }
      lf <- log(c(.02, .02)); for (k in 1:60) lf <- lf + log(C / g(lf))
      Fa <- exp(lf[1]) * curves[[1]]$sel + exp(lf[2]) * curves[[2]]$sel; Z <- M + Fa; a <- N * (1 - exp(-Z)) / Z
      for (f in 1:2) CA[[f]][y, ] <- a * exp(lf[f]) * curves[[f]]$sel; N <- N * exp(-Z)
    } else {
      at <- switch(timing, start = 0, middle = .5, pulses = (seq_len(n_pulse) - .5) / n_pulse); last <- 0; got <- list(0, 0)
      for (k in seq_along(at)) { N <- N * exp(-M * (at[k] - last)); last <- at[k]; tk <- take(N, C / length(at)); N <- N - tk[[1]] - tk[[2]]; got <- Map(`+`, got, tk) }
      N <- N * exp(-M * (1 - last)); for (f in 1:2) CA[[f]][y, ] <- got[[f]]
    }
    N <- c(recruits[y], N[1:42], N[43] + N[44]); out[y + 1, ] <- N
  }
  list(N = out, ssb = as.numeric(out %*% potential), catch = CA)
}
