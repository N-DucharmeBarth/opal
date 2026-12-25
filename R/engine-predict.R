# Residuals of models with random effects in the new engine (#300) ----------------------
#
# dev/ENGINE-SPEC.md R7. RTMB's oneStepPredict() integrates the random effects out and gives
# for each observation, given those before it, the density at the observed value and the
# integrals (sums, for counts) below and above it. The functions here ask for them and return
# their logs relative to the density: the columns of .opal_count_tails(), plus the `reason` why
# there are none. An evaluation that fails is a blank residual, never a number.
#
# Sources
# * One-step-ahead residuals: Thygesen et al. (2017); for compositions Trijoulet et al.
#   (2023). oneStepPredict() and tmbprofile(): TMB (Kristensen et al. 2016) and RTMB.
# * The ends of the walks, the repeats for outliers, the shift of the log indices and the
#   logits of the shares: opal 0.2.4 (R/opal-residuals.R, #393).

.opal_reason <- list(
  failed = "could not be calculated: the model has no finite value at a possible observation",
  unchecked = "could not be calculated: the steps of the calculation cannot be checked",
  nonfinite = "non-finite residual",
  integral = "could not be calculated: an extreme outlier, or a failure of the integration",
  empty = "expected share almost zero: residual cannot be calculated")

.opal_reason_outlier <- function(above) {
  paste0("extreme outlier: beyond the range of the calculation (far ",
         ifelse(above, "above", "below"), " its prediction)")
}

# The largest log ratio of the other values' probability to that of the observed one for
# which RTMB's integrals are read: exp(709) is the largest number R can hold.
.opal_reach <- 650

# The checked call of RTMB -------------------------------------------------------------

# RTMB's predictions of the observations `subset` of `name`, given those in `conditional`
# and those before each in `subset`. `object` is a model made by .opal_engine_object().
# Value: one row for each, with `below`, `at` and `above`, and the `reason` of a failure;
# `short` marks a walk that ended because it had made the largest number of steps.
#
# With `walk` RTMB evaluates the model at points up and down from the observed value until
# the probability is small, or at an end of `range`, and then sums or integrates over them.
#
# WORKAROUND. If the model fails at one of these points, TMB 1.9.25 stops the walk there as if
# it had reached the end, and gives a finite but wrong integral without a warning: see
# orchestration/opal-stage-1b/issue-draft-tmb-profile-na.md in opal-sandbox (TMB issue: number
# to follow). The only sign is the line "y is NA: break", which tmbprofile() prints when its own
# argument `trace` is above 1. So `tra = 2` below, which R passes on to it as `trace`, and
# .opal_read_walks() reads what is printed. When TMB itself warns of such a walk, or returns NaN
# for it, .opal_read_walks() and .opal_walks_readable() are replaced by that.
.opal_predict <- function(object, name, subset, conditional = NULL, walk = TRUE, ...) {
  n <- length(subset)
  blank <- function(reason) {
    data.frame(below = rep(NaN, n), at = NaN, above = NaN, reason = reason, short = FALSE)
  }
  if (walk && !.opal_walks_readable()) return(blank(.opal_reason$unchecked))
  # RTMB prints the failure of one observation and goes on, but stops when all have failed. Its
  # own residuals, which are not used, can be NaN in the tails.
  old <- options(show.error.messages = FALSE)
  on.exit(options(old))
  ask <- function(...) {
    withCallingHandlers(
      tryCatch(RTMB::oneStepPredict(object, observation.name = name,
                                    method = "oneStepGeneric", subset = subset,
                                    conditional = conditional, parallel = FALSE, ...),
               error = identity),
      warning = function(w) {
        if (is.call(conditionCall(w)) && identical(conditionCall(w)[[1L]], quote(qnorm))) {
          invokeRestart("muffleWarning")
        }
      })
  }
  if (walk) {
    printed <- utils::capture.output(q <- ask(trace = TRUE, tra = 2, ...))
  } else {
    q <- ask(trace = FALSE, ...)
  }
  if (inherits(q, "error")) {
    if (!identical(conditionCall(q), quote(pred$nlcdf.lower))) stop(q)
    q <- data.frame(nll = rep(NaN, n), nlcdf.lower = NaN, nlcdf.upper = NaN)
  }
  # RTMB's lower integral of a count includes the observed one.
  discrete <- isTRUE(list(...)$discrete)
  below <- if (discrete) log(pmax(exp(q$nll - q$nlcdf.lower) - 1, 0)) else q$nll - q$nlcdf.lower
  out <- data.frame(below = below, at = if (discrete) 0 else -Inf, above = q$nll - q$nlcdf.upper,
                    reason = "", short = FALSE)
  if (walk) {
    walks <- .opal_read_walks(printed, n)
    # An incomplete walk has no value in RTMB either.
    if (is.null(walks) || any(walks$incomplete & !is.na(out$below))) {
      return(blank(.opal_reason$unchecked))
    }
    out$short <- walks$short
    failed <- walks$incomplete | walks$failed
    out$reason[failed] <- .opal_reason$failed
  }
  out$reason[out$reason == "" & (is.na(out$below) | is.na(out$above))] <- .opal_reason$nonfinite
  out[out$reason != "", c("below", "at", "above")] <- NaN
  out
}

# What oneStepPredict() printed for `n` observations: for each its position, "profile up", the
# lines of the walk up, "profile down" and those of the walk down. Value: for each whether the
# walk `failed` at a point; was `incomplete`, because the model fails at the observed value
# itself; or was `short`. NULL if anything else was printed: then nothing is known.
.opal_read_walks <- function(printed, n) {
  start <- which(startsWith(printed, "["))
  if (!identical(printed[start], paste("[1]", seq_len(n))) || start[1L] != 1L) return(NULL)
  number <- "(Inf|[0-9]+[.][0-9]+)"
  step <- grepl(paste0("^(halve|double) step size [(]to -?", number, "[)]$"), printed)
  change <- grepl(paste0("^delta y=", number, " > ", number, ": break$"), printed)
  bound <- printed %in% c("below minimum value: break", "above maximum value: break")
  # An infinite value is a failure too.
  failure <- printed == "y is NA: break" | (change & startsWith(printed, "delta y=Inf"))
  end <- change | bound | failure
  up <- printed == "profile up"
  down <- printed == "profile down"
  if (!all(step | end | up | down | seq_along(printed) %in% start)) return(NULL)
  # In letters: a walk is u, its steps and an end or none, then the same from d.
  letter <- ifelse(up, "u", ifelse(down, "d", ifelse(step, "s", ifelse(failure, "f", "e"))))
  of <- findInterval(seq_along(printed), start)
  walk <- vapply(split(letter[-start], factor(of[-start], seq_len(n))), paste, "", collapse = "")
  whole <- grepl("^us*[ef]?ds*[ef]?$", walk)
  incomplete <- walk %in% c("", "u")
  if (!all(whole | incomplete)) return(NULL)
  data.frame(failed = grepl("f", walk, fixed = TRUE), incomplete = incomplete,
             short = whole & !grepl("^us*[ef]ds*[ef]$", walk))
}

# Whether TMB prints a failed walk as .opal_read_walks() expects: once per session, with three
# observations of a model that fails above the first, not at all, and at the last.
.opal_walks_readable <- function() {
  if (is.null(.opal_walks$readable)) .opal_walks$readable <- .opal_try_walks()
  .opal_walks$readable
}
.opal_walks <- new.env(parent = emptyenv())

.opal_warn_unreadable <- function() {
  if (.opal_walks_readable()) return(invisible(NULL))
  .opal_warn("osa_steps_unreadable", paste0(
    "RTMB's calculation of residuals with random effects cannot be checked for failures with ",
    "the installed TMB (", utils::packageVersion("TMB"), "), so there are no such residuals of ",
    "indices and counts."))
}

.opal_try_walks <- function() {
  .opal_walks$readable <- TRUE
  on.exit(.opal_walks$readable <- NULL)
  y <- c(1, 1, 1)
  model <- function(p) {
    y <- RTMB::OBS(y)
    if (!inherits(y, "osa")) return(sum(y) + p$u^2)
    on <- y@keep[, 1L]
    at <- on[1L] * (1 - on[2L]) * (y@x[1L] - 1) + on[3L]
    sum(on * (y@x - 1)^2) + p$u^2 + 1e-9 * sqrt(0.5 - at)
  }
  object <- RTMB::MakeADFun(model, list(u = 0), random = "u", silent = TRUE)
  q <- tryCatch(.opal_predict(object, "y", 1:3, discrete = TRUE, range = c(0, 3), seed = 1L,
                              adaptive = FALSE, ytol = 25, maxit = 3), error = identity)
  if (inherits(q, "error")) return(FALSE)
  identical(q$reason, c(.opal_reason$failed, "", .opal_reason$failed)) &&
    isTRUE(all.equal(unlist(q[2L, 1:3]), c(below = -1, at = 0, above = log(exp(-1) + exp(-4)))))
}

# One call for the `cells` that have none of `others` between them: RTMB has either all or none
# of the observations that are not asked for in all residuals of a call.
.opal_predict_runs <- function(cells, others, ask) {
  runs <- split(cells, findInterval(cells, sort(others)))
  out <- do.call(rbind, lapply(runs, function(k) ask(k, seq_len(k[1L] - 1L))))
  row.names(out) <- NULL
  out
}

# Compositions -------------------------------------------------------------------------

# The model for the composition residuals of `inputs`, whose records and `comp_obs` are those
# of .opal_residual_data(). RTMB varies each Dirichlet observation as the logit of the bin's
# share of what the bins before it leave: the beta density of the share can be infinite at 0
# and 1, that of the logit is smooth, and a residual is the same on any increasing scale.
.opal_residual_object <- function(inputs, objective, parameters) {
  r <- inputs$composition_records
  inputs$composition_records$logit <- r$distribution == "dirichlet"
  object <- .opal_engine_object(inputs, objective, parameters, silent = TRUE)
  .opal_observe_logits(object, r)
}
.opal_observe_logits <- function(object, records) {
  for (i in which(records$distribution == "dirichlet")) {
    k <- records$obs_start[i]:records$obs_end[i]
    p <- object$env$obs$comp_obs[k]
    object$env$obs$comp_obs[k] <- c(log(p[-length(p)]) - log(rev(cumsum(rev(p)))[-1L]), 0)
  }
  object
}

# The predictions for the rows `k` of `data$table`, `data` as made by .opal_residual_data(),
# with the random effects integrated out; other series are held at their values. `p` and
# `theta` by record are at the fitted random effects. Counts and proportions need calls of
# their own.
.opal_predict_compositions <- function(object, data, p, theta) function(k) {
  r <- data$records
  table <- data$table
  j <- match(table$record, r$record)
  counts <- .opal_composition_is(r$distribution, "counts")
  drawn <- table$cell[table$drawn]
  out <- data.frame(below = rep(NaN, length(k)), at = NaN, above = NaN, reason = "")
  some <- counts[j[k]]
  if (any(some)) {
    cells <- table$cell[k[some]]
    ytol <- .opal_count_walk(r, data$comp_obs, table[k[some], ], j[k[some]], p, theta)
    out[some, ] <- .opal_predict_counts(object, cells, setdiff(drawn, cells), max(r$n[counts]),
                                        ytol)
  }
  if (any(!some)) {
    cells <- table$cell[k[!some]]
    shares <- .opal_predict_shares(object, cells, setdiff(drawn, cells))
    # With almost no concentration, in the bin or in all after it, the density of the logit is
    # too wide and flat to integrate, which says nothing about the observation.
    small <- vapply(k[!some], function(i) {
      s <- j[i]
      a <- r$n[s] * theta[[s]] * p[[s]]
      min(a[table$bin[i]], sum(a[-seq_len(table$bin[i])])) < 1e-3
    }, logical(1))
    shares$reason[shares$reason != "" & small] <- .opal_reason$empty
    out[!some, ] <- shares
  }
  out
}

# How far a sum over counts goes: until the probability has changed by exp(ytol). What lies
# below exp(-25) of the probability of the observed count does not matter. A beta-binomial
# with shapes a and b far below 1, for the bin and for those after it, has nearly all its
# probability at 0 and at all n fish left. Between them it falls to about 4a / n of that at 0,
# or 4b / n of that at n; a walk of 25 + log(n / (4 max(a, b))) that stops there has missed less
# than exp(-25). `rows` are the rows of the residuals' table that are asked for.
.opal_count_walk <- function(records, comp_obs, rows, j, p, theta) {
  deep <- which(records$distribution[j] == "dirichlet_multinomial")
  gap <- vapply(deep, function(i) {
    s <- j[i]
    b <- rows$bin[i]
    left <- sum(comp_obs[(records$obs_start[s] + b - 1L):records$obs_end[s]])
    log(left / (4 * theta[[s]] * max(p[[s]][b], sum(p[[s]][-seq_len(b)]))))
  }, numeric(1))
  min(25 + max(0, gap), .opal_reach)
}

# Counts: the sums over whole numbers up and down from the observed one. They have to go one
# past the `largest` sample: otherwise RTMB takes a bin with all the fish for the start of an
# upper tail. If the other counts together are more than exp(ytol) times as probable, the count
# is an outlier, and the sum is made again with a longer reach. `others` have a residual that is
# not asked for. The bins without a residual do not matter: given those before, they are certain.
.opal_predict_counts <- function(object, cells, others, largest, ytol = 25) {
  .opal_warn_unreadable()
  ask <- function(ytol) function(subset, conditional) {
    .opal_predict(object, "comp_obs", subset, conditional, discrete = TRUE, seed = 1L,
                  range = c(0, largest + 1), adaptive = FALSE, ytol = ytol, maxit = largest + 1)
  }
  out <- .opal_predict_runs(cells, others, ask(ytol))
  above <- function(ytol) which(pmax(out$below, out$above) > ytol)
  for (k in above(ytol)) {
    out[k, ] <- ask(.opal_reach)(cells[k], seq_len(cells[k] - 1L))
  }
  k <- above(.opal_reach)
  out$reason[k] <- .opal_reason_outlier(out$below[k] > out$above[k])
  out[c("below", "at", "above", "reason")]
}

# Proportions: RTMB integrates the density itself (splineApprox = FALSE) and gives no value if
# it fails anywhere. A spline through the points of a walk would miss the sharp bend that the
# density has when a bin's concentration is far below 1. The integral can also fail for an
# observation far in the tail, from about 7 on; RTMB does not tell the two apart.
.opal_predict_shares <- function(object, cells, others) {
  out <- .opal_predict_runs(cells, others, function(subset, conditional) {
    .opal_predict(object, "comp_obs", subset, conditional, walk = FALSE, discrete = FALSE,
                  range = c(-Inf, Inf), splineApprox = FALSE, seed = NULL)
  })
  out$reason[out$reason != ""] <- .opal_reason$integral
  out[c("below", "at", "above", "reason")]
}

# Indices ------------------------------------------------------------------------------

# Added to the log indices and their means for residuals with random effects: RTMB also
# integrates the mean of an observation, which fails when it is near 0.
.opal_index_shift <- 100

# The residuals of the values `cells` of `index_obs`, with a `reason` for a blank one. RTMB
# walks up and down from the observation until the objective has changed by 10 and integrates
# a spline through the points. The walk of an outlier then ends before the bulk of the
# distribution, and its residual came out near 3 to 4 whatever its size. A residual above 2 is
# therefore computed again with longer and longer walks until two of them agree: a walk that
# ends too early gives another value than the next. A walk that failed at a point ends it: the
# residual is blank, also if two walks would agree.
#
# The points must stay close (`ystep`, the largest change between two of them) in the longer
# walks too: where the mean is curved in the random effects, the density bends sharply within
# a few index errors. The walks get longer in small steps, because the integration can miss the
# part near the observation in a walk much longer than needed. RTMB's method "cdf" would be
# faster, but its Laplace approximation is of a normal distribution function, a step where the
# index error is small next to the random effects: 0.7 for an exact residual of 0.5 (0.2.4).
.opal_predict_index <- function(object, cells, others) {
  .opal_warn_unreadable()
  object$env$obs$index_obs <- object$env$obs$index_obs + .opal_index_shift
  on.exit(object$env$obs$index_obs <- object$env$obs$index_obs - .opal_index_shift)
  predict <- function(subset, conditional, ...) {
    q <- .opal_predict(object, "index_obs", subset, conditional, discrete = FALSE, seed = NULL,
                       ...)
    data.frame(residual = .opal_tail_residual(as.matrix(q[1:3]), 0.5), reason = q$reason,
               short = q$short)
  }
  out <- .opal_predict_runs(cells, others, predict)
  stopped <- c(.opal_reason$failed, .opal_reason$unchecked)
  again <- !out$reason %in% stopped & (!is.finite(out$residual) | abs(out$residual) > 2 | out$short)
  for (k in which(again)) {
    last <- if (out$short[k]) NaN else out$residual[k]
    for (ytol in c(30, 45, 70, 100, 150, 225, 340, 500, .opal_reach)) {
      q <- predict(cells[k], seq_len(cells[k] - 1L), ytol = ytol, ystep = 0.3,
                   maxit = 80 * ytol)
      z <- if (q$short) NaN else q$residual
      agree <- isTRUE(abs(z - last) < 1e-3)
      last <- z
      if (agree || q$reason %in% stopped) break
    }
    # The walk of 500 ends too early beyond about 31, and the longest, beyond about 35, still
    # gives more than 30. Anything else is a failure of the calculation.
    out$reason[k] <- if (q$reason %in% stopped) q$reason else if (agree) "" else
      if (is.finite(z) && abs(z) > 30) .opal_reason_outlier(z > 0) else .opal_reason$nonfinite
    out$residual[k] <- z
  }
  out$residual[out$reason != ""] <- NA
  out[c("residual", "reason")]
}
