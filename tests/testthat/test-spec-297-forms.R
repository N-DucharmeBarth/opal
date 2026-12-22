# Specification tests of opal #297, one form registry. Written from the
# specification, not from the implementation. Each test names its source:
# "design" = the accepted design of #297 (sections 1-9; section 9 overrides),
# "CONFIG" = dev/CONFIG-SPEC.md, "ENGINE" = dev/ENGINE-SPEC.md (#296).
# "Unchanged from 3c0a5322" means the expectation was taken from running that
# commit; those tests use no new accessor and pass there.

sel_quantities <- c("selectivity_length", "selectivity_age")
parametric <- c("logistic", "double_normal", "double_richards")
sel_offered <- c(parametric, "fixed", "none")
splines <- c("cubic_spline", "cubic_spline_monotone")
all_quantities <- c(
  "selectivity_length", "selectivity_age", "catchability", "growth", "growth_variability",
  "natural_mortality", "maturity", "fecundity", "weight", "spawning_potential", "sex_ratio",
  "length_weight", "stock_recruit", "survival", "movement", "recruitment_distribution",
  "ageing_error", "retention", "discard_mortality")
reserved_quantities <- c("recruitment_distribution", "ageing_error", "retention",
                         "discard_mortality")
vector_quantities <- c("natural_mortality", "maturity", "fecundity", "weight",
                       "spawning_potential", "sex_ratio")
slot_names <- list(
  logistic = c("l50", "l95_minus_l50", "unused_3", "unused_4", "unused_5", "unused_6"),
  double_normal = c("peak", "plateau_fraction", "ascending_width", "descending_width",
                    "start", "end"),
  double_richards = c("ascending_l50", "ascending_l95_minus_l50", "ascending_shape",
                      "descending_offset", "descending_l05_minus_l50", "descending_shape"))
slot_kinds <- list(
  logistic = c("loc", "width", rep("unused", 4)),
  double_normal = c("loc", "prob", "dnwidth", "dnwidth", "prob", "prob"),
  double_richards = c("loc", "width", "shape", "width", "width", "shape"))
slot_estimated <- list(
  logistic = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
  double_normal = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
  double_richards = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))

# Accessors ---------------------------------------------------------------------------

test_that("[design 2] .opal_form() returns the entry or NULL", {
  entry <- .opal_form("selectivity_length", "logistic")
  expect_type(entry, "list")
  expect_identical(entry$parameters, "selectivity")
  expect_null(.opal_form("selectivity_length", "no_such_form"))
  expect_null(.opal_form("no_such_quantity", "logistic"))
})

test_that("[design 2, CONFIG 7.2] .opal_form_quantities() lists them in registry order", {
  expect_identical(.opal_form_quantities(), all_quantities)
  expect_identical(.opal_form_quantities(reserved = TRUE), all_quantities)
  expect_identical(.opal_form_quantities(reserved = FALSE),
                   setdiff(all_quantities, reserved_quantities))
})

test_that("[design 2, CONFIG 7.2] .opal_form_names() lists every form, or the offered ones", {
  for (q in sel_quantities) {
    expect_setequal(.opal_form_names(q), c(sel_offered, splines))
    expect_identical(.opal_form_names(q, reserved = FALSE), sel_offered)
  }
  expected <- list(
    catchability = c("estimated", "analytic"),
    growth = c("von_bertalanffy", "richards", "cessation"),
    growth_variability = c("cv", "sd"), length_weight = "power",
    stock_recruit = "beverton_holt", survival = "none")
  for (q in names(expected)) {
    expect_identical(.opal_form_names(q), expected[[q]])
    expect_identical(.opal_form_names(q, reserved = FALSE), expected[[q]])
  }
  for (q in vector_quantities) expect_identical(.opal_form_names(q), "vector")
  expect_identical(.opal_form_names("movement"), c("matrix", "matrix_at_age"))
  expect_identical(.opal_form_names("movement", reserved = FALSE), "matrix")
  expect_identical(.opal_form_names("recruitment_distribution"), "shares")
  expect_identical(.opal_form_names("ageing_error"), "normal")
  expect_identical(.opal_form_names("retention"), c("none", "logistic"))
  expect_identical(.opal_form_names("discard_mortality"), "vector")
  for (q in reserved_quantities) expect_length(.opal_form_names(q, reserved = FALSE), 0L)
  expect_null(.opal_form_names("no_such_quantity"))
})

test_that("[design 1-2, CONFIG 5.6] .opal_form_target() names what a version_map target is", {
  fleet <- c(sel_quantities, "ageing_error", "retention", "discard_mortality")
  pool <- c("stock_recruit", "recruitment_distribution")
  for (q in fleet) expect_identical(.opal_form_target(q), "fleet")
  for (q in pool) expect_identical(.opal_form_target(q), "pool")
  expect_identical(.opal_form_target("catchability"), "index")
  for (q in setdiff(all_quantities, c(fleet, pool, "catchability"))) {
    expect_identical(.opal_form_target(q), NA_character_)
  }
  expect_null(.opal_form_target("no_such_quantity"))
})

test_that("[design 2, CONFIG 5.12a] .opal_form_slots() returns the slot table or NULL", {
  for (q in sel_quantities) {
    for (form in parametric) {
      tab <- .opal_form_slots(q, form)
      expect_s3_class(tab, "data.frame")
      expect_identical(names(tab),
                       c("slot", "kind", "age", "init", "estimate", "lower", "upper"))
      expect_identical(tab$slot, slot_names[[form]])
      expect_identical(tab$kind, slot_kinds[[form]])
    }
    for (form in c("fixed", "none", splines)) expect_null(.opal_form_slots(q, form))
  }
  expect_null(.opal_form_slots("growth", "richards"))
  expect_null(.opal_form_slots("growth", "no_such_form"))
  expect_null(.opal_form_slots("no_such_quantity", "logistic"))
})

test_that("[CONFIG 5.12a] slot display names of age selectivity", {
  # A50 and A95 minus A50 are the specification's; the others unchanged from 3c0a5322.
  expect_identical(.opal_form_slots("selectivity_age", "logistic")$age[1:2],
                   c("A50", "A95_minus_A50"))
  expect_identical(.opal_form_slots("selectivity_age", "double_normal")$age,
                   slot_names$double_normal)
  expect_identical(
    .opal_form_slots("selectivity_age", "double_richards")$age,
    c("ascending_a50", "ascending_a95_minus_a50", "ascending_shape", "descending_offset",
      "descending_a05_minus_a50", "descending_shape"))
})

test_that("[CONFIG 5.12, 5.12a] starts, estimated slots and engine bounds of the slots", {
  for (q in sel_quantities) {
    for (form in parametric) {
      tab <- .opal_form_slots(q, form)
      dn <- form == "double_normal"
      expect_equal(tab$estimate, slot_estimated[[form]])
      expect_equal(tab$init, if (dn) c(0, 0, 0, 0, -9, -9) else rep(0, 6))
      expect_equal(tab$lower, if (dn) c(-7, -7, -7, -7, -10, -10) else rep(-7, 6))
      expect_equal(tab$upper, rep(7, 6))
    }
  }
})

test_that("[design 2] .opal_form_count() for named slots, numbers and grids", {
  cfg <- spec297_config()
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 6L)
  expect_identical(.opal_form_count(cfg, "catchability", "cpue"), 1L)
  expect_null(.opal_form_count(cfg, "growth", "base"))
  expect_null(.opal_form_count(cfg, "natural_mortality", "base"))
  fixed <- spec297_quiet(form(cfg, "selectivity_length", "ll", "fixed"))
  expect_identical(.opal_form_count(fixed, "selectivity_length", "ll"), 10L)
  fixed <- spec297_quiet(form(cfg, "selectivity_age", "ll", "fixed"))
  expect_identical(.opal_form_count(fixed, "selectivity_age", "ll"), 15L)
  bare <- spec297_config(compositions = FALSE, biology_inputs = FALSE, grid = FALSE)
  for (q in sel_quantities) {
    fixed <- spec297_quiet(form(bare, q, "ll", "fixed"))
    expect_null(.opal_form_count(fixed, q, "ll"))
  }
})

test_that("[design 2, CONFIG 5.9] .opal_form_count() of a spline counts its knot rows", {
  cfg <- spec297_config()
  v <- cfg$versions
  cfg$versions$form[v$quantity == "selectivity_length" & v$version == "ll"] <- "cubic_spline"
  cfg$parameters <- cfg$parameters[-spec297_which(cfg, "selectivity"), ]
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 0L)
  row <- cfg$parameters[rep(1L, 4L), ]
  row$quantity <- "selectivity_length"
  row$parameter <- "selectivity_spline_knot"
  row$version <- "ll"
  row$index <- 1:4
  cfg$parameters <- rbind(cfg$parameters, row)
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 4L)
})

test_that("[design 2, CONFIG 9.4] .opal_form_required() is parameters less optional ones", {
  expect_setequal(.opal_form_required("growth", "von_bertalanffy"),
                  c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                    "growth_ref_age_2"))
  expect_setequal(.opal_form_required("growth", "richards"),
                  c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                    "growth_ref_age_2", "growth_richards_b"))
  expect_setequal(.opal_form_required("growth", "cessation"),
                  c("growth_ref_age_1", "growth_ref_age_2", "growth_L0", "growth_rmax",
                    "growth_k_cessation", "growth_t50"))
  expect_setequal(.opal_form_required("growth_variability", "cv"),
                  c("growth_cv_1", "growth_cv_2"))
  expect_setequal(.opal_form_required("growth_variability", "sd"),
                  c("growth_sd_1", "growth_sd_2"))
  expect_setequal(.opal_form_required("stock_recruit", "beverton_holt"),
                  c("B0", "steepness", "sigma_r"))
  expect_setequal(.opal_form_required("length_weight", "power"),
                  c("length_weight_a", "length_weight_b"))
  for (q in vector_quantities) expect_identical(.opal_form_required(q, "vector"), q)
  for (form in splines) {
    # the parameter plus the counting option
    expect_setequal(.opal_form_required("selectivity_length", form),
                    c("selectivity_spline_value", "selectivity_spline_knot"))
  }
  expect_length(.opal_form_required("growth", "no_such_form"), 0L)
  expect_length(.opal_form_required("no_such_quantity", "vector"), 0L)
})

test_that("[design 2-3, CONFIG 5.9, 5.12] .opal_form_parameter() for registry-only names", {
  fields <- c("parameter", "quantity", "engine", "source", "transform", "scale",
              "engine_lower", "engine_upper", "reserved", "id", "stage", "title")
  spline <- c("selectivity_spline_value", "selectivity_spline_knot",
              "selectivity_spline_gradient_low", "selectivity_spline_gradient_high",
              "selectivity_zero_below", "selectivity_zero_above", "selectivity_constant_above")
  expected <- c(
    lapply(stats::setNames(nm = spline), function(p) {
      list(q = sel_quantities, tr = "none", id = "stage_selectivity_form", stage = "5",
           title = "selectivity")
    }),
    list(
      recruitment_share = list(q = "recruitment_distribution", tr = "logit", id = "stage_area",
                               stage = "11b", title = "areas"),
      ageing_error_bias = list(q = "ageing_error", tr = "none", id = "stage_age_data",
                               stage = "not scheduled", title = "age data"),
      ageing_error_sd = list(q = "ageing_error", tr = "log", id = "stage_age_data",
                             stage = "not scheduled", title = "age data"),
      retention = list(q = "retention", tr = "none", id = "stage_retention",
                       stage = "not scheduled", title = "retention and discards"),
      retention_asymptote = list(q = "retention", tr = "none", id = "stage_retention",
                                 stage = "not scheduled", title = "retention and discards"),
      discard_mortality = list(q = "discard_mortality", tr = "none", id = "stage_retention",
                               stage = "not scheduled", title = "retention and discards")))
  for (p in names(expected)) {
    got <- .opal_form_parameter(p)
    want <- expected[[p]]
    expect_identical(names(got), fields, info = p)
    expect_identical(got$parameter, p)
    expect_setequal(got$quantity, want$q)
    expect_identical(got$engine, NA_character_)
    expect_identical(got$source, "parameter")
    expect_identical(got$transform, want$tr, info = p)
    expect_identical(got$scale, "none")
    expect_identical(c(got$engine_lower, got$engine_upper), c(-Inf, Inf))
    expect_true(got$reserved, info = p)
    expect_identical(c(got$id, got$stage, got$title), c(want$id, want$stage, want$title),
                     info = p)
  }
  # names the parameter registry holds, the four that belong to no form, unknown
  for (p in c("selectivity", "growth_L1", "catchability", "maturity", "selectivity_scale",
              "catch_sd", "initial_catch", "initial_recruitment_offset", "no_such")) {
    expect_null(.opal_form_parameter(p), info = p)
  }
})

test_that("[design 2, CONFIG 7.1] .opal_form_codes() gives the 0.2.0 codes", {
  for (q in sel_quantities) {
    codes <- .opal_form_codes(q)
    expect_identical(names(codes), parametric)
    expect_equal(unname(codes), 1:3)
  }
  growth <- .opal_form_codes("growth")
  expect_identical(growth[["von_bertalanffy"]], "vonB")
  expect_identical(growth[["richards"]], "richards")
  expect_identical(growth[["cessation"]], "cessation")
  expect_length(.opal_form_codes("maturity"), 0L)
  expect_length(.opal_form_codes("no_such_quantity"), 0L)
})

test_that("[design 1-2] .opal_form_function() gives the named function or NULL", {
  for (q in sel_quantities) {
    expect_identical(.opal_form_function(q, "logistic", "engine"), sel_logistic)
    expect_identical(.opal_form_function(q, "double_normal", "engine"), sel_double_normal)
    expect_identical(.opal_form_function(q, "double_richards", "engine"), sel_double_richards)
    expect_null(.opal_form_function(q, "fixed", "engine"))
    expect_null(.opal_form_function(q, "none", "start"))
  }
  expect_identical(.opal_form_function("growth", "von_bertalanffy", "engine"), .growth_vb)
  expect_identical(.opal_form_function("growth", "richards", "engine"), .growth_richards)
  expect_identical(.opal_form_function("growth", "cessation", "engine"), .growth_cessation)
  expect_null(.opal_form_function("maturity", "vector", "engine"))
  expect_null(.opal_form_function("growth", "no_such_form", "engine"))
  expect_null(.opal_form_function("no_such_quantity", "logistic", "check"))
})

test_that("[design 2, CONFIG 5.9] start(g) gives 0.2.0's engine slot starts", {
  g <- list(x = spec297_mids, mu = spec297_mu, sd = spec297_s, step = 10, left = 40,
            peak = 60, right = 80)
  g$slots <- .opal_form_slots("selectivity_length", "logistic")
  start <- .opal_form_function("selectivity_length", "logistic", "start")
  expect_equal(start(g), c((40 - g$mu) / g$sd, log(20 / g$sd), 0, 0, 0, 0))
  g$slots <- .opal_form_slots("selectivity_length", "double_richards")
  start <- .opal_form_function("selectivity_length", "double_richards", "start")
  expect_equal(start(g), c((40 - g$mu) / g$sd, log(20 / g$sd), 0, log(40 / g$sd),
                           log(20 / g$sd), 0))
})

# Facts of the registry ----------------------------------------------------------------

test_that("[CONFIG 9.5, 5.12a] stages, titles and ids of the forms this engine does not run", {
  later <- list(
    list("catchability", "analytic", "8", "catchability", "stage_catchability_form"),
    list("survival", "none", "not scheduled", "survival process error", "stage_survival_error"),
    list("movement", "matrix", "11b", "areas", "stage_area"),
    list("movement", "matrix_at_age", "11b", "areas", "stage_area"),
    list("recruitment_distribution", "shares", "11b", "areas", "stage_area"),
    list("ageing_error", "normal", "not scheduled", "age data", "stage_age_data"),
    list("retention", "logistic", "not scheduled", "retention and discards",
         "stage_retention"),
    list("discard_mortality", "vector", "not scheduled", "retention and discards",
         "stage_retention"))
  for (q in sel_quantities) {
    for (form in c("fixed", splines)) {
      later <- c(later, list(list(q, form, "5", "selectivity", "stage_selectivity_form")))
    }
  }
  for (x in later) {
    entry <- .opal_form(x[[1]], x[[2]])
    expect_identical(c(entry$stage, entry$title, entry$id), c(x[[3]], x[[4]], x[[5]]),
                     info = paste(x[[1]], x[[2]]))
  }
  now <- c(as.vector(outer(sel_quantities, c(parametric, "none"), paste)),
           "catchability estimated", "growth von_bertalanffy", "growth richards",
           "growth cessation", "growth_variability cv", "growth_variability sd",
           paste(vector_quantities, "vector"), "length_weight power",
           "stock_recruit beverton_holt")
  for (x in strsplit(now, " ")) {
    expect_identical(.opal_form(x[1], x[2])$stage, "1a", info = paste(x, collapse = " "))
  }
})

test_that("[CONFIG 7.2] the reserved flag marks content form() does not offer", {
  for (q in all_quantities) {
    offered <- .opal_form_names(q, reserved = FALSE)
    for (form in .opal_form_names(q)) {
      expect_identical(isTRUE(.opal_form(q, form)$reserved), !(form %in% offered),
                       info = paste(q, form))
    }
  }
})

test_that("[CONFIG 5.9] spline forms: option rows, and the knots set the count", {
  options <- c("selectivity_spline_knot", "selectivity_spline_gradient_low",
               "selectivity_spline_gradient_high", "selectivity_zero_below",
               "selectivity_zero_above", "selectivity_constant_above")
  for (q in sel_quantities) {
    for (form in splines) {
      entry <- .opal_form(q, form)
      expect_identical(entry$parameters, "selectivity_spline_value")
      expect_setequal(names(entry$options), options)
      expect_identical(entry$count, "selectivity_spline_knot")
      # no default knots
      expect_length(entry$options$selectivity_spline_knot, 0L)
    }
  }
})

test_that("[design 1, CONFIG 5.12] parameters, own parameters and default estimates", {
  cessation <- c("growth_L0", "growth_rmax", "growth_k_cessation", "growth_t50")
  entry <- .opal_form("growth", "cessation")
  expect_setequal(entry$own, cessation)
  expect_setequal(entry$estimate, cessation)
  expect_true(all(cessation %in% entry$parameters))
  expect_identical(.opal_form("growth", "richards")$own, "growth_richards_b")
  expect_setequal(.opal_form("growth_variability", "sd")$own, c("growth_sd_1", "growth_sd_2"))
  expect_length(.opal_form("growth", "von_bertalanffy")$own, 0L)
  expect_length(.opal_form("growth_variability", "cv")$own, 0L)
  expect_identical(.opal_form("catchability", "estimated")$parameters, "catchability")
  expect_identical(.opal_form("catchability", "estimated")$estimate, "catchability")
  expect_length(.opal_form("catchability", "analytic")$parameters, 0L)
  for (q in sel_quantities) {
    expect_identical(.opal_form(q, "fixed")$parameters,
                     if (q == "selectivity_age") "selectivity_at_age" else
                       "selectivity_at_length")
    expect_identical(.opal_form(q, "fixed")$count,
                     if (q == "selectivity_age") "age" else "length")
    expect_length(.opal_form(q, "none")$parameters, 0L)
  }
})

test_that("[design 1, DESIGN invariant 3] the registry is plain data: functions by name", {
  bad <- character()
  walk <- function(x, path) {
    if (is.function(x) || is.language(x) || is.environment(x)) {
      bad <<- c(bad, path)
    } else if (is.list(x)) {
      for (i in seq_along(x)) walk(x[[i]], paste0(path, "/", names(x)[i]))
    }
  }
  walk(get(".opal_forms", asNamespace("opal")), "")
  expect_identical(bad, character())
})

test_that("[design 1, 5] every parameter is known and every named function exists", {
  ns <- asNamespace("opal")
  for (q in all_quantities) {
    for (form in .opal_form_names(q)) {
      entry <- .opal_form(q, form)
      for (p in c(entry$parameters, names(entry$options))) {
        known <- !is.null(.opal_parameter_spec_row(p)) || !is.null(.opal_form_parameter(p))
        expect_true(known, info = paste(q, form, p))
      }
      for (field in c("start", "check", "derived", "engine")) {
        if (!is.null(entry[[field]])) {
          expect_true(exists(entry[[field]], envir = ns, mode = "function"),
                      info = paste(q, form, field))
        }
      }
    }
  }
})

test_that("[design 3, issue acceptance] no list of forms outside the registry", {
  ns <- asNamespace("opal")
  for (name in c(".opal_quantities", ".opal_selectivity_slots", ".opal_form_targets",
                 ".opal_reserved_quantities", ".opal_versioned_quantities",
                 ".opal_selectivity_forms", ".opal_form_parameters")) {
    held <- exists(name, envir = ns, inherits = FALSE) && !is.function(get(name, ns))
    expect_false(held, info = name)
  }
  growth <- c("von_bertalanffy", "vonB", "richards", "cessation")
  many <- function(x) sum(parametric %in% x) >= 2L || sum(growth %in% x) >= 2L
  # design 5: allowed places
  allowed <- c(".opal_forms", ".opal_option_codes", "sel_length", "get_growth",
               ".is_growth_model", ".is_growth_sd_model", ".validate_growth_options",
               ".validate_growth_values", ".opal_growth_curve",
               # design 3: the adapter's form maps, built from `code`
               ".opal_legacy_sel_forms", ".opal_legacy_growth_forms")
  found <- character()
  walk <- function(x) {
    if (is.call(x)) {
      head <- if (is.symbol(x[[1]])) as.character(x[[1]]) else ""
      if (head %in% c("c", "list") &&
          many(c(names(x), unlist(Filter(is.character, as.list(x)[-1]))))) return(TRUE)
      if (head == "switch" && many(names(x))) return(TRUE)
    }
    if (is.call(x) || is.pairlist(x)) {
      for (i in seq_along(x)) {
        if (!identical(x[[i]], quote(expr = )) && walk(x[[i]])) return(TRUE)
      }
    }
    FALSE
  }
  for (name in setdiff(ls(ns, all.names = TRUE), allowed)) {
    obj <- get(name, ns)
    if (is.function(obj)) {
      if (walk(body(obj))) found <- c(found, name)
    } else if (is.list(obj) || is.character(obj)) {
      strings <- c(names(obj), rapply(as.list(obj), identity, classes = "character", how = "unlist"))
      if (many(strings)) found <- c(found, name)
    }
  }
  expect_identical(found, character())
})

# Behaviour that must not change ------------------------------------------------------

test_that("[CONFIG 5.12a] form() tables of the parametric forms, started from the data", {
  # Unchanged from 3c0a5322 (values); names, units and priors are 5.12a's.
  cfg <- spec297_config()
  s <- spec297_s
  natural <- list(
    logistic = c(705 / 19, 340 / 19, 0, 0, 0, 0),
    double_normal = c(55, stats::plogis(-4), 340 / 19, 10, stats::plogis(-9),
                      stats::plogis(-9)),
    double_richards = c(705 / 19, 340 / 19, 1, 32.4947368421053, 14.6, 1))
  prior <- c(loc = "normal", width = "lognormal", dnwidth = "lognormal", shape = "lognormal",
             prob = "logitnormal", unused = "normal")
  transform <- c(loc = "none", width = "log", dnwidth = "log", shape = "log", prob = "logit",
                 unused = "none")
  spread <- c(loc = 2 * s, width = 2, dnwidth = 1, shape = 2, prob = 2, unused = 2)
  for (name in parametric) {
    got <- spec297_rows(spec297_quiet(form(cfg, "selectivity_length", "ll", name)))
    kind <- slot_kinds[[name]]
    dn <- name == "double_normal"
    expect_identical(got$parameter, rep("selectivity", 6), info = name)
    expect_identical(got$index, 1:6)
    expect_equal(got$init, natural[[name]], tolerance = 1e-12, info = name)
    expect_equal(got$lower, spec297_natural(if (dn) c(-7, -7, -7, -7, -10, -10) else
      rep(-7, 6), kind), tolerance = 1e-12, info = name)
    expect_equal(got$upper, spec297_natural(rep(7, 6), kind), tolerance = 1e-12, info = name)
    expect_identical(got$estimate, slot_estimated[[name]])
    expect_identical(got$transform, unname(transform[kind]))
    expect_identical(got$prior, unname(prior[kind]))
    expect_equal(got$prior_par1, got$init, tolerance = 1e-12)
    expect_equal(got$prior_par2, unname(spread[kind]), tolerance = 1e-12)
    expect_identical(got$origin, rep("user", 6))
  }
})

test_that("[CONFIG 5.12a] form() defaults without compositions: grid mean and SD", {
  cfg <- spec297_config(compositions = FALSE)
  for (name in parametric) {
    got <- spec297_rows(spec297_quiet(form(cfg, "selectivity_length", "ll", name)))
    init <- if (name == "double_normal") c(0, 0, 0, 0, -9, -9) else rep(0, 6)
    expect_equal(got$init, spec297_natural(init, slot_kinds[[name]]), tolerance = 1e-12,
                 info = name)
  }
})

test_that("[CONFIG 5.12a] form() of age selectivity, and the length component it switches off", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_age", "ll", "logistic"))
  got <- spec297_rows(cfg, quantity = "selectivity_age")
  expect_equal(got$init[1:2], c(2.340492, 1.652762), tolerance = 1e-6)
  expect_equal(got$prior_par2[1], 2 * stats::sd(1:15), tolerance = 1e-12)
  expect_equal(got$lower[1:2], c(8 - 7 * stats::sd(1:15), stats::sd(1:15) * exp(-7)),
               tolerance = 1e-12)
  expect_identical(nrow(spec297_rows(cfg)), 0L)
  v <- cfg$versions
  expect_identical(v$form[v$quantity == "selectivity_length" & v$version == "ll"], "none")
})

test_that("[CONFIG 7.2] form() tables of fixed and none", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  for (q in sel_quantities) {
    got <- spec297_rows(spec297_quiet(form(cfg, q, "ll", "fixed")), quantity = q)
    n <- if (q == "selectivity_age") 15L else 10L
    expect_identical(got$parameter, rep(if (q == "selectivity_age") "selectivity_at_age" else
      "selectivity_at_length", n))
    expect_identical(got$index, seq_len(n))
    expect_equal(got$init, rep(1, n))
    expect_false(any(got$estimate))
    expect_identical(got$prior, rep("none", n))
  }
  got <- spec297_quiet(form(cfg, "selectivity_length", "ll", "none"))
  expect_identical(nrow(spec297_rows(got)), 0L)
})

test_that("[CONFIG 9.2, 9.3] form() messages when a setting is missing", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config(compositions = FALSE, biology_inputs = FALSE, grid = FALSE)
  fixed <- function(q, parameter, element, setting) sprintf(
    "form(): %s version 'll' (form \"fixed\") needs '%s (one per %s; the setting %s is not set)'; add it as rows of `parameters` (or give the biological inputs with opal_config(biology = biology(...))).",
    q, parameter, element, setting)
  expect_identical(
    spec297_text(form(cfg, "selectivity_age", "ll", "fixed"), "verb_form_values"),
    fixed("selectivity_age", "selectivity_at_age", "age class", "n_age"))
  expect_identical(
    spec297_text(form(cfg, "selectivity_length", "ll", "fixed"), "verb_form_values"),
    fixed("selectivity_length", "selectivity_at_length", "model length bin",
          "length_bin_count"))
  for (name in parametric) {
    expect_identical(
      spec297_text(form(cfg, "selectivity_age", "ll", name), "verb_form_values"),
      "form(): selectivity version 'll' needs the age classes to convert natural units; give them with biology(n_age = ).")
    expect_identical(
      spec297_text(form(cfg, "selectivity_length", "ll", name), "verb_form_values"),
      "form(): selectivity version 'll' needs the length bins to convert natural units; give them with opal_config(length_bins = ).")
  }
})

test_that("[CONFIG 9.3] form() errors for unknown, reserved and coded forms", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  offered <- "\"logistic\", \"double_normal\", \"double_richards\", \"fixed\" or \"none\""
  for (bad in list("cubic_spline", "cubic_spline_monotone", "foo", 1)) {
    expect_identical(
      spec297_text(form(cfg, "selectivity_length", "ll", bad), "verb_option"),
      sprintf("form(): '%s' is not a form of selectivity_length; use %s.", bad, offered))
  }
  expect_identical(
    spec297_text(form(cfg, "movement", form = "matrix_at_age"), "verb_option"),
    "form(): 'matrix_at_age' is not a form of movement; use \"matrix\".")
  expect_length(spec297_text(form(cfg, "recruitment_distribution", form = "shares"),
                             "verb_unknown_quantity"), 1L)
  expect_identical(
    spec297_text(form(cfg, "selectivity_length", "ll", "logistic", basis = "age"),
                 "verb_value"),
    "form(): `basis` must be NULL except for vector forms.")
  expect_identical(
    spec297_text(form(cfg, "growth", "ll", "richards"), "verb_value"),
    "form(): `target` must be NULL for growth, a population quantity.")
})

test_that("[CONFIG 5.12a, 9.3] slot names a form does not have", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  for (verb in c("parameter_values", "priors")) {
    call <- if (verb == "priors") {
      quote(priors(cfg, "selectivity", version = "ll", slot = "peak", prior = "normal",
                   par1 = 1, par2 = 1))
    } else {
      quote(parameter_values(cfg, "selectivity", version = "ll", slot = "peak", init = 1))
    }
    expect_identical(
      spec297_text(eval(call), "verb_value"),
      sprintf("%s(): 'peak' is not a slot of form \"logistic\" (version 'll'); slots: %s.",
              verb, paste(slot_names$logistic, collapse = ", ")))
  }
  expect_identical(
    spec297_text(parameter_values(cfg, "growth_k", slot = "l50", init = 1), "verb_value"),
    "parameter_values(): `slot` must be used with parameter \"selectivity\" only ('growth_k' has no named slots; use `index`).")
})

test_that("[CONFIG 7.2] form() of growth, growth variability and catchability", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  shared <- c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1", "growth_ref_age_2")
  cessation <- c("growth_L0", "growth_rmax", "growth_k_cessation", "growth_t50")
  growth <- function(cfg) spec297_rows(cfg, "base", "growth")
  r <- growth(spec297_quiet(form(cfg, "growth", form = "richards")))
  expect_identical(r$parameter, c(shared, "growth_richards_b"))
  expect_equal(r$init[6], 1)
  expect_false(any(r$estimate))
  cess <- spec297_quiet(form(cfg, "growth", form = "cessation"))
  g <- growth(cess)
  expect_identical(g$parameter, c(shared, cessation))
  expect_identical(g$estimate, rep(c(FALSE, TRUE), c(5, 4)))
  expect_equal(g$init[6:9], c(1.7692186, 34.5243055, 0.2521901, 0.0844279), tolerance = 1e-5)
  expect_identical(growth(spec297_quiet(form(cess, "growth", form = "von_bertalanffy")))$parameter,
                   shared)
  sd <- spec297_quiet(form(cfg, "growth_variability", form = "sd"))
  v <- spec297_rows(sd, "base", "growth_variability")
  expect_identical(v$parameter, c("growth_cv_1", "growth_cv_2", "growth_sd_1", "growth_sd_2"))
  expect_equal(v$init, c(0.1, 0.1, 1.812692, 9.502129), tolerance = 1e-6)
  back <- spec297_quiet(form(sd, "growth_variability", form = "cv"))
  expect_identical(spec297_rows(back, "base", "growth_variability")$parameter,
                   c("growth_cv_1", "growth_cv_2"))
  none <- spec297_quiet(form(cfg, "catchability", form = "analytic"))
  expect_identical(nrow(spec297_rows(none, "cpue", "catchability")), 0L)
  q <- spec297_rows(spec297_quiet(form(none, "catchability", form = "estimated")), "cpue",
                    "catchability")
  scale <- exp(mean(log(c(1.2, 1, 0.8))))
  expect_equal(c(q$init, q$lower, q$upper), scale * c(1, 0.001, 10))
  expect_true(q$estimate)
})

test_that("[design 4, CONFIG 6.1] defaults of a version without rows", {
  # Unchanged from 3c0a5322: opal_config()'s rule for such a version.
  cfg <- spec297_config()
  for (name in parametric) {
    set <- spec297_quiet(form(cfg, "selectivity_length", "ll", name))
    bare <- set
    bare$parameters <- bare$parameters[-spec297_which(bare, "selectivity"), ]
    got <- spec297_rows(spec297_quiet(.opal_config_selectivity(bare))$cfg)
    want <- spec297_rows(set)
    for (column in c("parameter", "index", "init", "lower", "upper", "estimate", "transform")) {
      expect_equal(got[[column]], want[[column]], info = paste(name, column))
    }
    expect_identical(got$origin, rep("data", 6))
  }
})

test_that("[CONFIG 9.4] setup: missing and extra selectivity rows", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "double_normal"))
  rows <- spec297_which(cfg, "selectivity")
  text <- function(cfg) spec297_text(opal_setup(cfg), "setup_parameter_value")
  m <- cfg
  m$parameters <- m$parameters[-rows[3], ]
  expect_identical(text(m), "Parameter 'selectivity' (version 'll') has 5 rows but needs one per slot of form \"double_normal\" (6); element 3 is missing.")
  m$parameters <- cfg$parameters[-rows[3:6], ]
  expect_identical(text(m), "Parameter 'selectivity' (version 'll') has 2 rows but needs one per slot of form \"double_normal\" (6); elements 3, 4, 5 and 6 are missing.")
  m$parameters <- cfg$parameters[-rows, ]
  expect_identical(text(m), "Parameter 'selectivity' (version 'll', form \"double_normal\") has no rows; form \"double_normal\" needs 6 (form() writes them).")
  extra <- cfg$parameters[rows[1], ]
  extra$index <- 7L
  m$parameters <- rbind(cfg$parameters, extra)
  expect_identical(text(m), "Parameter 'selectivity' (version 'll', element 7) is outside 1-6 (slots of form \"double_normal\"); rebuild the rows for the current settings (opal_config(), or the verb that wrote them).")
})

test_that("[CONFIG 9.4] setup: required parameters and single values", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  text <- function(cfg) spec297_text(opal_setup(cfg), "setup_parameter_value")
  cases <- list(
    list(cfg, "growth_k", "growth form \"von_bertalanffy\""),
    list(spec297_quiet(form(cfg, "growth", form = "richards")), "growth_richards_b",
         "growth form \"richards\""),
    list(spec297_quiet(form(cfg, "growth", form = "cessation")), "growth_t50",
         "growth form \"cessation\""),
    list(spec297_quiet(form(cfg, "growth_variability", form = "sd")), "growth_sd_2",
         "growth_variability form \"sd\""))
  for (x in cases) {
    m <- x[[1]]
    m$parameters <- m$parameters[m$parameters$parameter != x[[2]], ]
    expect_identical(text(m), sprintf(
      "Parameter '%s' (version 'base') has no rows; %s needs it (biology() and form() write it).",
      x[[2]], x[[3]]))
  }
  m <- cfg
  m$parameters <- m$parameters[m$parameters$parameter != "catchability", ]
  expect_identical(text(m), "Parameter 'catchability' (version 'cpue', form \"estimated\") has no rows; form \"estimated\" needs 1 (form() writes them).")
  extra <- cfg$parameters[cfg$parameters$parameter == "growth_L1", ]
  extra$index <- 2L
  m <- cfg
  m$parameters <- rbind(m$parameters, extra)
  expect_identical(text(m), "Parameter 'growth_L1' (version 'base', element 2) is outside 1-1 (a single value); rebuild the rows for the current settings (opal_config(), or the verb that wrote them).")
})

test_that("[design 3, CONFIG 9.4] setup: equal reference ages, von Bertalanffy and Richards only", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  for (name in c("von_bertalanffy", "richards", "cessation")) {
    m <- spec297_quiet(form(cfg, "growth", form = name))
    m$parameters$init[m$parameters$parameter == "growth_ref_age_2"] <- 1
    got <- spec297_text(opal_setup(m), "setup_parameter_value")
    hit <- grepl("has the same reference age twice", got)
    expect_identical(any(hit), name != "cessation", info = name)
  }
})

test_that("[CONFIG 9.5] setup: forms this engine does not run", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  later <- function(what, stage) sprintf(
    "%s is not available on this engine until stage %s; the configuration is kept and will run then.",
    what, stage)
  fixed <- spec297_quiet(form(cfg, "selectivity_length", "ll", "fixed"))
  expect_identical(
    spec297_text(opal_setup(fixed), "stage_selectivity_form"),
    later("The selectivity_length form \"fixed\" (version 'll')", "5 (selectivity)"))
  analytic <- spec297_quiet(form(cfg, "catchability", form = "analytic"))
  expect_identical(
    spec297_text(opal_setup(analytic), "stage_catchability_form"),
    later("The catchability form \"analytic\" (version 'cpue')", "8 (catchability)"))
  spline <- cfg
  v <- spline$versions
  spline$versions$form[v$quantity == "selectivity_length" & v$version == "ll"] <- splines[1]
  expect_identical(
    spec297_text(opal_setup(spline), "stage_selectivity_form"),
    later("The selectivity_length form \"cubic_spline\" (version 'll')", "5 (selectivity)"))
  knot <- cfg$parameters[spec297_which(cfg, "selectivity")[1], ]
  knot$parameter <- "selectivity_spline_knot"
  knot$transform <- "none"
  knot$estimate <- FALSE
  knot$prior <- "none"
  knot$prior_par1 <- knot$prior_par2 <- NA_real_
  m <- cfg
  m$parameters <- rbind(m$parameters, knot)
  expect_identical(
    spec297_text(opal_setup(m), "stage_selectivity_form"),
    later("The parameter 'selectivity_spline_knot'", "5 (selectivity)"))
})

test_that("[CONFIG 9.4] setup: an integer code lists the registry's forms", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  cfg$versions$form[1] <- "1"
  expect_identical(
    spec297_text(opal_setup(cfg), "setup_integer_code"),
    "`versions`$form takes a name (\"logistic\", \"double_normal\", \"double_richards\", \"fixed\", \"cubic_spline\", \"cubic_spline_monotone\" or \"none\"), not the integer code 1.")
})

test_that("[CONFIG 5.12a] setup messages on implausible widths, in order", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_config()
  id <- "setup_selectivity_implausible_width"
  tail <- " Check the value, or set bounds on it."
  wide <- function(slot) paste0(
    slot, " of 'll' is 500 cm: the width exceeds the grid span, 90 cm; the curve is nearly flat over the grid.",
    tail)
  dn <- spec297_quiet(form(cfg, "selectivity_length", "ll", "double_normal"))
  dn$parameters$init[spec297_which(dn, "selectivity")] <- c(50, 0.5, 500, 500, 1e-3, 1e-3)
  expect_identical(spec297_text(opal_setup(dn), id),
                   c(wide("ascending_width"), wide("descending_width")))
  m <- cfg
  m$parameters$init[spec297_which(m, "selectivity")[1:2]] <- c(90, 60)
  expect_identical(spec297_text(opal_setup(m), id), paste0(
    "l95_minus_l50 of 'll' is 60 cm: L95 of 150 cm lies above the largest grid value, 105 cm; the curve never reaches 95% within the grid.",
    tail))
  dr <- spec297_quiet(form(cfg, "selectivity_length", "ll", "double_richards"))
  dr$parameters$init[spec297_which(dr, "selectivity")] <- c(90, 60, 1, 200, 100, 1)
  got <- spec297_text(opal_setup(dr), id)
  expect_identical(sub(" of 'll'.*", "", got),
                   c("ascending_l95_minus_l50", "descending_l05_minus_l50", "descending_offset"))
  expect_match(got[3], "the curve is still rising over the grid", fixed = TRUE)
})

test_that("[CONFIG 5.12a] summary() of the parametric forms", {
  # Unchanged from 3c0a5322.
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "double_normal"))
  got <- summary(cfg)$selectivity
  expect_identical(got$derived, c("peak2 65.7 cm", "L95 35 cm"))
  expect_identical(got$slots[2], "l50 21 cm* [normal 21 +- 60.55 cm], l95_minus_l50 14 cm* [lognormal 14 x/ 7.389]")
  age <- spec297_quiet(form(spec297_config(), "selectivity_age", "ll", "logistic"))
  got <- summary(age)$selectivity
  got <- got[got$quantity == "selectivity_age", ]
  expect_match(got$slots, "^A50 .*, A95_minus_A50 ")
  expect_match(got$derived, "^A95 ")
})

# Toy forms (design section 4; ENGINE 3.3, R15; issue acceptance) ------------------------

toy_message <- function(form, fleet = "ll") sprintf(
  "Selectivity form '%s' of '%s' is not available on this engine.", form, fleet)

# Setup passes every check and stops at the 0.2.0 adapter (design 4, 8.1).
expect_reaches_adapter <- function(cfg, form) {
  e <- spec297_setup_error(cfg)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), toy_message(form), fixed = TRUE)
}

test_that("[design 4] a two-slot form registers for form(), slots and summary()", {
  spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
  expect_identical(.opal_form_names("selectivity_length", reserved = FALSE),
                   c(sel_offered, "toy_two_slot"))
  expect_identical(.opal_form_slots("selectivity_length", "toy_two_slot")$age,
                   c("mid", "spread"))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_two_slot"))
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 2L)
  got <- spec297_rows(cfg)
  expect_identical(got$index, 1:2)
  expect_identical(got$parameter, rep("selectivity", 2))
  expect_equal(got$init, c(spec297_mu, spec297_s))
  expect_equal(got$lower, c(spec297_mu - 7 * spec297_s, spec297_s * exp(-7)))
  expect_equal(got$upper, c(spec297_mu + 7 * spec297_s, spec297_s * exp(7)))
  expect_identical(got$estimate, c(TRUE, TRUE))
  expect_identical(got$transform, c("none", "log"))
  expect_identical(got$prior, c("normal", "lognormal"))
  expect_equal(got$prior_par1, got$init)
  expect_equal(got$prior_par2, c(2 * spec297_s, 2))
  s <- summary(cfg)$selectivity
  s <- s[s$version == "ll", ]
  expect_match(s$slots, "^mid 60 cm\\*.*, spread 30\\.28 cm\\*")
  expect_identical(s$derived, "")
})

test_that("[design 4] slot names of a toy form work in the verbs", {
  spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_two_slot"))
  got <- spec297_quiet(parameter_values(cfg, "selectivity", version = "ll",
                                        slot = c("spread", "mid"), init = c(12, 48)))
  expect_equal(spec297_rows(got)$init, c(48, 12))
  got <- spec297_quiet(priors(cfg, "selectivity", version = "ll", slot = "mid",
                              prior = "normal", par1 = 40, par2 = 5))
  expect_equal(spec297_rows(got)$prior_par1[1], 40)
  expect_identical(
    spec297_text(parameter_values(cfg, "selectivity", version = "ll", slot = "peak", init = 1),
                 "verb_value"),
    "parameter_values(): 'peak' is not a slot of form \"toy_two_slot\" (version 'll'); slots: mid, spread.")
})

test_that("[design 4] a two-slot form: defaults of a version without rows", {
  spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
  set <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_two_slot"))
  bare <- set
  bare$parameters <- bare$parameters[-spec297_which(bare, "selectivity"), ]
  got <- spec297_rows(spec297_quiet(.opal_config_selectivity(bare))$cfg)
  want <- spec297_rows(set)
  for (column in c("index", "init", "lower", "upper", "estimate", "transform")) {
    expect_equal(got[[column]], want[[column]], info = column)
  }
})

test_that("[design 4, 9.1] setup runs every check on a two-slot form, then the adapter", {
  spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_two_slot"))
  expect_reaches_adapter(cfg, "toy_two_slot")
  text <- function(cfg) spec297_text(opal_setup(cfg), "setup_parameter_value")
  rows <- spec297_which(cfg, "selectivity")
  m <- cfg
  m$parameters <- m$parameters[-rows[2], ]
  expect_identical(text(m), "Parameter 'selectivity' (version 'll') has 1 row but needs one per slot of form \"toy_two_slot\" (2); element 2 is missing.")
  m$parameters <- cfg$parameters[-rows, ]
  expect_identical(text(m), "Parameter 'selectivity' (version 'll', form \"toy_two_slot\") has no rows; form \"toy_two_slot\" needs 2 (form() writes them).")
  extra <- cfg$parameters[rows[1], ]
  extra$index <- 3L
  m$parameters <- rbind(cfg$parameters, extra)
  expect_match(text(m), "element 3) is outside 1-2 (slots of form \"toy_two_slot\")",
               fixed = TRUE)
  # a negative width has no slot (CONFIG 5.12a), whatever the form
  m <- cfg
  m$parameters$init[rows[2]] <- -1
  got <- spec297_text(opal_setup(m), "setup_selectivity_value")
  expect_length(got, 1L)
  expect_match(got, "'spread' of 'll' is -1", fixed = TRUE)
})

test_that("[design 4] a two-slot form at a later stage stops with the stage message", {
  spec297_local_form("selectivity_length", "toy_later", spec297_two_slot(
    stage = "5", title = "selectivity", id = "stage_selectivity_form"))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_later"))
  expect_identical(
    spec297_text(opal_setup(cfg), "stage_selectivity_form"),
    "The selectivity_length form \"toy_later\" (version 'll') is not available on this engine until stage 5 (selectivity); the configuration is kept and will run then.")
})

test_that("[design 1] a reserved toy form is content form() does not offer", {
  spec297_local_form("selectivity_length", "toy_reserved", spec297_two_slot(
    reserved = TRUE, stage = "5", title = "selectivity", id = "stage_selectivity_form"))
  expect_true("toy_reserved" %in% .opal_form_names("selectivity_length"))
  expect_false("toy_reserved" %in% .opal_form_names("selectivity_length", reserved = FALSE))
  expect_length(spec297_text(form(spec297_config(), "selectivity_length", "ll",
                                  "toy_reserved"), "verb_option"), 1L)
})

test_that("[design 4, issue scope] a one-slot form", {
  spec297_local_form("selectivity_length", "toy_one", .opal_form_entry(
    parameters = "selectivity",
    slots = .opal_form_slot_table(slot = "mid", kind = "loc", estimate = TRUE)))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_one"))
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 1L)
  expect_equal(spec297_rows(cfg)$init, spec297_mu)
  expect_identical(nrow(summary(cfg)$selectivity), 2L)
  expect_reaches_adapter(cfg, "toy_one")
})

test_that("[issue scope, ENGINE 3.3] an eight-slot form: no limit of six", {
  kind <- c("loc", "width", "dnwidth", "prob", "shape", "unused", "loc", "width")
  init <- c(0.5, -1, 0, 1, 0.25, 2, -0.5, 0.3)
  estimate <- rep(c(TRUE, FALSE), 4)
  spec297_local_form("selectivity_length", "toy_eight", .opal_form_entry(
    parameters = "selectivity",
    slots = .opal_form_slot_table(slot = paste0("s", 1:8), kind = kind, init = init,
                                  estimate = estimate, lower = -3, upper = 3)))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_eight"))
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 8L)
  got <- spec297_rows(cfg)
  expect_identical(got$index, 1:8)
  expect_equal(got$init, spec297_natural(init, kind))
  expect_equal(got$lower, spec297_natural(rep(-3, 8), kind))
  expect_equal(got$upper, spec297_natural(rep(3, 8), kind))
  expect_identical(got$estimate, estimate)
  got <- spec297_quiet(parameter_values(cfg, "selectivity", version = "ll", slot = "s8",
                                        init = 7))
  expect_equal(spec297_rows(got)$init[8], 7)
  s <- summary(cfg)$selectivity
  expect_match(s$slots[s$version == "ll"], "s7 ")
  expect_reaches_adapter(cfg, "toy_eight")
  m <- cfg
  m$parameters <- m$parameters[-spec297_which(m, "selectivity")[8], ]
  expect_identical(spec297_text(opal_setup(m), "setup_parameter_value"), "Parameter 'selectivity' (version 'll') has 7 rows but needs one per slot of form \"toy_eight\" (8); element 8 is missing.")
})

test_that("[design 2, CONFIG 5.9] a toy start(g) and derived()", {
  spec297_local_form("selectivity_length", "toy_start", .opal_form_entry(
    parameters = "selectivity",
    slots = .opal_form_slot_table(slot = c("mid", "spread"), kind = c("loc", "width"),
                                  estimate = TRUE),
    start = function(g) c((g$left - g$mu) / g$sd, log((g$peak - g$left) / g$sd)),
    derived = function(value, grid, quantity) "toy derived"))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_start"))
  # the logistic's data-derived values of the same fleet
  expect_equal(spec297_rows(cfg)$init, c(705 / 19, 340 / 19))
  s <- summary(cfg)$selectivity
  expect_identical(s$derived[s$version == "ll"], "toy derived")
})

test_that("[design 4] an age-based toy form", {
  spec297_local_form("selectivity_age", "toy_age", spec297_two_slot())
  expect_false("toy_age" %in% .opal_form_names("selectivity_length"))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_age", "ll", "toy_age"))
  got <- spec297_rows(cfg, quantity = "selectivity_age")
  expect_equal(got$init, c(8, stats::sd(1:15)))
  expect_identical(nrow(spec297_rows(cfg)), 0L)
  expect_reaches_adapter(cfg, "toy_age")
})

test_that("[design 2, 4] option rows set the number of elements", {
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots())
  expect_identical(.opal_form_required("selectivity_length", "toy_knots"),
                   c("toy_value", "toy_knot"))
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_knots"))
  got <- spec297_rows(cfg)
  knot <- got[got$parameter == "toy_knot", ]
  value <- got[got$parameter == "toy_value", ]
  expect_identical(nrow(got), 6L)
  expect_identical(knot$index, 1:3)
  expect_equal(knot$init, c(30, 60, 90))
  expect_false(any(knot$estimate))
  expect_identical(knot$transform, rep("none", 3))
  expect_identical(value$index, 1:3)
  expect_equal(value$init, rep(0, 3))
  expect_identical(value$estimate, rep(TRUE, 3))
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 3L)
  expect_reaches_adapter(cfg, "toy_knots")
  extra <- cfg$parameters[spec297_which(cfg, "toy_knot")[3], ]
  extra$index <- 4L
  extra$init <- 100
  m <- cfg
  m$parameters <- rbind(m$parameters, extra)
  expect_identical(.opal_form_count(m, "selectivity_length", "ll"), 4L)
  expect_identical(spec297_text(opal_setup(m), "setup_parameter_value"), "Parameter 'toy_value' (version 'll') has 3 rows but needs one per slot of form \"toy_knots\" (4); element 4 is missing.")
})

test_that("[design 2] option rows are counted like value rows; none at all is reported", {
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots())
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_knots"))
  knots <- spec297_which(cfg, "toy_knot")
  m <- cfg
  m$parameters$index[knots[3]] <- 4L
  got <- spec297_text(opal_setup(m), "setup_parameter_value")
  expect_true(any(grepl("toy_knot", got) & grepl("outside 1-3", got)))
  m <- cfg
  m$parameters <- m$parameters[-knots, ]
  got <- spec297_text(opal_setup(m), "setup_parameter_value")
  expect_true(any(grepl("toy_knot", got)))
})

test_that("[design 2, 4] option rows out of order", {
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots())
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_knots"))
  rows <- c(spec297_which(cfg, "toy_knot"), spec297_which(cfg, "toy_value"))
  cfg$parameters[sort(rows), ] <- cfg$parameters[rows[c(6, 3, 5, 1, 4, 2)], ]
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 3L)
  expect_reaches_adapter(cfg, "toy_knots")
  got <- spec297_quiet(parameter_values(cfg, "toy_value", version = "ll", index = 2,
                                        init = 1.5))
  p <- spec297_rows(got)
  expect_equal(p$init[p$parameter == "toy_value" & p$index == 2], 1.5)
})

test_that("[design 2, 4] two versions with different numbers of knots in one model", {
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots())
  cfg <- spec297_config()
  for (f in c("ll", "ps")) {
    cfg <- spec297_quiet(form(cfg, "selectivity_length", f, "toy_knots"))
  }
  extra <- cfg$parameters[c(spec297_which(cfg, "toy_knot", "ps")[3],
                            spec297_which(cfg, "toy_value", "ps")[3]), ]
  extra$index <- 4L
  extra$init <- c(100, 0)
  cfg$parameters <- rbind(cfg$parameters, extra)
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 3L)
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ps"), 4L)
  e <- spec297_setup_error(cfg)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), "Selectivity form 'toy_knots'", fixed = TRUE)
  m <- cfg
  m$parameters <- m$parameters[-spec297_which(m, "toy_value", "ps")[4], ]
  expect_identical(spec297_text(opal_setup(m), "setup_parameter_value"), "Parameter 'toy_value' (version 'ps') has 3 rows but needs one per slot of form \"toy_knots\" (4); element 4 is missing.")
})

test_that("[design 2, CONFIG 7.2] resetting and leaving a toy form with option rows", {
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots())
  base <- spec297_config()
  cfg <- spec297_quiet(form(base, "selectivity_length", "ll", "toy_knots"))
  extra <- cfg$parameters[spec297_which(cfg, "toy_knot")[3], ]
  extra$index <- 4L
  cfg$parameters <- rbind(cfg$parameters, extra)
  reset <- spec297_quiet(form(cfg, "selectivity_length", "ll", "toy_knots"))
  expect_identical(.opal_form_count(reset, "selectivity_length", "ll"), 3L)
  expect_identical(nrow(spec297_rows(reset)), 6L)
  back <- spec297_quiet(form(cfg, "selectivity_length", "ll", "logistic"))
  got <- spec297_rows(back)
  want <- spec297_rows(spec297_quiet(form(base, "selectivity_length", "ll", "logistic")))
  expect_identical(got$parameter, rep("selectivity", 6))
  expect_equal(got$init, want$init)
  expect_false(any(c("toy_knot", "toy_value") %in% back$parameters$parameter))
})

test_that("[design 2] options without defaults: no rows, and the message names the option", {
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots(knots = numeric()))
  got <- spec297_capture(form(spec297_config(), "selectivity_length", "ll", "toy_knots"))
  expect_identical(nrow(spec297_rows(got$value)), 0L)
  text <- vapply(Filter(function(x) inherits(x, "opal_verb_form_values"), got$conditions),
                 conditionMessage, character(1))
  expect_length(text, 1L)
  expect_match(text, "toy_knot", fixed = TRUE)
})

test_that("[design 1] init and transform of a registry-only parameter", {
  spec297_local_form("selectivity_length", "toy_log", .opal_form_entry(
    parameters = "toy_log_value", count = "toy_log_knot",
    options = list(toy_log_knot = c(40, 80)), init = 0.25, estimate = "toy_log_value",
    transform = c(toy_log_value = "log")))
  spec <- .opal_form_parameter("toy_log_value")
  expect_identical(spec$transform, "log")
  expect_identical(spec$reserved, FALSE)
  expect_identical(.opal_form_parameter("toy_log_knot")$transform, "none")
  cfg <- spec297_quiet(form(spec297_config(), "selectivity_length", "ll", "toy_log"))
  got <- spec297_rows(cfg)
  value <- got[got$parameter == "toy_log_value", ]
  expect_equal(value$init, c(0.25, 0.25))
  expect_identical(value$transform, c("log", "log"))
  expect_reaches_adapter(cfg, "toy_log")
})

test_that("[design 2] .opal_form_count() for a number and for a grid name", {
  spec297_local_form("selectivity_length", "toy_three", .opal_form_entry(
    parameters = "toy_value", count = 3L))
  spec297_local_form("selectivity_length", "toy_ages", .opal_form_entry(
    parameters = "toy_value", count = "age"))
  cfg <- spec297_config()
  v <- cfg$versions
  i <- v$quantity == "selectivity_length" & v$version == "ll"
  cfg$versions$form[i] <- "toy_three"
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 3L)
  cfg$versions$form[i] <- "toy_ages"
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 15L)
})

test_that("[design 9.2] both toy engines through .opal_form_function()", {
  spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
  spec297_local_form("selectivity_length", "toy_knots", spec297_knots())
  two <- .opal_form_function("selectivity_length", "toy_two_slot", "engine")
  expect_equal(two(c(50, 60), c(50, 0)), c(0.5, stats::plogis(10)))
  knots <- .opal_form_function("selectivity_length", "toy_knots", "engine")
  expect_equal(knots(c(45, 90), c(0, 1, 3), list(toy_knot = c(30, 60, 90))), c(0.5, 3))
})

test_that("[design 4] two fleets sharing (mirroring) a toy version", {
  spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
  cfg <- spec297_quiet(vary(spec297_config(), "selectivity_length", "ps", by_mirror("ll")))
  got <- spec297_capture(form(cfg, "selectivity_length", "ps", "toy_two_slot"))
  expect_true(any(vapply(got$conditions, inherits, logical(1), "opal_verb_form_shared")))
  cfg <- got$value
  expect_identical(nrow(spec297_rows(cfg)), 2L)
  expect_identical(nrow(spec297_rows(cfg, "ps")), 0L)
  e <- spec297_setup_error(cfg)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), "Selectivity form 'toy_two_slot'", fixed = TRUE)
  back <- spec297_quiet(form(cfg, "selectivity_length", "ll", "logistic"))
  expect_identical(nrow(spec297_rows(back)), 6L)
})

test_that("[design 1-3, 4] a toy growth form: own parameters and required ones", {
  spec297_local_form("growth", "toy_growth", .opal_form_entry(
    parameters = c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                   "growth_ref_age_2"),
    own = "toy_rate", init = 0.5))
  expect_identical(.opal_form_names("growth", reserved = FALSE),
                   c("von_bertalanffy", "richards", "cessation", "toy_growth"))
  expect_true("toy_rate" %in% .opal_form_required("growth", "toy_growth"))
  cfg <- spec297_quiet(form(spec297_config(), "growth", form = "toy_growth"))
  v <- cfg$versions
  expect_identical(v$form[v$quantity == "growth"], "toy_growth")
  if (!"toy_rate" %in% cfg$parameters$parameter) {
    row <- cfg$parameters[cfg$parameters$parameter == "growth_k", ]
    row$parameter <- "toy_rate"
    row$prior <- "none"
    row$prior_par1 <- row$prior_par2 <- NA_real_
    cfg$parameters <- rbind(cfg$parameters, row)
  }
  m <- cfg
  m$parameters <- m$parameters[m$parameters$parameter != "toy_rate", ]
  expect_identical(
    spec297_text(opal_setup(m), "setup_parameter_value"),
    "Parameter 'toy_rate' (version 'base') has no rows; growth form \"toy_growth\" needs it (biology() and form() write it).")
  m <- cfg
  m$parameters$init[m$parameters$parameter == "growth_ref_age_2"] <- 1
  expect_true(any(grepl("same reference age twice",
                        spec297_text(opal_setup(m), "setup_parameter_value"))))
  back <- spec297_quiet(form(cfg, "growth", form = "von_bertalanffy"))
  expect_false("toy_rate" %in% back$parameters$parameter)
  expect_identical(spec297_rows(back, "base", "growth")$parameter,
                   c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                     "growth_ref_age_2"))
})

test_that("[design 4] a toy form of a vector quantity keeps the rows", {
  spec297_local_form("maturity", "toy_vector", .opal_form_entry(parameters = "maturity"))
  cfg <- spec297_config()
  got <- spec297_quiet(form(cfg, "maturity", form = "toy_vector"))
  v <- got$versions
  expect_identical(v$form[v$quantity == "maturity"], "toy_vector")
  expect_equal(spec297_rows(got, "base", "maturity")$init,
               spec297_rows(cfg, "base", "maturity")$init)
})

test_that("[design 4] the registry is restored after a test", {
  ns <- asNamespace("opal")
  before <- get(".opal_forms", ns)
  local({
    spec297_local_form("selectivity_length", "toy_two_slot", spec297_two_slot())
    expect_false(identical(get(".opal_forms", ns), before))
    expect_false(is.null(.opal_form("selectivity_length", "toy_two_slot")))
  })
  expect_identical(get(".opal_forms", ns), before)
  expect_null(.opal_form("selectivity_length", "toy_two_slot"))
})
