# Specification tests of #348: OSA tables and plots, composition plots and
# catchability speak fleet and index names and calendar years.

o348 <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      data <- spec348_data()
      fleets <- data$fleets
      fleets$label <- c("Longline (A)", "Purse seine", "Third fleet")
      data <- opal_data(fleets = fleets, catch = data$catch, indices = data$indices,
                        compositions = data$compositions)
      cfg <- spec348_config(data)
      fit <- spec348_attach(spec348_obj(cfg))
      osa <- spec348_quiet(opal_osa(fit))
      cached <<- list(cfg = cfg, fit = fit, osa = osa,
                      table = opal_derived(osa, "osa")$residuals,
                      summary = opal_derived(osa, "osa")$summary)
    }
    cached
  }
})

labels348 <- c("Longline (A)", "Purse seine", "Third fleet")

# Every text drawn in the facet strips of a plot.
strip_text <- function(plot) {
  # A null device, so that drawing the grobs leaves no Rplots.pdf behind.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  table <- ggplot2::ggplotGrob(plot)
  strips <- table$grobs[grepl("^strip", table$layout$name)]
  walk <- function(g) {
    if (inherits(g, "text")) return(as.character(g$label))
    unlist(lapply(c(g$children, g$grobs), walk))
  }
  unlist(lapply(strips, walk))
}

test_that("OSA datasets are named by index and fleet label", {
  z <- o348()
  expected <- c(paste("CPUE", spec348_indices), paste("LF", labels348))
  expect_setequal(unique(z$table$dataset), expected)
  expect_setequal(z$summary$dataset, expected)
})

test_that("OSA years are calendar years, with a season column; fishery stays a number", {
  t <- o348()$table
  expect_true("season" %in% names(t))
  cpue <- t[t$type == "cpue", ]
  expect_equal(as.vector(table(cpue$year[cpue$dataset == "CPUE 2"])), rep(4L, 4))
  expect_setequal(cpue$year, 2001:2004)
  expect_setequal(t$year[t$type == "lf"], 2001:2004)
  expect_type(t$season, "character")
  expect_false(anyNA(t$season))
  one <- cpue[cpue$dataset == "CPUE 2" & cpue$year == 2002, ]
  expect_identical(anyDuplicated(one$season), 0L)
  expect_match(one$season[order(one$row)][2], "Apr", fixed = TRUE)
  expect_true(all(grepl("Apr", t$season[t$type == "lf"], fixed = TRUE)))
  expect_setequal(t$fishery, 1:3)
})

test_that("the OSA plot is drawn against calendar time", {
  p <- plot_osa_residuals(o348()$osa)
  expect_identical(p$labels$x, "Year")
  x <- unlist(lapply(ggplot2::ggplot_build(p)$data, function(d) d$x))
  expect_true(all(x >= 2001 & x < 2005))
  expect_silent(ggplot2::ggplot_build(plot_osa_residuals(o348()$osa, type = "qq")))
})

test_that("an OSA table stored before the change is still read and plotted", {
  z <- o348()
  old <- z$osa
  table <- old$derived$osa$result$residuals
  table$season <- NULL
  table$year <- table$year - 2000L
  table$dataset <- sub("^LF .*", "LF 1", table$dataset)
  record <- old$derived$osa
  record$result$residuals <- table
  record$payload_id <- opal:::.opal_obj_hash(record[setdiff(names(record), "payload_id")])
  old$derived$osa <- record
  old <- opal:::.opal_obj_seal(old)
  expect_no_error(ggplot2::ggplot_build(plot_osa_residuals(old)))
  expect_no_error(ggplot2::ggplot_build(plot_osa_sdnr(old)))
})

test_that("plot_composition() names strips by fleet, year and season", {
  p <- plot_composition(o348()$fit)
  text <- paste(strip_text(p), collapse = " | ")
  for (label in labels348) expect_match(text, label, fixed = TRUE, info = label)
  expect_match(text, "2001", fixed = TRUE)
  expect_match(text, "Apr", fixed = TRUE)
})

test_that("plot_composition(fishery =): numbers are positions, strings are ids or labels", {
  fit <- o348()$fit
  shown <- function(fishery) {
    text <- paste(strip_text(plot_composition(fit, fishery = fishery)), collapse = " | ")
    labels348[vapply(labels348, grepl, logical(1), x = text, fixed = TRUE)]
  }
  expect_identical(shown(1), "Longline (A)")
  expect_identical(shown(c(1, 3)), labels348[c(1, 3)])
  # "1" is the third fleet's id, not the first position.
  expect_identical(shown("1"), "Third fleet")
  expect_identical(shown("Long line A"), "Longline (A)")
  expect_identical(shown("Purse seine"), "Purse seine")
  expect_identical(shown(c("Third fleet", "Long line A")), labels348[c(1, 3)])
})

test_that("plot_composition() refuses a name it does not have, without partial matching", {
  fit <- o348()$fit
  for (bad in list("nope", "Long", "long line a", "Longline", "2", c("1", "nope"))) {
    expect_error(plot_composition(fit, fishery = bad), class = "opal_composition_argument",
                 info = paste(bad, collapse = " "))
  }
})

test_that("opal_catchability() adds the index and fishery names after its columns", {
  q <- opal_catchability(o348()$fit)
  expect_identical(names(q), c("index", "fishery", "rows", "log_q_centred", "centre", "q",
                               "index_name", "fishery_name"))
  expect_identical(q$index_name, spec348_indices)
  # The fleet's label, or its id: the design does not say which.
  expect_true(identical(q$fishery_name, labels348[c(1, 3)]) ||
                identical(q$fishery_name, spec348_fleets[c(1, 3)]))
})

test_that("legacy outputs are unchanged", {
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  expect_identical(names(spec348_quiet(opal_catchability(fit))),
                   c("index", "fishery", "rows", "log_q_centred", "centre", "q"))
  osa <- spec348_quiet(opal_osa(fit))
  t <- opal_derived(osa, "osa")$residuals
  expect_true(all(grepl("^(CPUE|LF|WF) [0-9]+$", t$dataset)))
  expect_false("season" %in% names(t))
  expect_identical(plot_osa_residuals(osa)$labels$x, "Model year")
  expect_no_error(ggplot2::ggplot_build(spec348_quiet(plot_composition(fit, fishery = 1))))
})
