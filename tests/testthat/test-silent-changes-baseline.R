# The bundled WCPO bigeye map and bounds with another parameter layout (#379).

quiet <- function(x) suppressWarnings(suppressMessages(x))

with_messages <- function(expr) {
  found <- list()
  value <- withCallingHandlers(expr, message = function(m) {
    if (inherits(m, "opal_condition")) found[[m$id]] <<- c(found[[m$id]], conditionMessage(m))
    invokeRestart("muffleMessage")
  }, warning = function(w) invokeRestart("muffleWarning"))
  list(value = value, messages = found)
}

load_baseline_for_silent <- function() {
  env <- new.env()
  utils::data(list = c("opal_baseline_data", "opal_baseline_parameters", "opal_baseline_map"),
              package = "opal", envir = env)
  list(data = env$opal_baseline_data, parameters = env$opal_baseline_parameters,
       map = env$opal_baseline_map)
}

test_that("a bundled baseline model with another layout says the map is not used", {
  data <- load_baseline_for_silent()
  d <- data$data
  d$k_mult_ages <- 5L
  parameters <- data$parameters
  parameters$log_k_mult <- 0
  r <- with_messages(opal_build(opal_obj(d, parameters, model = "baseline")))
  text <- r$messages$obj_bundled_map_unused
  expect_length(text, 1)
  expect_match(text, "log_k_mult added", fixed = TRUE)
  # The printed call, as printed.
  call <- spec379_calls(gsub("[[:space:]]+", " ", text), start = "opal_obj(")
  call <- call[grepl("opal_baseline_map", call)]
  env <- list2env(list(data = d, parameters = parameters), parent = globalenv())
  kept <- with_messages(opal_build(eval(parse(text = call), env)))
  expect_identical(sum(names(opal_rtmb(kept$value)$par) == "par_sel"), 21L)
})
