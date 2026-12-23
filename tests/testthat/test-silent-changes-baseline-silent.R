# The bundled WCPO bigeye model in its own layout says nothing (#379).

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

test_that("the bundled baseline layout is silent", {
  data <- load_baseline_for_silent()
  r <- with_messages(opal_build(opal_obj(data$data, model = "baseline")))
  expect_null(r$messages$obj_bundled_map_unused)
})
