a <- commandArgs(TRUE)
r <- as.data.frame(testthat::test_local(a[1], filter = "^reference", stop_on_failure = FALSE, reporter = "check"))
cat("RESULT", a[2], "checks", sum(r$nb), "failed", sum(r$failed), "errors", sum(r$error), "skipped", sum(r$skipped), "\n")
