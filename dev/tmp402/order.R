# Opakapaka, random rdev_y: this opal, this opal with the recruitment prior back after the dynamics, and 0.2.1,
# at the test's two points and 40 others. Gradients that differ in any bit.
suppressMessages(pkgload::load_all("../opal-dev", quiet = TRUE, helpers = FALSE)); setwd("../opal-dev/tests/testthat")
suppressMessages(library(testthat)); for (f in list.files(".", "^helper.*R$")) source(f)
inputs <- reference_inputs("opaka"); inputs$random <- "rdev_y"
src <- deparse(opal::opal_model, width.cutoff = 500)
i <- grep("lp_rec <- get_recruitment_prior", src); j <- grep("init_F_f <- exp(log_init_F_f)", src, fixed = TRUE)
k <- grep("lp_prior <- ", src)[1]; stopifnot(length(i) == 1, length(j) == 1, j > i, k > j)
pr <- grep('exists\\("priors"', src)[1]
moved <- c(src[seq_len(i - 1)], src[j:(pr - 1)], src[i:(j - 1)], src[pr:length(src)])
back <- eval(parse(text = moved), asNamespace("opal")); environment(back) <- environment(opal::opal_model)
obj <- reference_objective(inputs); pts <- reference_points(obj$par)
for (s in 1:40) pts[[paste0("p", s)]] <- obj$par + 0.05 * sin(s * 1.7 + (1 + s / 10) * seq_along(obj$par))
ev <- function(obj, pts) lapply(pts, function(p) { v <- obj$fn(p); list(v = as.numeric(v), g = as.vector(obj$gr(p)), r = unlist(obj$report())) })
run <- function(inputs, pts, ev) { obj <- reference_objective(inputs); ev(obj, pts) }
a <- ev(obj, pts); b <- ev(reference_objective(inputs, back), pts); o <- reference_run(run, list(inputs, pts, ev))
cmp <- function(x, y, what) { g <- mapply(function(u, w) sum(u$g != w$g), x, y); m <- mapply(function(u, w) max(abs(u$g - w$g)), x, y)
  rel <- mapply(function(u, w) max(abs(u$g - w$g)) / max(abs(w$g)), x, y)
  el <- mapply(function(u, w) max(abs(u$g - w$g) / abs(w$g)), x, y)
  cat(what, "| points", length(g), "differ", sum(g > 0), "| objective differs", sum(mapply(function(u, w) u$v != w$v, x, y)),
      "| values per point", paste(g[g > 0], collapse = " "), "| max abs", max(m), "rel to largest", max(rel), "elementwise", max(el), "\n") }
cmp(a, o, "this opal - 0.2.1"); cmp(b, o, "prior moved back - 0.2.1"); cmp(a, b, "this opal - prior moved back")
cat("TESTPOINTS differ, this opal:", sum(a$perturbed$g != o$perturbed$g), " prior moved back:", sum(b$perturbed$g != o$perturbed$g), "\n")
