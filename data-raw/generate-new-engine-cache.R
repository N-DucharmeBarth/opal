# Writes inst/extdata/new_engine_cache.rds for the articles "new-engine" and
# "moving-to-new-engine": MCMC draws and a changed rule for the model of both.
#
#   draws     the draws of opal_mcmc(seed = 42, chains = 4, num_warmup = 1000,
#             num_samples = 500) after the warm-up, in six significant digits, with the
#             records of the sampler. The article attaches them, which checks them again.
#   short     the printed check of a run that is too short: two chains of 200 and 200.
#   average_selectivity  B0 of the article's model on the new engine when all fish of an age
#             have their average selectivity, as in opal 0.2.0. That is not a setting, so it is
#             changed in the inputs of the engine. All other rules stay.
#   estimate  the estimates of the fit that was sampled. The article stops if its own fit
#             differs: then run this script again.
#
# The model is that of the article: its chunks are read from the .qmd. Run from the
# repository root with this opal installed (the chains run in processes of their own):
#   Rscript --no-init-file data-raw/generate-new-engine-cache.R
# About 10 minutes with four cores.

Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")  # for the processes of the chains

library(opal)

article <- readLines("vignettes/new-engine.qmd")
run_chunk <- function(label) {
  start <- which(article == paste("#| label:", label))
  stopifnot(length(start) == 1L)
  end <- start + which(article[-seq_len(start)] == "```")[1L] - 1L
  eval(parse(text = article[(start + 1L):end]), globalenv())
}
for (label in c("data", "opal-data", "biology", "config", "changes", "fits", "keep")) {
  run_chunk(label)
}
stopifnot(isTRUE(fit$validation$fit$passes))

# One rule changed ------------------------------------------------------------------------
inputs <- fit$engine_inputs
stopifnot(identical(inputs$options$length_within_age, "selected"))
inputs$options$length_within_age <- "average"
model <- RTMB::MakeADFun(function(p) opal:::.opal_engine_objective(p, inputs),
                         fit$parameters, map = fit$map, silent = TRUE)
opt <- nlminb(fit$fit$opt$par, model$fn, model$gr, lower = fit$bounds$lower,
              upper = fit$bounds$upper,
              control = list(eval.max = 10000, iter.max = 10000, rel.tol = 1e-13))
par <- opt$par
for (i in 1:3) par <- par - solve(model$he(par), model$gr(par)[1, ])
stopifnot(max(abs(model$gr(par))) < 1e-6, par > fit$bounds$lower, par < fit$bounds$upper)
average_selectivity <- exp(par[["log_B0"]])

# MCMC ------------------------------------------------------------------------------------
sampled <- opal_mcmc(fit, seed = 42, chains = 4, cores = 4, num_warmup = 1000, num_samples = 500)
short <- suppressWarnings(
  opal_mcmc(fit, seed = 42, chains = 2, cores = 2, num_warmup = 200, num_samples = 200))
stopifnot(isTRUE(sampled$validation$mcmc$passes), identical(short$validation$mcmc$passes, FALSE))

mcmc <- sampled$mcmc
warmup <- seq_len(mcmc$warmup)
draws <- list(samples = signif(mcmc$samples[-warmup, , ], 6), warmup = 0L,
              sampler_params = lapply(mcmc$sampler_params, function(x) signif(x[-warmup, ], 6)),
              max_treedepth = mcmc$max_treedepth)
# They must pass also as the article reads them.
stopifnot(isTRUE(opal_attach_mcmc(fit, draws)$validation$mcmc$passes))

output <- "inst/extdata/new_engine_cache.rds"
saveRDS(list(draws = draws, average_selectivity = average_selectivity,
             estimate = unname(fit$fit$opt$par),
             short = utils::capture.output(print(short))), output, compress = "xz")
message(output, ": ", round(file.size(output) / 1e6, 2), " MB")
