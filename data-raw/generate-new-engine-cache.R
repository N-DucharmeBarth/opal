# Writes inst/extdata/new_engine_cache.rds for the articles "new-engine" and
# "moving-to-new-engine": MCMC draws and a changed rule for the model of both.
#
#   draws     the draws of opal_mcmc(seed = 42, chains = 4, num_warmup = 1000,
#             num_samples = 500) after the warm-up, in six significant digits, with the
#             records of the sampler. The article attaches them, which checks them again.
#   short     the printed check of a run that is too short: two chains of 200 and 200.
#   rules     B0 of the model of "moving-to-new-engine" on the new engine: `new`, and
#             `average`, when all fish of an age have their average selectivity, as in opal
#             0.2.0. That is not a setting, so it is changed in the inputs of the engine.
#   estimate  the estimates of the fit that was sampled. The article stops if its own fit
#             differs: then run this script again.
#
# The model is that of the article: its chunks are read from the .qmd. Run from the
# repository root with this opal installed (the chains run in processes of their own):
#   Rscript --no-init-file data-raw/generate-new-engine-cache.R
# About 10 minutes with four cores.

Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")  # for the processes of the chains

library(opal)

run_chunks <- function(article, labels, env) {
  article <- readLines(file.path("vignettes", article))
  for (label in labels) {
    start <- which(article == paste("#| label:", label))
    stopifnot(length(start) == 1L)
    end <- start + which(article[-seq_len(start)] == "```")[1L] - 1L
    eval(parse(text = article[(start + 1L):end]), env)
  }
  env
}
run_chunks("new-engine.qmd", c("data", "opal-data", "biology", "config", "changes", "fits"),
           globalenv())
# Not the fit after opal_bias_adjust(): draws that are attached as a list are evaluated with
# the bias adjustment of the object, and MCMC needs the full one.
fit <- fit_dome
stopifnot(isTRUE(fit$validation$fit$passes))

# One rule changed ------------------------------------------------------------------------
moved <- run_chunks("moving-to-new-engine.qmd", c("default-model", "default-fits"),
                    new.env())$default_new
inputs <- moved$engine_inputs
stopifnot(identical(inputs$options$length_within_age, "selected"))
inputs$options$length_within_age <- "average"
model <- RTMB::MakeADFun(function(p) opal:::.opal_engine_objective(p, inputs),
                         moved$parameters, map = moved$map, silent = TRUE)
opt <- nlminb(moved$fit$opt$par, model$fn, model$gr, lower = moved$bounds$lower,
              upper = moved$bounds$upper,
              control = list(eval.max = 10000, iter.max = 10000, rel.tol = 1e-13))
par <- opt$par
for (i in 1:3) par <- par - solve(model$he(par), model$gr(par)[1, ])
stopifnot(max(abs(model$gr(par))) < 1e-6, par > moved$bounds$lower, par < moved$bounds$upper)
b0 <- function(par) exp(par[["log_B0"]])
rules <- list(new = b0(moved$fit$opt$par), average = b0(par))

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
saveRDS(list(draws = draws, rules = rules,
             estimate = unname(fit$fit$opt$par),
             short = utils::capture.output(print(short))), output, compress = "xz")
message(output, ": ", round(file.size(output) / 1e6, 2), " MB")
