# Summarise the Ebola fits for the real-time article.
#
# Run from the package root after data-raw/ebola-realtime.R and
# data-raw/ebola-covariate.R:
#   Rscript data-raw/ebola-summarise.R
# Writes vignettes/articles/real-time-results.rds when its fits exist.

source(file.path("data-raw", "ebola-model.R"))

articles <- file.path("vignettes", "articles")

# Thinned draws for the figures.
keep <- function(d, n = 400) {
  ids <- sample(unique(d$.draw), min(n, length(unique(d$.draw))))
  return(d[d$.draw %in% ids, c(".draw", "delay", "pathway", "mean", "sd")])
}
set.seed(20161208)

# Real time ------------------------------------------------------------------
rt_files <- c(
  "real time" = "realtime-TRUE.rds",
  retrospective = "realtime-FALSE.rds",
  "final data" = "realtime-final.rds"
)
cov_files <- c(
  "real time" = "covariate-TRUE.rds", retrospective = "covariate-FALSE.rds"
)
if (all(file.exists(file.path(cache, c(rt_files, cov_files))))) {
  rt <- lapply(rt_files, function(f) readRDS(file.path(cache, f)))
  draws <- do.call(rbind, lapply(names(rt), function(nm) {
    return(cbind(fit = nm, keep(cd_draws(rt[[nm]]))))
  }))

  cov <- lapply(cov_files, function(f) readRDS(file.path(cache, f)))
  start <- attr(cov[[1]], "cd_week_start")
  # Mean onset to hospitalisation delay by week for hospitalised cases who
  # survived in Guinea, from 200 draws of each fit.
  week <- lapply(names(cov), function(nm) {
    fit <- cov[[nm]]
    ref <- fit$data[fit$data$pathway == "hospitalised-alive", ][1, ]
    weeks <- seq(min(fit$data$week), max(fit$data$week))
    nd <- ref[rep(1, length(weeks)), ]
    nd$week <- weeks
    nd$country <- factor("Guinea", levels = levels(fit$data$country))
    dd <- chronodist_delay_draws(fit, newdata = nd, ndraws = 200)
    dd <- dd[dd$delay == "onset to hospitalisation", ]
    return(data.frame(
      stringsAsFactors = FALSE,
      fit = nm, .draw = dd$.draw, week = start + 7 * weeks[dd$.row],
      mean = dd$mean
    ))
  })
  # Ratio of the mean delay in each country to that in Guinea.
  country <- tidybayes::gather_draws(
    cov[["real time"]], `b_muhosp_country.*`,
    regex = TRUE
  )
  country <- data.frame(
    stringsAsFactors = FALSE,
    .draw = country$.draw,
    country = sub("SierraLeone", "Sierra Leone", fixed = TRUE, sub(
      "b_muhosp_country", "", country$.variable,
      fixed = TRUE
    )),
    ratio = exp(country$.value)
  )

  # Divergent transitions of every fit.
  fits <- c(rt, stats::setNames(cov, paste(names(cov), "with covariates")))
  divergent <- do.call(rbind, lapply(names(fits), function(nm) {
    np <- brms::nuts_params(fits[[nm]], pars = "divergent__")
    return(data.frame(
      stringsAsFactors = FALSE,
      fit = nm, divergent = sum(np$Value), transitions = nrow(np)
    ))
  }))
  meta <- list(
    trunc = attr(rt[[1]], "cd_trunc"),
    n_cases = nrow(attr(rt[[1]], "cd_data")),
    max_delay = attr(attr(rt[[1]], "cd_data"), "max_delay"),
    divergent = divergent
  )
  saveRDS(
    list(
      draws = draws, week = do.call(rbind, week), country = country,
      meta = meta
    ),
    file.path(articles, "real-time-results.rds")
  )
}
