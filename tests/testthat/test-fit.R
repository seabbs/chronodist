skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if_not_installed("loo")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("a fit gives log_lik, posterior predictions and loo", {
  withr::local_seed(1)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    60, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_time = as.Date("2025-02-20")
  )
  data <- suppressMessages(
    as_epidist_chronodist_model(
      sim$observed, delays,
      obs_time = as.Date("2025-02-20"), max_delay = 20, primary = "uniform"
    )
  )
  fit <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1
  ))
  ll <- brms::log_lik(fit)
  expect_identical(dim(ll), c(100L, nrow(fit$data)))
  expect_true(all(is.finite(ll)))
  pp <- brms::posterior_predict(fit)
  expect_identical(dim(pp), dim(ll))
  expect_true(all(pp >= 0 & pp <= 3))
  expect_s3_class(suppressWarnings(loo::loo(fit)), "loo")

  # An intercept-only fit has one stratum, so no strata columns.
  dd <- chronodist_delay_draws(fit, ndraws = 10)
  expect_identical(names(dd)[1:4], c(".row", ".chain", ".iteration", ".draw"))
  expect_identical(nrow(dd), 2L * 10L)
  # A subset of draws has no chain or iteration, as in tidybayes.
  expect_true(all(is.na(dd$.chain) & is.na(dd$.iteration)))
  expect_setequal(dd$.draw, 1:10)
  # epidist's own summaries describe the first delay, with no family given.
  ds <- epidist::delay_summary_draws(fit)
  first <- subset(chronodist_delay_draws(fit), delay == "onset to report")
  expect_identical(ds$.draw, first$.draw)
  expect_equal(ds$mean, first$mean, tolerance = 1e-10)
  all_draws <- chronodist_prob_draws(fit)
  expect_identical(all_draws$.iteration, 1:100)
  expect_identical(nrow(chronodist_prob_draws(fit, ndraws = 10)), 10L)

  # Imputed dates must be on or before the line list's extraction date.
  dates <- chronodist_dates(fit, data, ndraws = 20)
  obs <- as.Date("2025-02-20")
  unrec <- is.na(dates$recorded)
  expect_true(all(dates$estimate[unrec] <= obs, na.rm = TRUE))
  expect_true(all(dates$upper[unrec] <= obs, na.rm = TRUE))
  imputed <- chronodist_linelist(fit, data, m = 5)
  expect_true(all(
    as.matrix(imputed[c("onset", "report", "hosp")]) <= format(obs),
    na.rm = TRUE
  ))
})

test_that("a fit with a root curve gives dates and the curve", {
  withr::local_seed(2)
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_chronodist(
    60, delays,
    mean = c(3, 5), sd = c(2, 3), pgrowth = 0.05,
    start = as.Date("2025-01-01"), end = as.Date("2025-02-20"),
    obs_time = as.Date("2025-02-20")
  )
  data <- suppressMessages(
    as_epidist_chronodist_model(
      sim$observed, delays,
      obs_time = as.Date("2025-02-20"), max_delay = 15, primary = "curve"
    )
  )
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5)),
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 200, refresh = 0, seed = 1
  ))
  ll <- brms::log_lik(fit)
  expect_true(all(is.finite(ll)))
  curve <- chronodist_root_draws(fit, ndraws = 10)
  expect_identical(nrow(curve), 10L * attr(data, "cd_W"))
  expect_equal(
    as.vector(tapply(curve$prior, curve$.draw, sum)), rep(1, 10),
    tolerance = 1e-8
  )
  expect_identical(min(curve$date), attr(data, "date_min"))
  dates <- chronodist_dates(fit, data, ndraws = 10)
  expect_true(all(dates$estimate <= as.Date("2025-02-20"), na.rm = TRUE))
})
