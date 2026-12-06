test_that(".cd_true_summary() keeps imputed dates by tobs", {
  # The unrecorded event happens by tobs = 10 in 60% of draws, but its
  # most common draw (day 11) is after tobs.
  true_ev <- cbind(
    recorded = rep(5, 10),
    unrecorded = c(rep(11, 4), 8, 8, 9, 9, 10, 10)
  )
  rt <- .cd_true_summary(true_ev, c(FALSE, TRUE), tobs = 10)
  expect_true(all(rt$estimate[2] <= 10, rt$upper[2] <= 10))
  expect_identical(rt$estimate[1], 5)
  retro <- .cd_true_summary(true_ev, c(FALSE, TRUE), tobs = Inf)
  expect_identical(retro$estimate[2], 10)
})

test_that(".cd_true_summary() estimates each date by its median", {
  # Skewed draws: the mode (8) sits away from the median (9).
  true_ev <- cbind(c(8, 8, 8, 9, 9, 10, 12, 14, 15))
  out <- .cd_true_summary(true_ev, FALSE, tobs = 20)
  expect_identical(out$estimate, 9)
  expect_identical(out$lower, 8)
  expect_identical(out$upper, 15)
})

test_that(".cd_true_summary() gives NA when an event never happens", {
  true_ev <- cbind(rep(12, 5))
  out <- .cd_true_summary(true_ev, TRUE, tobs = 10)
  expect_true(is.na(out$estimate))
  expect_true(is.na(out$lower))
})

pp_data <- function() {
  return(as_epidist_chronodist_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10"),
    pmiss_by_event = FALSE, primary = "uniform"
  ))
}

test_that(".cd_delay_draws() returns long draws with epidist summaries", {
  data <- pp_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(data, dp)
  idx <- toy_index(3)
  out <- .cd_delay_draws(prep, data, idx, rows = 1:2)
  expect_s3_class(out, "chronodist_delay_draws")
  expect_identical(nrow(out), 3L * 2L * 3L)
  expect_identical(
    names(out)[1:9],
    c(
      ".row", ".chain", ".iteration", ".draw", "delay", "from", "to",
      "delay_pathways", "family"
    )
  )
  expect_true(all(c("mu", "sigma", "shape", "mean", "sd") %in% names(out)))
  ln <- out[out$delay == "onset to report", ]
  expect_equal(ln$mean, rep(exp(0.8 + 0.5^2 / 2), 6), tolerance = 1e-12)
  expect_true(all(is.na(ln$shape)))
  gm <- out[out$delay == "onset to hosp", ]
  expect_equal(gm$mu, rep(2, 6), tolerance = 1e-12)
  expect_equal(gm$mean, rep(2, 6), tolerance = 1e-12)
  expect_equal(gm$sd, rep(2 / sqrt(2), 6), tolerance = 1e-12)
  wb <- out[out$delay == "hosp to death", ]
  expect_equal(wb$mean, rep(2.5, 6), tolerance = 1e-12)
})

test_that(".cd_delay_draws() puts the strata columns first", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  idx <- toy_index(2)
  strata <- data.frame(pathway = c("a", "b"), stringsAsFactors = FALSE)
  out <- .cd_delay_draws(prep, data, idx, rows = 1:2, strata = strata)
  expect_identical(
    names(out)[1:6],
    c("pathway", ".row", ".chain", ".iteration", ".draw", "delay")
  )
  expect_identical(out$pathway, strata$pathway[out$.row])
  expect_true("delay_pathways" %in% names(out))
  probs <- .cd_prob_draws(prep, data, idx, rows = 1:2, strata = strata)
  expect_named(
    probs,
    c("pathway", ".row", ".chain", ".iteration", ".draw", "perror", "pmiss")
  )
  expect_identical(probs$pathway, strata$pathway[probs$.row])
})

test_that("the default newdata has one row per stratum, not per root day", {
  ll <- rbind(toy_linelist(), toy_linelist())
  ll$site <- rep(c("a", "b"), each = 3)
  delays <- toy_structure()$delays
  data <- as_epidist_chronodist_model(
    ll, delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10"),
    pmiss_by_event = FALSE, primary = "curve"
  )
  fam <- epidist::epidist_family(data, delays_family(delays))
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1, perror ~ site))
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  object <- list(data = agg, formula = form)
  expect_identical(.cd_strata_vars(object), "site")
  nd <- .cd_default_newdata(object)
  expect_identical(nrow(nd), 2L)
  expect_identical(names(nd)[1], "site")
  expect_setequal(nd$site, c("a", "b"))
  expect_true(all(nd$n > 0))
  # An intercept-only model has a single stratum.
  form1 <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  agg1 <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form1)
  )
  one <- list(data = agg1, formula = form1)
  expect_identical(.cd_strata_vars(one), character(0))
  expect_identical(nrow(.cd_default_newdata(one)), 1L)
})

test_that("the draws functions take `object` first, as epidist does", {
  expect_identical(names(formals(chronodist_delay_draws))[1], "object")
  expect_identical(names(formals(chronodist_prob_draws))[1], "object")
})

test_that(".cd_delay_draws() adds quantiles through epidist", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 2))
  idx <- toy_index(2)
  out <- .cd_delay_draws(prep, data, idx, rows = 1, probs = 0.5)
  ln <- out[out$delay == "onset to report", ]
  expect_equal(ln$q50, rep(exp(0.8), 2), tolerance = 1e-12)
})

test_that(".cd_prob_draws() returns long draws of perror and pmiss", {
  data <- pp_data()
  dp <- toy_dpars(n = 3)
  prep <- mock_prep(data, dp)
  idx <- toy_index(3)
  out <- .cd_prob_draws(prep, data, idx, rows = 1:2)
  expect_named(
    out, c(".row", ".chain", ".iteration", ".draw", "perror", "pmiss")
  )
  expect_identical(nrow(out), 6L)
  expect_equal(out$perror, rep(dp$perror, 2), tolerance = 1e-12)
  expect_equal(out$pmiss, rep(dp$pmiss, 2), tolerance = 1e-12)
})

test_that(".cd_row_draws() gives long draws of every date of every row", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 4))
  idx <- toy_index(4, nchains = 2)
  withr::local_seed(1)
  out <- .cd_date_rows(prep, data, function(s) {
    return(.cd_row_draws(s, idx))
  })
  expect_true(all(c(
    ".row", "id", "pathway", "event", ".chain", ".iteration", ".draw",
    "recorded", "date", "error"
  ) %in% names(out)))
  n_ev <- sum(attr(data, "structure")$active[data$cd_pathway, ])
  expect_identical(nrow(out), 4L * n_ev)
  expect_s3_class(out$date, "Date")
  expect_type(out$error, "logical")
  expect_true(all(is.na(out$error[is.na(out$recorded)])))
  expect_false(anyNA(out$error[!is.na(out$recorded)]))
  expect_identical(sort(unique(out$.chain)), 1:2)
})

test_that(".cd_row_summary() summarises the same samples as the draws", {
  data <- pp_data()
  prep <- mock_prep(data, toy_dpars(n = 50))
  idx <- toy_index(50)
  tobs <- as.numeric(data$.obs_time)[1]
  expect_length(unique(data$.obs_time), 1L)
  withr::local_seed(3)
  summ <- .cd_date_rows(prep, data, function(s) {
    return(.cd_row_summary(s))
  })
  withr::local_seed(3)
  draws <- .cd_date_rows(prep, data, function(s) {
    return(.cd_row_draws(s, idx))
  })
  key <- paste(draws$.row, draws$event)
  key <- factor(key, levels = unique(key))
  expect_identical(levels(key), paste(summ$.row, summ$event))
  expect_equal(
    as.vector(tapply(draws$error, key, mean)), summ$p_error,
    tolerance = 1e-12
  )
  expect_equal(
    as.vector(tapply(as.numeric(draws$date) <= tobs, key, mean)),
    summ$p_happened,
    tolerance = 1e-12
  )
})

test_that(".cd_row_summary() summarises one row's samples", {
  s <- list(
    row = 1L, id = 1L, pathway = "all", events = c("a", "b"),
    recorded = as.Date(c("2025-01-02", NA)),
    true = cbind(
      rep(as.numeric(as.Date("2025-01-02")), 4),
      as.numeric(as.Date("2025-01-02")) + c(1, 2, 2, 9)
    ),
    error = cbind(rep(FALSE, 4), rep(NA, 4)),
    tobs = as.numeric(as.Date("2025-01-05"))
  )
  out <- .cd_row_summary(s)
  expect_identical(out$p_error, c(0, NA))
  expect_identical(out$p_happened, c(1, 0.75))
  expect_identical(out$estimate, as.Date(c("2025-01-02", "2025-01-04")))
  expect_lte(as.numeric(out$upper[2]), as.numeric(as.Date("2025-01-05")))
})

exp_gg_data <- function() {
  delays <- with_families(
    chronodist_delays(
      from = c("onset", "onset", "hosp"),
      to = c("report", "hosp", "death"),
      name = c("a", "oh", "hd")
    ),
    chronodist_family("lognormal", oh = "exponential", hd = "gengamma")
  )
  return(as_epidist_chronodist_model(
    toy_linelist(), delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10"), primary = "uniform"
  ))
}

test_that(".cd_delay_draws() summarises exponential and gengamma delays", {
  skip_if_not_installed("flexsurv")
  data <- exp_gg_data()
  dp <- list(
    mu = rep(0.8, 2), sigma = rep(0.5, 2), muoh = rep(3, 2),
    muhd = rep(1.5, 2), sigmahd = rep(0.4, 2), Qhd = rep(0.8, 2),
    perror = rep(0.1, 2), pmiss = rep(0.2, 2)
  )
  prep <- mock_prep(data, dp)
  idx <- toy_index(2)
  out <- .cd_delay_draws(prep, data, idx, rows = 1, probs = 0.5)
  ex <- out[out$delay == "onset to hosp", ]
  expect_equal(ex$mean, c(3, 3), tolerance = 1e-12)
  expect_equal(ex$sd, c(3, 3), tolerance = 1e-12)
  expect_equal(ex$q50, rep(3 * log(2), 2), tolerance = 1e-10)
  expect_true(all(is.na(ex$shape)))
  gg <- out[out$delay == "hosp to death", ]
  dens <- function(x) {
    return(flexsurv::dgengamma(x, mu = 1.5, sigma = 0.4, Q = 0.8))
  }
  m1 <- stats::integrate(function(x) x * dens(x), 0, Inf)$value
  m2 <- stats::integrate(function(x) x^2 * dens(x), 0, Inf)$value
  expect_equal(gg$mean, rep(m1, 2), tolerance = 1e-6)
  expect_equal(gg$sd, rep(sqrt(m2 - m1^2), 2), tolerance = 1e-6)
  expect_equal(gg$Q, c(0.8, 0.8), tolerance = 1e-12)
})

test_that("every event has happened without an observation time", {
  s <- list(
    row = 1L, id = 1L, pathway = "all", events = c("a", "b"),
    recorded = as.Date(c("2025-01-02", NA)),
    true = cbind(c(5, 12, 12, 8), c(11, 11, 9, 9)) + 20000,
    error = cbind(rep(FALSE, 4), rep(NA, 4)), tobs = 20010
  )
  expect_identical(.cd_row_summary(s)$p_happened, c(0.5, 0.5))
  s$tobs <- Inf
  expect_identical(.cd_row_summary(s)$p_happened, c(1, 1))
})

mock_linelist <- function(data, n, seed) {
  idx <- toy_index(n)
  local_mocked_bindings(
    .cd_prepare = function(object, newdata, ndraws) {
      return(list(prep = mock_prep(data, toy_dpars(n = n)), index = idx))
    }
  )
  withr::local_seed(seed)
  imp <- chronodist_linelist(NULL, data, m = n)
  withr::local_seed(seed)
  draws <- chronodist_date_draws(NULL, data, ndraws = n)
  return(list(imp = imp, draws = draws))
}

test_that("chronodist_linelist() returns imputations that differ", {
  data <- pp_data()
  out <- mock_linelist(data, n = 20, seed = 4)$imp
  expect_identical(
    names(out)[1:6],
    c(".imputation", ".chain", ".iteration", ".draw", "id", "pathway")
  )
  expect_identical(out$.imputation, rep(1:20, each = nrow(data)))
  by_imp <- split(out[c("onset", "report", "hosp", "death")], out$.imputation)
  expect_gt(length(unique(by_imp)), 1L)
})

test_that("chronodist_linelist() keeps each person's dates from one draw", {
  data <- pp_data()
  res <- mock_linelist(data, n = 20, seed = 5)
  long <- stats::reshape(
    res$imp[c(".draw", "id", "onset", "report", "hosp", "death")],
    direction = "long", idvar = c(".draw", "id"),
    varying = c("onset", "report", "hosp", "death"), v.names = "imputed",
    timevar = "event", times = c("onset", "report", "hosp", "death")
  )
  both <- merge(res$draws, long, by = c(".draw", "id", "event"))
  expect_identical(nrow(both), nrow(res$draws))
  happened <- !is.na(both$imputed)
  # The pivot may store the dates as doubles.
  expect_identical(
    as.numeric(both$imputed[happened]), as.numeric(both$date[happened])
  )
})

test_that("chronodist_linelist() leaves events after obs_time as NA", {
  data <- pp_data()
  res <- mock_linelist(data, n = 50, seed = 6)
  later <- is.na(res$draws$recorded) &
    res$draws$date > as.Date("2025-01-10")
  expect_true(any(later))
  key <- paste(res$draws$.draw, res$draws$id)
  imp_key <- paste(res$imp$.draw, res$imp$id)
  for (e in unique(res$draws$event)) {
    sel <- res$draws$event == e
    imputed <- res$imp[[e]][match(key[sel], imp_key)]
    expect_identical(is.na(imputed), later[sel])
  }
})

test_that("chronodist_linelist() warns when m exceeds the draws", {
  data <- pp_data()
  local_mocked_bindings(
    .cd_prepare = function(object, newdata, ndraws) {
      idx <- toy_index(5)
      return(list(prep = mock_prep(data, toy_dpars(n = 5)), index = idx))
    }
  )
  expect_warning(
    chronodist_linelist(NULL, data, m = 8), "only 5 posterior draws"
  )
  out <- suppressWarnings(chronodist_linelist(NULL, data, m = 8))
  expect_identical(max(out$.imputation), 5L)
})

test_that("chronodist_linelist() warns on a single best guess", {
  data <- pp_data()
  local_mocked_bindings(
    .cd_prepare = function(object, newdata, ndraws) {
      idx <- toy_index(10)
      return(list(prep = mock_prep(data, toy_dpars(n = 10)), index = idx))
    }
  )
  expect_warning(
    chronodist_linelist(NULL, data, summary = "median"),
    "understates the uncertainty"
  )
  out <- suppressWarnings(chronodist_linelist(NULL, data, summary = "median"))
  expect_identical(nrow(out), nrow(data))
  # Each event's date, then its status.
  cols <- setdiff(names(out), c("id", "pathway"))
  events <- cols[c(TRUE, FALSE)]
  expect_setequal(events, c("onset", "report", "hosp", "death"))
  expect_identical(cols[c(FALSE, TRUE)], paste0(events, "_status"))
})

test_that("epidist reads the first delay's family from a fit's family", {
  data <- exp_gg_data()
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  expect_s3_class(fam, "chronodist_family")
  expect_identical(
    epidist::epidist_delay_family(fam),
    list(name = "lognormal", dpars = c("mu", "sigma"))
  )
})

test_that("epidist::add_summaries() summarises a fit's first delay", {
  data <- exp_gg_data()
  fit <- structure(
    list(family = epidist::epidist_family(
      data, delays_family(attr(data, "delays"))
    )),
    class = "brmsfit"
  )
  draws <- data.frame(mu = c(0.8, 1), sigma = c(0.5, 0.4), muoh = c(3, 3))
  out <- epidist::add_summaries(draws, family = fit)
  expect_equal(out$mean, exp(draws$mu + draws$sigma^2 / 2), tolerance = 1e-12)
  expect_identical(attr(out, "epidist_family")$name, "lognormal")
})
