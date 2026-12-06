test_that("the R likelihood with a root curve matches brute force", {
  toy <- toy_structure()
  D <- 5L
  withr::local_seed(34)
  # The window starts 6 days before the anchor, so the grid runs past its
  # start and the root gets no mass there.
  tref <- -6L
  W <- 25L
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D)
    pars$lroot <- toy_lroot(W)
    for (entry in c(0L, 3L)) {
      if (!rt && entry > 0L) next
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        win <- x$tobs - tref + 1L
        tobs <- if (rt) x$tobs else Inf
        up <- .cd_upward(
          dates, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, tobs, tref, win, pars, toy$st, D,
            s = s, entry = entry
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-10,
            label = paste(case, rt, entry, s)
          )
        }
      }
    }
  }
})

test_that("a flat root curve gives the flat prior", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  x <- toy_cases()$onset_missing
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  tref <- -40L
  win <- x$tobs - tref + 1L
  flat <- .cd_upward(dates, 1L, x$tobs, tref, win, pars, toy$st, D)
  pars$lroot <- matrix(-log(win), 2, win)
  curve <- .cd_upward(dates, 1L, x$tobs, tref, win, pars, toy$st, D)
  expect_equal(curve$loglik, flat$loglik, tolerance = 1e-12)
})

test_that("the root curve gives no mass before its window", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  pars$lroot <- toy_lroot(8L)
  x <- toy_cases()$only_report
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- .cd_upward(dates, 1L, x$tobs, -2L, x$tobs + 3L, pars, toy$st, D)
  root <- up$bel[[up$order[1]]]
  expect_true(all(root[, up$grid < -2L] == 0))
  expect_true(all(root[, up$grid >= -2L & up$grid <= 0L] > 0))
})

curve_data <- function(...) {
  toy <- toy_structure()
  return(suppressMessages(as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    obs_time = as.Date("2025-01-10"), max_delay = 5,
    pmiss_by_event = FALSE, ...
  )))
}

test_that("a root curve spans date_min to obs_time", {
  data <- curve_data(primary = "curve")
  # The window starts on date_min, by default a tree's depth of max_delay
  # before the earliest recorded date.
  start <- as.Date("2025-01-01") - 2 * 5
  expect_identical(as.numeric(attr(data, "date_min")), as.numeric(start))
  expect_identical(attr(data, "cd_W"), 20L)
  anchor <- as.integer(data$.anchor)
  expect_identical(data$cd_tref, as.integer(start) - anchor)
  expect_identical(data$cd_win, rep(20L, 3))
  expect_identical(data$root_day, rep(0L, 3))
  given <- curve_data(primary = "curve", date_min = as.Date("2024-12-20"))
  expect_identical(attr(given, "cd_W"), 22L)
  expect_identical(given$cd_win[1], 22L)
})

test_that("a smooth root curve is computed once from the brms basis", {
  data <- curve_data(primary = "curve")
  build <- function(fn, ...) {
    return(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1), family = brms::lognormal(), fn = fn, ...
    ))
  }
  sdata <- build(brms::make_standata)
  W <- attr(data, "cd_W")
  # One row per day of the window, with no individuals, holds the basis.
  expect_identical(sdata$N, 3L + W)
  expect_identical(as.numeric(tail(sdata$vreal1, W)), rep(0, W))
  expect_identical(as.integer(sdata$cd_grid), 3L + seq_len(W))
  code <- build(brms::make_stancode)
  expect_match(
    code,
    paste0(
      "cd_lq = log_softmax(Xs_lroot[cd_grid] * bs_lroot",
      " + Zs_lroot_1_1[cd_grid] * s_lroot_1_1);"
    ),
    fixed = TRUE
  )
  expect_match(code, "Intercept_lroot = 0;", fixed = TRUE)
  # With threading the curve is passed to every slice.
  threaded <- build(brms::make_stancode, threads = brms::threading(2))
  expect_match(threaded, "vector cd_lq", fixed = TRUE)
})

test_that("the default root curve has three basis functions", {
  data <- curve_data(primary = "curve")
  expect_gt(attr(data, "cd_W"), 3L)
  sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_standata
  )
  # Three basis functions, less the intercept and the linear term.
  expect_identical(ncol(sdata$Zs_lroot_1_1), 1L)
})

test_that("the default root curve has a normal(0, 1) prior on its sd", {
  data <- curve_data(primary = "curve")
  prior <- epidist::epidist_model_prior(data, NULL)
  sds <- prior[prior$class == "sds" & prior$dpar == "lroot", ]
  expect_identical(sds$prior, "normal(0, 1)")
  code <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_stancode
  )
  expect_match(code, "normal_lpdf(sds_lroot_1 | 0, 1)", fixed = TRUE)
})

test_that("users can change the root curve's basis size and sd prior", {
  data <- curve_data(primary = "curve")
  expect_gt(attr(data, "cd_W"), 8L)
  sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 8)),
    family = brms::lognormal(), fn = brms::make_standata
  )
  expect_identical(ncol(sdata$Zs_lroot_1_1), 6L)
  code <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    prior = brms::prior(normal(0, 2), class = "sds", dpar = "lroot"),
    fn = brms::make_stancode
  )
  expect_match(code, "normal_lpdf(sds_lroot_1 | 0, 2)", fixed = TRUE)
})

test_that("the root curve's basis size can be a variable", {
  data <- curve_data(primary = "curve")
  fit_k <- function(k) {
    return(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = k)),
      family = brms::lognormal(), fn = brms::make_standata
    ))
  }
  sdata <- fit_k(8)
  expect_identical(ncol(sdata$Zs_lroot_1_1), 6L)
})

test_that("a piecewise constant root curve has no linear term", {
  data <- curve_data(primary = "curve")
  # Degree-zero P-splines: a level per block of days, as a random effect.
  code <- epidist::epidist(
    data,
    formula = brms::bf(
      mu ~ 1, lroot ~ s(root_day, bs = "ps", m = c(-1, 0), k = 4)
    ),
    family = brms::lognormal(), fn = brms::make_stancode
  )
  expect_match(
    code, "cd_lq = log_softmax(Zs_lroot_1_1[cd_grid] * s_lroot_1_1);",
    fixed = TRUE
  )
})

test_that("the root curve takes only smooths of the day of the window", {
  data <- curve_data(primary = "curve")
  data$site <- c("a", "b", "a")
  check <- function(lroot) {
    return(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1, lroot), family = brms::lognormal(),
      fn = brms::make_standata
    ))
  }
  expect_error(check(lroot ~ s(root_day) + site), "root_day")
  expect_error(check(lroot ~ root_day), "smooth")
})

test_that("a fixed root curve is taken from an incidence curve", {
  days <- seq(as.Date("2024-12-30"), as.Date("2025-01-12"), by = "day")
  inc <- data.frame(date = days, incidence = exp(0.1 * seq_along(days)))
  data <- curve_data(primary = inc, date_min = as.Date("2025-01-01"))
  expect_identical(attr(data, "primary"), "curve")
  lq <- attr(data, "root_lq")
  expect_length(lq, 10L)
  expect_equal(sum(exp(lq)), 1, tolerance = 1e-12)
  expect_equal(diff(lq), rep(0.1, 9), tolerance = 1e-12)
  expect_null(data$root_day)
  expect_false("lroot" %in% .cd_dpar_spec(data)$dpars)
  sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_standata
  )
  expect_identical(sdata$N, 3L)
  expect_equal(as.numeric(sdata$cd_lq), lq, tolerance = 1e-12)
  start <- as.Date("2025-01-01")
  expect_error(curve_data(primary = inc[-5, ], date_min = start), "every day")
  inc$incidence[3] <- 0
  expect_error(curve_data(primary = inc, date_min = start), "positive")
})

test_that("log_lik reads the smooth root curve from the window rows", {
  data <- curve_data(primary = "curve")
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  form <- epidist::epidist_formula(data, fam, mu ~ 1)
  tdata <- epidist::epidist_transform_data_model(data, fam, form)
  W <- attr(data, "cd_W")
  withr::local_seed(4)
  lq <- toy_lroot(W, n = 2)
  prep <- mock_prep(tdata, toy_dpars())
  prep$dpars$lroot <- cbind(matrix(0, 2, nrow(tdata) - W), lq + 3)
  ll <- vapply(seq_len(nrow(tdata)), .cd_log_lik, numeric(2), prep = prep)
  expect_identical(ll[, nrow(tdata)], c(0, 0))
  pars <- .cd_row_pars(prep, 1L)
  expect_equal(pars$lroot, lq, tolerance = 1e-12)
  rw <- .cd_prep_row(1L, prep)
  up <- .cd_upward(
    rw$dates, rw$g, rw$tobs, rw$tref, rw$win, pars, attr(data, "structure"),
    5L
  )
  expect_equal(ll[, 1], up$loglik * rw$n, tolerance = 1e-12)
})

test_that("log_lik uses a fixed root curve", {
  days <- seq(as.Date("2025-01-01"), as.Date("2025-01-10"), by = "day")
  inc <- data.frame(date = days, incidence = exp(0.2 * seq_along(days)))
  data <- curve_data(primary = inc, date_min = as.Date("2025-01-01"))
  prep <- mock_prep(data, toy_dpars())
  pars <- .cd_row_pars(prep, 1L)
  expect_equal(
    pars$lroot, matrix(attr(data, "root_lq"), 2, 10, byrow = TRUE),
    tolerance = 1e-12
  )
  ll <- .cd_log_lik(1L, prep)
  rw <- .cd_prep_row(1L, prep)
  up <- .cd_upward(
    rw$dates, rw$g, rw$tobs, rw$tref, rw$win, pars, attr(data, "structure"),
    5L
  )
  expect_equal(ll, up$loglik, tolerance = 1e-12)
})

test_that("date draws drop the rows of the root window", {
  data <- curve_data(primary = "curve")
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  form <- epidist::epidist_formula(data, fam, mu ~ 1)
  tdata <- epidist::epidist_transform_data_model(data, fam, form)
  kept <- .cd_drop_window_rows(tdata)
  expect_identical(nrow(kept), 3L)
  expect_true(all(kept$n > 0))
  expect_identical(attr(kept, "cd_W"), attr(tdata, "cd_W"))
  expect_s3_class(kept, "epidist_chronodist_model")
  expect_identical(.cd_drop_window_rows(data), data)
})

test_that("the default root curve fits a short window", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-01")),
    report = as.Date(c("2025-01-02", "2025-01-03"))
  )
  data <- as_epidist_chronodist_model(ll, delays, max_delay = 3)
  W <- attr(data, "cd_W")
  expect_lt(W, 10L)
  sdata <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_standata
  ))
  # A curve needs at least three days, so the window holds the three basis
  # functions, less the intercept and the linear term.
  expect_identical(ncol(sdata$Zs_lroot_1_1), 1L)
})

test_that("a window too short for a smooth falls back to the flat prior", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-01")
  )
  expect_message(
    as_epidist_chronodist_model(ll, delays, max_delay = 1),
    "flat"
  )
  data <- suppressMessages(
    as_epidist_chronodist_model(ll, delays, max_delay = 1)
  )
  expect_identical(attr(data, "primary"), "uniform")
})
