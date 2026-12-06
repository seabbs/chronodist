test_that("the closed form matches the grid likelihood on random cases", {
  toy <- toy_structure()
  st <- toy$st
  withr::local_seed(37)
  for (i in 1:300) {
    D <- sample(3:7, 1)
    rt <- stats::runif(1) < 0.6
    growth <- stats::runif(1) < 0.5
    pars <- random_pars(D, growth, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    win <- sample(c(1L, 9L, 20L), 1)
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    tref <- x$tobs - sample(0:3, 1)
    tobs <- if (rt) x$tobs else Inf
    up <- .cd_upward(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry
    )
    cf <- .cd_closed(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry
    )
    expect_equal(cf, up$loglik,
      tolerance = 1e-10,
      label = paste("case", i)
    )
  }
})

test_that("the closed form matches brute-force enumeration", {
  toy <- toy_structure()
  D <- 4L
  ev <- c("onset", "report", "hosp", "death")
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- toy_pars(D, growth = growth)
      if (rt) pars$pmiss <- toy_pmiss_event()[, match(toy$st$events, ev)]
      win <- if (growth) 15L else 3L
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        # Observation times past the end of the grid as well, and none.
        times <- if (rt) unique(c(x$tobs, x$tobs + 9L)) else Inf
        for (tobs in times) {
          tref <- if (is.finite(tobs)) tobs else x$tobs
          if (growth) tref <- tref - win + 1L
          cf <- .cd_closed(
            dates, 1L, tobs, tref, win, pars, toy$st, D
          )
          for (s in 1:2) {
            bf <- brute_loglik(
              dates, 1L, tobs, tref, win, pars, toy$st, D,
              s = s
            )
            expect_equal(cf[s], bf,
              tolerance = 1e-8,
              label = paste(case, rt, growth, tobs, s)
            )
          }
        }
      }
    }
  }
})

test_that("the closed form handles entry events like brute force", {
  toy <- toy_structure()
  D <- 4L
  ev <- c("onset", "report", "hosp", "death")
  for (entry in match(c("hosp", "report", "death"), toy$st$events)) {
    pars <- toy_pars(D, growth = TRUE)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      cf <- .cd_closed(
        dates, 1L, x$tobs, x$tobs, 9L, pars, toy$st, D,
        entry = entry
      )
      for (s in 1:2) {
        bf <- brute_loglik(
          dates, 1L, x$tobs, x$tobs, 9L, pars, toy$st, D,
          s = s, entry = entry
        )
        expect_equal(cf[s], bf,
          tolerance = 1e-8,
          label = paste(case, entry, s)
        )
      }
    }
  }
})

test_that("the closed form covers depth one trees", {
  delays <- chronodist_delays(
    from = c("onset", "onset"), to = c("report", "death")
  )
  st <- .cd_delay_structure(delays)
  D <- 5L
  withr::local_seed(2)
  pars <- list(
    pmf = list(
      .cd_pmf("lognormal", list(c(0.8, 1), c(0.5, 0.6)), D),
      .cd_pmf("lognormal", list(c(1.2, 1), c(0.4, 0.6)), D)
    ),
    perror = c(0.05, 0.1), pmiss = c(0.2, 0.3), pgrowth = c(0.05, -0.1)
  )
  for (dates in list(c(0L, 2L, 3L), c(NA, 2L, 3L), c(0L, NA, 9L))) {
    for (tobs in c(10L, 30L)) {
      cf <- .cd_closed(dates, 1L, tobs, tobs, 9L, pars, st, D)
      up <- .cd_upward(dates, 1L, tobs, tobs, 9L, pars, st, D)
      expect_equal(cf, up$loglik, tolerance = 1e-10)
    }
  }
})

test_that("the closed form applies to depth two trees with path nodes", {
  expect_true(.cd_closed_ok(1L, toy_structure()$st))
  branching <- chronodist_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "report")
  )
  expect_false(.cd_closed_ok(1L, .cd_delay_structure(branching)))
  deep <- chronodist_delays(
    from = c("onset", "hosp", "icu"), to = c("hosp", "icu", "death")
  )
  expect_false(.cd_closed_ok(1L, .cd_delay_structure(deep)))
})

test_that("a distant obs_time gives the untruncated likelihood times pmiss", {
  # With the root window ending long before obs_time every truncation term
  # is one, so rows differ from the old retrospective likelihood only by the
  # missingness terms and the conditioning on a recorded date.
  toy <- toy_structure()
  st <- toy$st
  D <- 5L
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, "2025-01-03", "2025-01-02")),
    report = as.Date(c("2025-01-04", "2025-01-06", NA, "2025-01-09")),
    hosp = as.Date(c("2025-01-03", NA, "2025-01-04", "2025-01-03")),
    death = as.Date(c(NA, NA, "2025-01-08", "2025-01-05"))
  )
  far <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-12-01"), max_delay = D, primary = "uniform"
  )
  rt <- toy_pars(D)
  retro <- toy_pars(D)
  retro$pmiss <- NULL
  dcols <- paste0("cd_d", seq_along(st$events))
  for (i in seq_len(nrow(far))) {
    dates <- unlist(far[i, dcols], use.names = FALSE)
    dates[dates == .cd_missing_date] <- NA
    tobs <- far$cd_tobs[i]
    obs <- !is.na(dates)
    pfac <- sum(obs) * log(1 - rt$pmiss) + sum(!obs) * log(rt$pmiss)
    up_rt <- .cd_upward(dates, 1L, tobs, 0L, 10L, rt, st, D)
    for (s in 1:2) {
      expect_equal(
        up_rt$loglik[s] + up_rt$lnorm[s] - pfac[s],
        brute_loglik(dates, 1L, Inf, 0L, 10L, retro, st, D, s = s),
        tolerance = 1e-10, label = paste("row", i)
      )
    }
    expect_equal(
      .cd_closed(dates, 1L, tobs, 0L, 10L, rt, st, D), up_rt$loglik,
      tolerance = 1e-10
    )
    # Only days near the recorded dates are summed one by one. The rest are
    # constant runs, as without obs_time.
    lo <- min(dates[obs]) - st$depth[1] * D
    hi <- max(dates[obs]) + st$depth[1] * D
    span_rt <- .cd_closed_days(
      lo, min(tobs, hi), min(dates[obs]), max(dates[obs]), tobs,
      st$depth[1], D, TRUE
    )
    span_retro <- .cd_closed_days(
      lo, hi, min(dates[obs]), max(dates[obs]), .cd_inf_time,
      st$depth[1], D, FALSE
    )
    expect_identical(span_rt, span_retro, label = paste("row", i))
  }
})

test_that("the children of each root are indexed once per pathway", {
  st <- toy_structure()$st
  kids <- .cd_kids(st)
  # Events are onset, hosp, report and death. Report and hosp are children
  # of onset, and death is below hosp.
  expect_identical(kids$kids, matrix(c(3L, 2L, 0L, 0L), 1))
  expect_identical(kids$below, matrix(c(0L, 4L, 0L, 0L), 1))
})

test_that("each row's closed-form indices are built once in R", {
  st <- toy_structure()$st
  m <- .cd_missing_date
  dates <- rbind(c(0L, m, 2L, 5L), c(0L, 1L, m, m))
  rt <- .cd_row_index(dates, c(1L, 1L), c(8L, 30L), st, 4L, 3L)
  # The second row is far from its observation time.
  expect_identical(rt$far == 0L, c(TRUE, FALSE))
  # Each event's column of evidence coefficients, by whether it is recorded.
  expect_identical(rt$cfcol[1, ], c(5L, 2L, 7L, 8L))
  # The earliest and the latest record.
  expect_identical(rt$root[1, ], c(0L, 5L))
  # Basis functions and offsets of the terms of each child's message.
  expect_identical(rt$basis[1, 1, ], c(1L, 4L, 0L, -1L, -1L))
  expect_identical(rt$offset[1, 1, ], c(2L, 8L, 0L, 0L, 0L))
  expect_identical(rt$basis[1, 2, ], c(-1L, 7L, 8L, 5L, 0L))
  expect_identical(rt$offset[1, 2, ], c(0L, 5L, 8L, 8L, 0L))
  retro <- rt
  expect_identical(retro$cfcol[2, ], c(5L, 6L, 3L, 4L))
  expect_identical(retro$root[2, ], c(0L, 1L))
  expect_identical(retro$basis[2, 1, ], c(-1L, -1L, 0L, -1L, -1L))
  expect_identical(retro$offset[2, 1, ], rep(0L, 5))
  expect_identical(retro$basis[2, 2, ], c(2L, -1L, -1L, -1L, 0L))
  expect_identical(retro$offset[2, 2, ], c(1L, 0L, 0L, 0L, 0L))
})
