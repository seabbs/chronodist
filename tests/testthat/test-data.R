test_that("as_epidist_chronodist_model() stores relative dates", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, NA)),
    report = as.Date(c("2025-01-04", "2025-01-06", NA)),
    hosp = as.Date(c(NA, "2025-01-05", NA)),
    age = c(10, 20, 30)
  )
  expect_message(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
    ),
    "no recorded dates"
  )
  d <- suppressMessages(as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  ))
  expect_s3_class(d, "epidist_chronodist_model")
  expect_identical(nrow(d), 2L)
  expect_identical(d$cd_d1, c(0L, .cd_missing_date))
  expect_identical(d$cd_d2, c(3L, 1L))
  expect_identical(d$cd_d3, c(.cd_missing_date, 0L))
  expect_identical(d$cd_tobs, c(9L, 5L))
  expect_identical(d$age, c(10, 20))
  # Wrong dates start a tree's depth of max_delay before the earliest date.
  expect_identical(d$cd_win[1], 15L)
})

test_that("as_epidist_chronodist_model() keeps distant observation times", {
  # A wrong date lets the root fall anywhere up to the observation time, so
  # it matters however far it is from the records.
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02")
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-06-01"), max_delay = 5, primary = "uniform"
  )
  expect_identical(d$cd_tobs, 151L)
  expect_identical(d$cd_win, 157L)
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      date_min = as.Date("2025-01-02"), primary = "uniform"
    ),
    "earliest recorded date"
  )
})

test_that("as_epidist_chronodist_model() checks its inputs", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08")
  )
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = as.Date("2025-01-06"), primary = "uniform"
    ),
    "on or before"
  )
  grouped <- chronodist_delays(
    c("onset", "onset"), c("report", "death"),
    pathway = list(c("a", "b"), "b")
  )
  ll2 <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08"),
    death = as.Date("2025-01-09"), grp = "a", stringsAsFactors = FALSE
  )
  expect_error(as_epidist_chronodist_model(
    ll2, grouped,
    primary = "uniform"
  ), "pathway")
  expect_error(
    as_epidist_chronodist_model(
      ll2, grouped,
      pathway = "grp", primary = "uniform"
    ),
    "not in their pathway"
  )
})

test_that("transforming the data aggregates identical patterns", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02", "2025-01-01")),
    report = as.Date(c("2025-01-03", "2025-01-04", "2025-01-03"))
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-03-01"), date_min = as.Date("2024-12-01"),
    max_delay = 5, primary = "uniform"
  )
  fam <- epidist::epidist_family(d, epidist::lognormal())
  form <- epidist::epidist_formula(d, fam, mu ~ 1)
  expect_message(
    epidist::epidist_transform_data_model(d, fam, form),
    "3 individuals to 2"
  )
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(d, fam, form)
  )
  expect_identical(sum(agg$n), 3)
  expect_s3_class(agg, "epidist_chronodist_model")
  # The second row has the same relative dates but sits a day later in the
  # root window, so it keeps its own row.
  expect_identical(d$cd_tref, c(-31L, -32L, -31L))
  expect_identical(d$cd_tobs, c(59L, 58L, 59L))
})

test_that("covariates in dpar formulas survive aggregation", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-01", "2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-03", "2025-01-03", "2025-01-04")),
    site = c("b", "a", "b", "a"),
    age = c(1, 1, 1, 2),
    stringsAsFactors = FALSE
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-03-01"), max_delay = 5, primary = "uniform"
  )
  fam <- epidist::epidist_family(d, epidist::lognormal())
  form <- epidist::epidist_formula(
    d, fam, brms::bf(mu ~ 1, sigma ~ age, perror ~ site)
  )
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(d, fam, form)
  )
  expect_true(all(c("site", "age") %in% names(agg)))
  expect_identical(sum(agg$n), 4)
  expect_identical(nrow(agg), 3L)
  # Rows are sorted by stratum, and each stratum's first row is recorded.
  expect_false(is.unsorted(agg$cd_stratum))
  srow <- attr(agg, "cd_srow")
  expect_identical(agg$cd_stratum[srow], seq_along(srow))
  expect_identical(srow, match(seq_along(srow), agg$cd_stratum))
  # The lpmf reads each stratum's block of rows and its pathways.
  strata <- .cd_strata(agg)
  expect_identical(strata$range[, 1], srow)
  expect_identical(
    strata$range[, 2], c(srow[-1] - 1L, nrow(agg))
  )
  expect_identical(strata$paths, matrix(1L, length(srow), 1))
  # Rows without individuals, as in the root window, are left out, and
  # strata must be in blocks.
  agg$n[nrow(agg)] <- 0
  expect_identical(.cd_strata(agg)$range[length(srow), ], c(1L, 0L))
  agg$cd_stratum <- c(1L, 2L, 1L)
  agg$n <- 1
  expect_error(.cd_strata(agg), "contiguous")

  # Covariates on per-event missingness and on growth are kept too.
  cases <- list(
    list(args = list(pmiss_by_event = TRUE), dpar = "pmissreport"),
    list(args = list(primary = "expgrowth"), dpar = "pgrowth")
  )
  for (case in cases) {
    d <- do.call(as_epidist_chronodist_model, c(
      list(ll, delays, obs_time = as.Date("2025-03-01"), max_delay = 5),
      case$args
    ))
    fam <- epidist::epidist_family(d, epidist::lognormal())
    form <- epidist::epidist_formula(
      d, fam, brms::bf(mu ~ 1, stats::as.formula(paste(case$dpar, "~ site")))
    )
    agg <- suppressMessages(
      epidist::epidist_transform_data_model(d, fam, form)
    )
    expect_true("site" %in% names(agg), label = case$dpar)
    expect_identical(max(agg$cd_stratum), 2L, label = case$dpar)
  }
})

test_that("strata share each delay's pmf by that delay's covariates", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0, 0, 0, 1, 2),
    report = as.Date("2025-01-03") + c(0, 1, 2, 3, 4),
    hosp = as.Date("2025-01-04") + c(0, 1, 2, 3, 4),
    site = c("b", "a", "b", "a", "c"),
    age = c(1, 1, 2, 2, 1),
    stringsAsFactors = FALSE
  )
  agg_of <- function(form, ...) {
    d <- as_epidist_chronodist_model(
      ll, delays,
      obs_time = as.Date("2025-03-01"), max_delay = 5, ...
    )
    fam <- epidist::epidist_family(d, epidist::lognormal())
    form <- epidist::epidist_formula(d, fam, form)
    return(suppressMessages(
      epidist::epidist_transform_data_model(d, fam, form)
    ))
  }
  # Every row is its own stratum, but the first delay varies only by age
  # and the second by nothing.
  agg <- agg_of(
    brms::bf(mu ~ age, perror ~ site + age),
    primary = "uniform"
  )
  pmf <- .cd_strata(agg)$pmf
  expect_identical(dim(pmf), c(5L, 2L))
  srow <- attr(agg, "cd_srow")
  expect_identical(pmf[, 1], match(agg$age[srow], unique(agg$age[srow])))
  expect_identical(pmf[, 2], rep(1L, 5))
  # Strata are ordered so a delay with few pmfs changes least often.
  expect_false(is.unsorted(pmf[, 1]))
  # With growth the pmfs depend on the growth rate too.
  agg <- agg_of(
    brms::bf(mu ~ 1, pgrowth ~ site),
    primary = "expgrowth"
  )
  pmf <- .cd_strata(agg)$pmf
  site <- agg$site[attr(agg, "cd_srow")]
  expect_identical(pmf[, 1], match(site, unique(site)))
  expect_identical(pmf[, 2], pmf[, 1])
  # Without covariates there is one stratum and one pmf per delay.
  expect_identical(
    .cd_strata(agg_of(mu ~ 1, primary = "uniform"))$pmf, matrix(1L, 1, 2)
  )
})

test_that("strata split rows by observation window", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-03", "2025-01-04")),
    obs = as.Date(c("2025-01-10", "2025-01-20", "2025-01-10"))
  )
  agg_of <- function(obs_time) {
    d <- as_epidist_chronodist_model(
      ll, delays,
      obs_time = obs_time, max_delay = 5, primary = "uniform"
    )
    fam <- epidist::epidist_family(d, epidist::lognormal())
    form <- epidist::epidist_formula(d, fam, mu ~ 1)
    return(suppressMessages(
      epidist::epidist_transform_data_model(d, fam, form)
    ))
  }
  agg <- agg_of("obs")
  expect_identical(max(agg$cd_stratum), 2L)
  expect_length(unique(agg$cd_win[agg$cd_stratum == 1L]), 1L)
  # With one observation time every row shares a window, so strata stay
  # coarse.
  expect_identical(max(agg_of(NULL)$cd_stratum), 1L)
})

test_that("pmiss_by_event gives each event its own missingness dpar", {
  delays <- with_families(
    chronodist_delays(c("onset", "onset"), c("report", "hosp_date"))
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp_date = as.Date(NA)
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), pmiss_by_event = TRUE, primary = "uniform"
  )
  spec <- .cd_dpar_spec(d)
  expect_true(all(
    c("pmissonset", "pmissreport", "pmisshospdate") %in% spec$dpars
  ))
  expect_false("pmiss" %in% spec$dpars)
  expect_identical(spec$lb[spec$dpars == "pmisshospdate"], 0)
  expect_identical(spec$links[spec$dpars == "pmisshospdate"], "logit")
  # Per-event missingness is the default.
  default <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), primary = "uniform"
  )
  expect_identical(.cd_dpar_spec(default)$pmiss, spec$pmiss)
  shared <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), pmiss_by_event = FALSE,
    primary = "uniform"
  )
  expect_true("pmiss" %in% .cd_dpar_spec(shared)$dpars)
  expect_no_error(
    as_epidist_chronodist_model(
      ll, delays,
      pmiss_by_event = TRUE, primary = "uniform"
    )
  )
  prior <- epidist::epidist_model_prior(d, NULL)
  expect_true("pmisshospdate" %in% prior$dpar)
})

test_that("an entry event sets the root window and is checked", {
  delays <- chronodist_delays(c("onset", "hosp"), c("hosp", "death"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c("2025-01-05", "2025-01-06")),
    death = as.Date(NA)
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"),
    date_min = as.Date("2025-01-01"), entry = "hosp", primary = "uniform"
  )
  expect_identical(attr(d, "entry"), "hosp")
  expect_identical(d$cd_win, c(10L, 10L))
  plain <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), max_delay = 30, primary = "uniform"
  )
  expect_null(attr(plain, "entry"))
  # The root window spans date_min to obs_time, which defaults to the
  # latest recorded date. By default it starts a tree's depth of
  # max_delay before the earliest recorded date.
  expect_identical(plain$cd_win, c(8L + 2L * 30L, 8L + 2L * 30L))
  retro <- as_epidist_chronodist_model(
    ll, delays,
    max_delay = 30, primary = "uniform"
  )
  expect_identical(retro$cd_win, c(4L + 2L * 30L, 4L + 2L * 30L))
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = as.Date("2025-01-10"), entry = "admission", primary = "uniform"
    ),
    "entry"
  )
  expect_no_error(
    as_epidist_chronodist_model(
      ll, delays,
      entry = "hosp", primary = "uniform"
    )
  )
  grouped <- chronodist_delays(
    c("onset", "onset"), c("report", "hosp"),
    pathway = list(c("a", "b"), "b")
  )
  ll2 <- data.frame(
    onset = as.Date("2025-01-05"), report = as.Date("2025-01-08"),
    hosp = as.Date(NA), grp = "b", stringsAsFactors = FALSE
  )
  expect_error(
    as_epidist_chronodist_model(
      ll2, grouped,
      pathway = "grp", obs_time = as.Date("2025-01-10"), entry = "hosp",
      primary = "uniform"
    ),
    "every pathway"
  )
})

test_that("every row has an observation time", {
  delays <- with_families(
    chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  )
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c(NA, "2025-01-04"))
  )
  rt <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  )
  expect_true("pmissonset" %in% .cd_dpar_spec(rt)$dpars)
  expect_identical(rt$cd_tobs, c(9L, 8L))
  expect_null(attr(rt, "type"))
  retro <- as_epidist_chronodist_model(
    ll, delays,
    max_delay = 5, primary = "uniform"
  )
  # By default the observation time is the latest recorded date.
  expect_true("pmissonset" %in% .cd_dpar_spec(retro)$dpars)
  expect_true(
    "pmissonset" %in% epidist::epidist_model_prior(retro, NULL)$dpar
  )
  expect_identical(retro$cd_win, c(9L, 9L))
  expect_identical(
    as.integer(attr(retro, "obs_time")), as.integer(as.Date("2025-01-04"))
  )
  expect_identical(retro$cd_win[1], 4L + 5L)
  expect_identical(retro$cd_tobs, c(3L, 2L))
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      type = "retrospective", primary = "uniform"
    ),
    "unused argument"
  )
})

test_that("obs_time can name a column of per-row extraction dates", {
  delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", NA)),
    hosp = as.Date(c(NA, "2025-01-04")),
    extracted = as.Date(c("2025-01-05", "2025-01-10"))
  )
  d <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = "extracted", max_delay = 5, primary = "uniform"
  )
  expect_identical(d$cd_tobs, c(4L, 8L))
  expect_identical(as.integer(d$.obs_time), as.integer(ll$extracted))
  # The root window, and the range of wrong dates, are per row.
  expect_identical(d$cd_win, c(10L, 15L))
  expect_identical(
    as.integer(attr(d, "obs_time")), as.integer(as.Date("2025-01-10"))
  )
  one <- as_epidist_chronodist_model(
    ll[2, ], delays,
    obs_time = as.Date("2025-01-10"), max_delay = 5, primary = "uniform"
  )
  expect_identical(d$cd_tobs[2], one$cd_tobs)
  ll$extracted[1] <- as.Date("2025-01-02")
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = "extracted", primary = "uniform"
    ),
    "on or before"
  )
  ll$extracted[1] <- NA
  expect_error(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = "extracted", primary = "uniform"
    )
  )
})

test_that("each model type has default priors for its parameters", {
  delays <- with_families(
    chronodist_delays(c("onset", "onset"), c("report", "hosp"))
  )
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03"),
    hosp = as.Date(NA)
  )
  rt <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-10"), primary = "expgrowth"
  )
  prior <- epidist::epidist_model_prior(rt, NULL)
  expect_true(all(c("perror", "pmissonset", "pgrowth") %in% prior$dpar))
  # The growth rate prior is epidist's.
  expect_identical(prior$prior[prior$dpar == "pgrowth"], "normal(0, 0.25)")
  retro <- as_epidist_chronodist_model(ll, delays, primary = "uniform")
  prior <- epidist::epidist_model_prior(retro, NULL)
  expect_true(all(c("perror", "pmissonset") %in% prior$dpar))
})

test_that("rows with no recorded date do not set the observation time", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA, NA)),
    report = as.Date(c("2025-01-03", NA, NA)),
    extracted = as.Date(c("2025-01-05", NA, "2025-03-01"))
  )
  d <- suppressMessages(
    as_epidist_chronodist_model(
      ll, delays,
      obs_time = "extracted", max_delay = 30, primary = "uniform"
    )
  )
  expect_identical(nrow(d), 1L)
  expect_identical(
    as.integer(attr(d, "obs_time")), as.integer(as.Date("2025-01-05"))
  )
  expect_identical(d$cd_win[1], 5L + 30L)
})

test_that("the default date_min keeps the full root support", {
  # The only recorded date of the first person is a depth-2 leaf on the
  # earliest day, so their root can fall up to 2 * (max_delay - 1) days
  # before it. The default window must not cut that off.
  toy <- toy_structure()
  D <- 5L
  ll <- data.frame(
    onset = as.Date(c(NA, "2025-01-03")),
    report = as.Date(c(NA, "2025-01-05")),
    hosp = as.Date(c(NA, "2025-01-04")),
    death = as.Date(c("2025-01-01", NA))
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-10"), max_delay = D, primary = "uniform"
  )
  expect_identical(
    as.numeric(attr(data, "date_min")),
    as.numeric(as.Date("2025-01-01")) - 2 * D
  )
  expect_lte(data$cd_tref[1], -2L * (D - 1L))
  dates <- unlist(data[1, paste0("cd_d", 1:4)])
  dates[dates == .cd_missing_date] <- NA
  pars <- toy_pars(D)
  up <- .cd_upward(
    dates, 1L, data$cd_tobs[1], data$cd_tref[1], data$cd_win[1], pars,
    toy$st, D
  )
  root <- up$bel[[up$order[1]]]
  expect_true(all(root[, up$grid >= -2L * (D - 1L) & up$grid <= 0L] > 0))
  for (s in 1:2) {
    expect_equal(
      up$loglik[s],
      brute_loglik(
        dates, 1L, data$cd_tobs[1], data$cd_tref[1], data$cd_win[1], pars,
        toy$st, D,
        s = s
      ),
      tolerance = 1e-10
    )
  }
})

test_that("the default root prior is a smooth curve", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", "2025-01-02")),
    report = as.Date(c("2025-01-03", "2025-01-05"))
  )
  d <- as_epidist_chronodist_model(ll, delays, max_delay = 5)
  expect_identical(attr(d, "primary"), "curve")
  expect_true(.cd_smooth_curve(d))
})
