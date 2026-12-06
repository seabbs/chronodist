skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

# The grid likelihood, with the CDFs built from the pmfs as the lpmf does.
stan_ll <- function(fns, dates, g, tobs, tref, win, pmf, ...) {
  return(fns$chronodist_ll(
    dates, g, tobs, tref, win, pmf, lapply(pmf, cumsum), ...
  ))
}

# The closed-form row and pathway indices the lpmf takes, as its named
# arguments. Rows built by hand need not have a root window that ends at
# their observation time, which looking up the late roots assumes, so they
# sum every root.
idx_args <- function(dates, g, tobs, st, D, n_k) {
  ix <- .cd_row_index(dates, g, tobs, st, D, n_k, split = FALSE)
  return(c(stan_index(ix), stan_kids(st)))
}

# Rows `1:n` as one stratum using every pathway and building each of `n_k`
# delays, as the lpmf's named arguments.
one_stratum <- function(n, n_g, n_k) {
  return(list(
    srange = list(c(1L, n)), spaths = list(rep(1L, n_g)),
    spmf = list(rep(1L, n_k))
  ))
}

test_that("the Stan likelihood matches the R likelihood", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )
  fns <- compile_cd_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, n = 1)
    for (case in names(toy_cases())) {
      x <- toy_cases()[[case]]
      dates <- x$dates[match(toy$st$events, ev)]
      tobs <- if (rt) x$tobs else .cd_inf_time
      up <- .cd_upward(
        dates, 1L, tobs, 0L, 1L, pars, toy$st, D
      )
      sd <- dates
      sd[is.na(sd)] <- .cd_missing_date
      ll_stan <- stan_ll(
        fns,
        sd, 1L, tobs, 0L, 1L,
        lapply(pars$pmf, function(m) m[1, ]),
        pars$perror, rep(pars$pmiss, 4), 0, 0L, numeric(1),
        rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
        rows(toy$st$order),
        toy$st$depth, D, 0L
      )
      expect_equal(ll_stan, up$loglik + up$lnorm,
        tolerance = 1e-10,
        label = paste(case, rt)
      )
    }
  }
})

test_that("the generated lpmf builds the same delay pmfs as R", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )
  fns <- compile_cd_functions(data)
  pars <- toy_pars(D, n = 1)
  x <- toy_cases()$all_observed
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- .cd_upward(dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D)
  two <- rbind(dates, dates)
  dp <- list(
    mu = 0.8, sigma = 0.5, muoh = 2, shapeoh = 2, muhd = 2.5,
    shapehd = 1.5, perror = pars$perror, pmiss = pars$pmiss
  )
  lpmf_args <- cd_lpmf_args(
    data, dp,
    dates = two, strata = one_stratum(2L, nrow(toy$st$active), 3L),
    index = idx_args(two, c(1L, 1L), rep(x$tobs, 2), toy$st, D, 3L),
    y = c(4L, 4L), g = c(1L, 1L), tobs = rep(x$tobs, 2), tref = c(0L, 0L),
    win = c(1L, 1L), stratum = c(1L, 1L), w = c(1, 2), entry = 0L
  )
  lp <- do.call(fns$chronodist_lpmf, lpmf_args)
  # two rows with weights 1 and 2 give three times one individual
  up$loglik <- 3 * up$loglik
  expect_equal(lp, up$loglik, tolerance = 1e-6)
  # with hospital admission as the entry event
  entry <- match("hosp", toy$st$events)
  up <- .cd_upward(
    dates, 1L, x$tobs, 0L, 10L, pars, toy$st, D,
    entry = entry
  )
  lpmf_args$win <- c(10L, 10L)
  lpmf_args$entry <- entry
  lp <- do.call(fns$chronodist_lpmf, lpmf_args)
  expect_equal(lp, 3 * up$loglik, tolerance = 1e-6)
})

test_that("the generated lpmf passes gengamma parameters as R does", {
  skip_if_not_installed("flexsurv")
  delays <- with_families(chronodist_delays("onset", "report"), "gengamma")
  st <- .cd_delay_structure(delays)
  D <- 8L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03")
  )
  data <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-03"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )
  fns <- compile_cd_functions(data)
  mu <- 1
  sigma <- 0.5
  Q <- 0.7
  pars <- list(
    pmf = list(.cd_pmf("gengamma", list(mu, sigma, Q), D)),
    perror = 0.1, pmiss = 0.2
  )
  dates <- c(0L, 2L)[match(st$events, c("onset", "report"))]
  up <- .cd_upward(dates, 1L, 10L, 0L, 11L, pars, st, D)
  dp <- list(mu, sigma, Q, pars$perror, pars$pmiss)
  names(dp) <- .cd_dpar_spec(data)$dpars
  lp <- do.call(fns$chronodist_lpmf, cd_lpmf_args(
    data, dp,
    dates = matrix(dates, 1), strata = one_stratum(1L, nrow(st$active), 1L),
    index = idx_args(matrix(dates, 1), 1L, 10L, st, D, 1L),
    y = 1L, g = 1L, tobs = 10L, tref = 0L, win = 11L, stratum = 1L, w = 1
  ))
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})

test_that("log_lik sums to the Stan lpmf of the data", {
  toy <- toy_structure()
  D <- 6L
  for (entry in list(NULL, "hosp")) {
    data <- as_epidist_chronodist_model(
      toy_linelist(), toy$delays,
      max_delay = D, entry = entry,
      obs_time = as.Date("2025-01-10"), primary = "uniform",
      pmiss_by_event = FALSE
    )
    data$n <- c(1, 3, 2)
    fns <- compile_cd_functions(data)
    dp <- toy_dpars(n = 1)
    prep <- mock_prep(data, dp)
    ll <- vapply(
      seq_len(nrow(data)), prep$family$log_lik, numeric(1),
      prep = prep
    )
    lp <- do.call(fns$chronodist_lpmf, cd_lpmf_args(data, dp))
    expect_equal(sum(ll), lp, tolerance = 1e-6, label = toString(entry))
  }
})

test_that("strata keep per-row observation times apart", {
  # Each row's normaliser depends on its own window, so rows with different
  # observation times must not share a stratum.
  toy <- toy_structure()
  D <- 6L
  ll <- toy_linelist()
  ll$obs <- as.Date(c("2025-01-08", "2025-01-10", "2025-01-12"))
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    max_delay = D, obs_time = "obs", primary = "uniform",
    pmiss_by_event = FALSE
  )
  fam <- epidist::epidist_family(data, delays_family(toy$delays))
  form <- epidist::epidist_formula(data, fam, mu ~ 1)
  agg <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  fns <- compile_cd_functions(agg)
  dp <- toy_dpars(n = 1)
  prep <- mock_prep(agg, dp)
  ll_r <- vapply(
    seq_len(nrow(agg)), prep$family$log_lik, numeric(1),
    prep = prep
  )
  lp <- do.call(fns$chronodist_lpmf, cd_lpmf_args(agg, dp))
  expect_equal(lp, sum(ll_r), tolerance = 1e-6)
})

test_that("the Stan likelihood matches R on deep trees and wide grids", {
  # A chain of inner nodes and dates far apart, so most of each grid is
  # away from any recorded date and only the message baselines apply there.
  delays <- with_families(
    chronodist_delays(
      from = c("onset", "onset", "hosp", "icu"),
      to = c("report", "hosp", "icu", "death"),
      name = c("a", "oh", "hi", "id")
    ),
    chronodist_family("lognormal", oh = "gamma", hi = "weibull")
  )
  st <- .cd_delay_structure(delays)
  D <- 12L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), icu = as.Date(NA), death = as.Date(NA)
  )
  fns <- compile_cd_functions(as_epidist_chronodist_model(
    ll, delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  ))
  pmf <- list(
    .cd_pmf("lognormal", list(0.8, 0.5), D),
    .cd_pmf("gamma", list(2, 1), D),
    .cd_pmf("weibull", list(1.5, 4), D),
    .cd_pmf("lognormal", list(1.2, 0.6), D)
  )
  ev <- c("onset", "report", "hosp", "icu", "death")
  cases <- list(
    all = c(0L, 3L, 4L, 8L, 15L),
    icu_inner_only = c(0L, 40L, NA, 10L, 18L),
    no_inner = c(0L, 2L, NA, NA, 30L),
    death_only = c(NA, NA, NA, NA, 0L),
    hosp_only = c(NA, 1L, 0L, NA, NA),
    far_error = c(0L, 60L, 2L, NA, NA)
  )
  # The root window starts well before every record and the observation
  # time is near the records, far past them or infinite, so wrong dates
  # put the root far from the records.
  for (rt in c(TRUE, FALSE)) {
    for (growth in c(FALSE, TRUE)) {
      pars <- list(
        pmf = pmf, perror = 0.1, pmiss = 0.2,
        pgrowth = if (growth) 0.05 else NULL
      )
      for (case in names(cases)) {
        dates <- cases[[case]][match(st$events, ev)]
        for (late in c(3L, 50L)) {
          tobs <- max(dates, na.rm = TRUE) + late
          start <- -3L * D
          win <- tobs - start + 1L
          tref <- start
          t_ev <- if (rt) tobs else .cd_inf_time
          up <- .cd_upward(dates, 1L, t_ev, tref, win, pars, st, D)
          sd <- dates
          sd[is.na(sd)] <- .cd_missing_date
          ll_stan <- stan_ll(
            fns,
            sd, 1L, t_ev, tref, win, lapply(pmf, function(m) m[1, ]),
            pars$perror, rep(pars$pmiss, length(st$events)),
            if (growth) pars$pgrowth else 0,
            as.integer(growth), numeric(1),
            rows(st$active), rows(st$parent), rows(st$pdelay),
            rows(st$order), st$depth, D, 0L
          )
          expect_equal(ll_stan, up$loglik + up$lnorm,
            tolerance = 1e-10,
            label = paste(case, rt, growth, late)
          )
        }
      }
    }
  }
})

test_that("the Stan likelihood matches R with per-event missingness", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )
  fns <- compile_cd_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  pars <- toy_pars(D, n = 1)
  pars$pmiss <- toy_pmiss_event(1)[, match(toy$st$events, ev), drop = FALSE]
  for (case in names(toy_cases())) {
    x <- toy_cases()[[case]]
    dates <- x$dates[match(toy$st$events, ev)]
    up <- .cd_upward(
      dates, 1L, x$tobs, 0L, 1L, pars, toy$st, D
    )
    sd <- dates
    sd[is.na(sd)] <- .cd_missing_date
    ll_stan <- stan_ll(
      fns,
      sd, 1L, x$tobs, 0L, 1L,
      lapply(pars$pmf, function(m) m[1, ]),
      pars$perror, pars$pmiss[1, ], 0, 0L, numeric(1),
      rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
      rows(toy$st$order),
      toy$st$depth, D, 0L
    )
    expect_equal(ll_stan, up$loglik + up$lnorm,
      tolerance = 1e-10, label = case
    )
  }
})

test_that("the Stan likelihood matches R with an entry event", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )
  fns <- compile_cd_functions(data)
  win <- 15L
  ev <- c("onset", "report", "hosp", "death")
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, n = 1, growth = growth)
    pg <- if (growth) pars$pgrowth else 0
    for (entry in match(c("hosp", "report", "death"), toy$st$events)) {
      lnorm <- fns$chronodist_cond_lnorm(
        lapply(pars$pmf, function(m) m[1, ]), toy$st$parent[1, ],
        toy$st$pdelay[1, ], toy$st$order[1, ], entry, toy$st$depth[1], win,
        pg, as.integer(growth), numeric(1), rep(pars$pmiss, 4), D
      )
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        up <- .cd_upward(
          dates, 1L, x$tobs, x$tobs, win, pars, toy$st, D,
          entry = entry
        )
        sd <- dates
        sd[is.na(sd)] <- .cd_missing_date
        ll_stan <- stan_ll(
          fns,
          sd, 1L, x$tobs, x$tobs, win,
          lapply(pars$pmf, function(m) m[1, ]),
          pars$perror, rep(pars$pmiss, 4), pg, as.integer(growth),
          numeric(1), rows(toy$st$active), rows(toy$st$parent),
          rows(toy$st$pdelay),
          rows(toy$st$order),
          toy$st$depth, D, entry
        )
        expect_equal(ll_stan - lnorm, up$loglik,
          tolerance = 1e-10,
          label = paste(case, entry, growth)
        )
      }
    }
  }
})

# The Ebola structure: four gamma delays shared across four pathways.
ebola_delays <- function() {
  hosp <- c("hospitalised-alive", "hospitalised-dead")
  delays <- chronodist_delays(
    from = c("onset", "onset", "hospitalisation", "onset"),
    to = c(
      "case_report", "hospitalisation", "outcome_report", "outcome_report"
    ),
    pathway = list(
      c("community-alive", "community-dead", hosp), hosp, hosp,
      "community-dead"
    ),
    name = c("report", "hosp", "outcome", "death")
  )
  return(with_families(delays, Gamma(link = "log")))
}

# Gamma (mean, shape) pairs drawn as initial values that put rounding error
# into the upper tail of the primarycensored log CDF at D = 60.
tail_pars <- list(
  c(1.34, 5.92), c(0.391, 0.303), c(0.48, 1.08), c(2.11, 2.94),
  c(0.36, 0.201), c(7, 2)
)

# One community case of the Ebola structure.
ebola_one <- function() {
  ll <- data.frame(
    stringsAsFactors = FALSE,
    pathway = "community-alive", onset = as.Date("2025-01-01"),
    case_report = as.Date("2025-01-03"), hospitalisation = as.Date(NA),
    outcome_report = as.Date(NA)
  )
  return(as_epidist_chronodist_model(
    ll, ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2025-01-03"), max_delay = 60,
    primary = "uniform",
    pmiss_by_event = FALSE
  ))
}

ebola_fns <- function() {
  return(compile_cd_functions(ebola_one()))
}

test_that("Stan delay pmfs are finite and match R in the upper tail", {
  fns <- ebola_fns()
  D <- 60L
  id <- primarycensored::pcd_stan_dist_id("gamma")
  for (p in tail_pars) {
    pmf <- fns$chronodist_delay_pmf(
      D, id, c(p[2], p[2] / p[1]), 1L, numeric(0)
    )
    expect_true(all(is.finite(pmf)), label = toString(p))
    expect_equal(pmf, .cd_pmf("gamma", list(p[1], p[2]), D)[1, ],
      tolerance = 1e-8, label = toString(p)
    )
  }
})

test_that("Stan delay pmfs match primarycensored far into the tail", {
  # Delays whose upper tail gave NaN in primarycensored's sone pmf (#126).
  fns <- ebola_fns()
  D <- 60L
  cases <- list(
    list(
      dist = "gamma", params = c(30, 3), pdist = stats::pgamma,
      args = list(shape = 30, rate = 3)
    ),
    list(
      dist = "weibull", params = c(1.5, 5), pdist = stats::pweibull,
      args = list(shape = 1.5, scale = 5)
    )
  )
  for (x in cases) {
    pmf <- fns$chronodist_delay_pmf(
      D, primarycensored::pcd_stan_dist_id(x$dist), x$params, 1L, numeric(0)
    )
    expect_true(all(is.finite(pmf)), label = x$dist)
    ref <- do.call(primarycensored::dpcens, c(
      list(x = 0:(D - 1), pdist = x$pdist, pwindow = 1, swindow = 1, D = D),
      x$args
    ))
    expect_equal(pmf, ref, tolerance = 1e-8, label = x$dist)
  }
})

test_that("the model defines the primarycensored functions it uses", {
  # primarycensored can declare some functions for a C++ header instead.
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-03")
  )
  data <- as_epidist_chronodist_model(
    ll, delays,
    primary = "uniform", pmiss_by_event = FALSE
  )
  code <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_stancode
  )
  defs <- c(
    "real primarycensored_uniform_lcdf",
    "vector primarycensored_uniform_lcdf_vectorized"
  )
  for (f in defs) {
    expect_match(code, paste0(f, "\\([^;{]*\\)\\s*\\{"), label = f)
  }
})

test_that("the Stan lpmf is finite with a pmf tail that rounds badly", {
  # One community case, onset then report, at the first initial values that
  # gave a NaN log density for the Ebola model.
  fns <- ebola_fns()
  delays <- ebola_delays()
  st <- .cd_delay_structure(delays)
  D <- 60L
  dates <- c(
    case_report = 3L, hospitalisation = NA, onset = 0L,
    outcome_report = NA
  )[st$events]
  g <- match("community-alive", st$pathways)
  tobs <- 10L
  mu <- c(1.34, 1.68, 2.11, 2.39)
  shape <- c(5.92, 0.308, 2.94, 7.15)
  pars <- list(
    pmf = lapply(1:4, function(k) {
      return(.cd_pmf("gamma", list(mu[k], shape[k]), D))
    }),
    perror = 0.382, pmiss = 0.752
  )
  up <- .cd_upward(dates, g, tobs, 0L, 1L, pars, st, D)
  sd <- dates
  sd[is.na(sd)] <- .cd_missing_date
  one <- ebola_one()
  dp <- c(as.list(rbind(mu, shape)), pars$perror, pars$pmiss)
  names(dp) <- .cd_dpar_spec(one)$dpars
  lp <- do.call(fns$chronodist_lpmf, cd_lpmf_args(
    one, dp,
    dates = matrix(sd, 1), strata = one_stratum(1L, nrow(st$active), 4L),
    index = idx_args(matrix(sd, 1), g, tobs, st, D, 4L),
    y = 2L, g = g, tobs = tobs, tref = 0L, win = 1L, stratum = 1L, w = 1
  ))
  expect_true(is.finite(lp))
  expect_equal(lp, up$loglik, tolerance = 1e-6)
})

test_that("every row of an Ebola-like line list has a finite likelihood", {
  fns <- ebola_fns()
  delays <- ebola_delays()
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  ll <- data.frame(
    stringsAsFactors = FALSE,
    pathway = rep(
      c(
        "community-alive", "community-dead", "hospitalised-alive",
        "hospitalised-dead"
      ),
      each = 4
    ),
    onset = d(c(0, NA, 5, 40, 0, 2, NA, 10, 0, 3, NA, 1, 0, 6, NA, 44)),
    case_report = d(c(4, 3, 2, NA, NA, 5, 8, 10, 3, NA, 0, 2, 2, 9, NA, NA)),
    hospitalisation = d(c(
      NA, NA, NA, NA, NA, NA, NA, NA, 4, 5, NA, 30, 3, NA, 1, 45
    )),
    outcome_report = d(c(
      NA, NA, NA, NA, 9, NA, 70, 12, 20, NA, 6, NA, 11, 40, 2, NA
    ))
  )
  ll$outcome_report[ll$pathway == "community-alive"] <- as.Date(NA)
  D <- 60L
  id <- primarycensored::pcd_stan_dist_id("gamma")
  for (rt in c(TRUE, FALSE)) {
    cd_data <- as_epidist_chronodist_model(
      ll, delays,
      pathway = "pathway", obs_time = if (rt) d(75) else Inf, max_delay = D,
      primary = "uniform",
      pmiss_by_event = FALSE
    )
    st <- attr(cd_data, "structure")
    dcols <- paste0("cd_d", seq_along(st$events))
    for (p in tail_pars) {
      pmf <- lapply(1:4, function(k) {
        return(fns$chronodist_delay_pmf(
          D, id, c(p[2], p[2] / p[1]), 1L, numeric(0)
        ))
      })
      ll_stan <- vapply(seq_len(nrow(cd_data)), function(i) {
        return(stan_ll(
          fns,
          as.integer(unlist(cd_data[i, dcols])), cd_data$cd_pathway[i],
          cd_data$cd_tobs[i], 0L, 1L, pmf, 0.1,
          rep(0.2, length(st$events)), 0, 0L, numeric(1),
          rows(st$active), rows(st$parent), rows(st$pdelay),
          rows(st$order), st$depth, D, 0L
        ))
      }, numeric(1))
      expect_true(all(is.finite(ll_stan)), label = paste(toString(p), rt))
    }
  }
})

# Interleaved rows in three strata, each with its own parameters and
# pathways, so each stratum builds only the delays its pathways use.
strata_linelist <- function() {
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  return(data.frame(
    stringsAsFactors = FALSE,
    pathway = c(
      "hospitalised-dead", "community-alive", "hospitalised-dead",
      "community-dead", "community-alive"
    ),
    onset = d(c(0, 0, 3, 1, NA)),
    case_report = d(c(2, 4, NA, 5, 7)),
    hospitalisation = d(c(3, NA, 6, NA, NA)),
    outcome_report = d(c(11, NA, 20, 9, NA))
  ))
}

# The Ebola lpmf compiled with an exponential growth primary.
ebola_growth_fns <- function() {
  return(compile_cd_functions(as_epidist_chronodist_model(
    strata_linelist()[2, ], ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-08-20"), max_delay = 60,
    primary = "expgrowth",
    pmiss_by_event = FALSE
  )))
}

# The Stan lpmf of `cd_data` in the strata `stratum`, and the weighted sum
# of the R likelihood of each row. Parameters are by stratum (rows) and
# delay (columns). With `poison`, the Stan call gets an invalid shape and an
# extreme mean for every delay a stratum's pathways do not use. With
# `stan_pmf`, the R likelihood uses the delay pmfs Stan builds. `spmf`
# gives the pmf of each delay (columns) in each stratum (rows). Strata with
# the same pmf share it, so the R likelihood takes each delay's parameters
# from the first stratum with its pmf while Stan is given each stratum's.
strata_lpmf <- function(fns, cd_data, stratum, w, mu, shape, perror, pmiss,
                        pgrowth = NULL, entry = 0L, poison = FALSE,
                        stan_pmf = FALSE, slices = NULL, spmf = NULL,
                        near_only = FALSE) {
  st <- attr(cd_data, "structure")
  max_d <- attr(cd_data, "max_delay")
  dcols <- paste0("cd_d", seq_along(st$events))
  # The stratum whose parameters build each stratum's pmf of each delay.
  owner <- matrix(seq_len(nrow(mu)), nrow(mu), 4)
  if (!is.null(spmf)) {
    owner <- apply(spmf, 2, function(id) match(id, id))
  }
  expected <- sum(vapply(seq_len(nrow(cd_data)), function(i) {
    s <- stratum[i]
    pars <- list(
      pmf = lapply(1:4, function(k) {
        s <- owner[s, k]
        if (stan_pmf) {
          return(matrix(stan_gamma_pmf(
            fns, mu[s, k], shape[s, k], max_d,
            if (is.null(pgrowth)) NULL else pgrowth[s]
          ), 1))
        }
        return(.cd_pmf(
          "gamma", list(mu[s, k], shape[s, k]), max_d,
          pgrowth = if (is.null(pgrowth)) NULL else pgrowth[s]
        ))
      }),
      perror = perror[s], pmiss = pmiss[s],
      pgrowth = if (is.null(pgrowth)) NULL else pgrowth[s]
    )
    dates <- as.integer(unlist(cd_data[i, dcols]))
    dates[dates == .cd_missing_date] <- NA
    up <- .cd_upward(
      dates, cd_data$cd_pathway[i], cd_data$cd_tobs[i], cd_data$cd_tref[i],
      cd_data$cd_win[i], pars, st, max_d,
      entry = entry
    )
    return(w[i] * up$loglik)
  }, numeric(1)))
  if (poison) {
    for (s in unique(stratum)) {
      g <- unique(cd_data$cd_pathway[stratum == s])
      used <- unique(st$pdelay[g, ][st$pdelay[g, ] > 0])
      unused <- setdiff(1:4, used)
      mu[s, unused] <- 1e6
      shape[s, unused] <- 0
    }
  }
  by_row <- function(x) {
    return(x[stratum])
  }
  dp <- c(
    lapply(as.vector(rbind(1:4, 5:8)), function(j) {
      return(by_row(cbind(mu, shape)[, j]))
    }),
    list(by_row(perror), by_row(pmiss)),
    if (!is.null(pgrowth)) list(by_row(pgrowth))
  )
  # Named from the parameters given, as `fns` need not be compiled for the
  # primary of `cd_data`.
  names(dp) <- c(
    unlist(.cd_delay_dpars(attr(cd_data, "delays"))), "perror", "pmiss",
    if (!is.null(pgrowth)) "pgrowth"
  )
  sdata <- cd_data
  sdata$cd_stratum <- stratum
  srow <- match(sort(unique(stratum)), stratum)
  if (is.null(spmf)) spmf <- matrix(seq_along(srow), length(srow), 4)
  attr(sdata, "cd_srow") <- srow
  attr(sdata, "cd_spmf") <- spmf
  lpmf_args <- cd_lpmf_args(
    sdata, dp,
    index = data_idx_args(cd_data, near_only), w = w, entry = entry
  )
  # Arguments by row. The rest the lpmf takes whole, as brms passes it with
  # and without threading.
  by_rows <- c(
    "y", names(dp), "g", "tobs", "tref", "win",
    paste0("d", seq_along(st$events)), "stratum", "w"
  )
  # The rows `i` alone, as a `reduce_sum` slice starting at row `min(i)`.
  slice_lpmf <- function(i) {
    sl <- lpmf_args
    sl[by_rows] <- lapply(lpmf_args[by_rows], `[`, i)
    sl$start <- min(i)
    return(do.call(fns$chronodist_lpmf, sl))
  }
  if (is.null(slices)) slices <- list(seq_len(nrow(cd_data)))
  lp <- sum(vapply(slices, slice_lpmf, numeric(1)))
  return(c(lp = lp, expected = expected))
}

# The gamma delay pmf the generated lpmf builds, with a uniform primary or
# one growing at rate `pgrowth`.
stan_gamma_pmf <- function(fns, mu, shape, D, pgrowth = NULL) {
  growth <- !is.null(pgrowth)
  return(fns$chronodist_delay_pmf(
    D, primarycensored::pcd_stan_dist_id("gamma"), c(shape, shape / mu),
    if (growth) 2L else 1L, if (growth) pgrowth else numeric(0)
  ))
}

strata_pars <- function() {
  return(list(
    stratum = c(1L, 1L, 2L, 2L, 3L), w = c(1, 2, 1, 3, 1),
    mu = rbind(c(1.2, 1.5, 2.1, 2.4), c(1.4, 1.6, 2, 2.2), c(1.1, 1.7, 2.3, 2)),
    shape = rbind(c(3, 2, 2.5, 4), c(5, 1.5, 2, 3), c(2, 3, 1.5, 6)),
    perror = c(0.05, 0.1, 0.2), pmiss = c(0.2, 0.3, 0.1)
  ))
}

test_that("the lpmf matches R with strata of different pathways", {
  cd_data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform",
    pmiss_by_event = FALSE
  )
  p <- strata_pars()
  out <- strata_lpmf(
    ebola_fns(), cd_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
  # Delays no row of a stratum uses are not built, so even parameters that
  # are invalid for them leave the lpmf unchanged.
  poisoned <- strata_lpmf(
    ebola_fns(), cd_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss,
    poison = TRUE
  )
  expect_identical(poisoned[["lp"]], out[["lp"]])
})

test_that("threaded slices of the lpmf sum to the whole", {
  cd_data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    pmiss_by_event = FALSE
  )
  p <- strata_pars()
  whole <- strata_lpmf(
    ebola_fns(), cd_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss
  )
  # Slices that cut across strata, so each looks up its rows' indices from
  # its own start.
  for (slices in list(list(1:2, 3:5), list(1, 2:3, 4, 5))) {
    sliced <- strata_lpmf(
      ebola_fns(), cd_data, p$stratum, p$w, p$mu, p$shape, p$perror,
      p$pmiss,
      slices = slices
    )
    expect_equal(sliced[["lp"]], whole[["lp"]], tolerance = 1e-12)
  }
})

test_that("strata build each delay pmf only when it changes", {
  cd_data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    primary = "uniform",
    pmiss_by_event = FALSE
  )
  p <- strata_pars()
  # A hospital stratum, a community one with its own onset to report delay
  # and a mixed one that shares that delay with the second and the hospital
  # delays with the first. Stan is given other parameters for every shared
  # pmf, so it must reuse the pmfs, pairs and tables it has already built.
  stratum <- c(1L, 2L, 3L, 3L, 3L)
  spmf <- rbind(c(1L, 1L, 1L, 1L), c(2L, 1L, 1L, 1L), c(2L, 1L, 1L, 2L))
  out <- strata_lpmf(
    ebola_fns(), cd_data, stratum, p$w, p$mu, p$shape, p$perror, p$pmiss,
    spmf = spmf
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
  # Each slice builds its own pmfs, so with the same parameters for each
  # shared pmf, as brms gives, slices sum to the whole.
  owner <- apply(spmf, 2, function(id) match(id, id))
  mu <- shape <- p$mu
  for (k in 1:4) {
    mu[, k] <- p$mu[owner[, k], k]
    shape[, k] <- p$shape[owner[, k], k]
  }
  for (slices in list(list(1:2, 3:5), list(1, 2:3, 4:5))) {
    sliced <- strata_lpmf(
      ebola_fns(), cd_data, stratum, p$w, mu, shape, p$perror, p$pmiss,
      slices = slices, spmf = spmf
    )
    expect_equal(sliced[["lp"]], out[["lp"]], tolerance = 1e-12)
  }
})

test_that("the lpmf matches R with strata and an entry event", {
  cd_data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    entry = "case_report", primary = "uniform",
    pmiss_by_event = FALSE
  )
  p <- strata_pars()
  out <- strata_lpmf(
    ebola_fns(), cd_data, p$stratum, p$w, p$mu, p$shape, p$perror, p$pmiss,
    entry = .cd_entry_index(attr(cd_data, "entry"), attr(cd_data, "structure"))
  )
  expect_gt(
    .cd_entry_index(attr(cd_data, "entry"), attr(cd_data, "structure")), 0L
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
})

test_that("the lpmf matches R with strata and exponential growth", {
  cd_data <- as_epidist_chronodist_model(
    strata_linelist(), ebola_delays(),
    pathway = "pathway", obs_time = as.Date("2014-09-10"), max_delay = 60,
    primary = "expgrowth",
    pmiss_by_event = FALSE
  )
  p <- strata_pars()
  pgrowth <- c(0.05, -0.1, 0.02)
  # With growth primarycensored builds the Stan delay pmfs by solving an
  # ODE at its default tolerances, so they differ from the R pmfs by up to
  # about 1e-5 relative. That alone moves the lpmf by about 2e-9, so the
  # likelihood is compared given the same pmfs.
  out <- strata_lpmf(
    ebola_growth_fns(), cd_data, p$stratum, p$w, p$mu, p$shape, p$perror,
    p$pmiss,
    pgrowth = pgrowth, stan_pmf = TRUE
  )
  expect_equal(out[["lp"]], out[["expected"]], tolerance = 1e-10)
  for (s in seq_along(pgrowth)) {
    for (k in 1:4) {
      expect_equal(
        stan_gamma_pmf(
          ebola_growth_fns(), p$mu[s, k], p$shape[s, k], 60L, pgrowth[s]
        ),
        as.vector(.cd_pmf(
          "gamma", list(p$mu[s, k], p$shape[s, k]), 60L,
          pgrowth = pgrowth[s]
        )),
        tolerance = 1e-4, label = paste(s, k)
      )
    }
  }
  # The strata themselves change nothing: one stratum per row gives the
  # same lpmf.
  s <- p$stratum
  alone <- strata_lpmf(
    ebola_growth_fns(), cd_data, seq_along(s), p$w, p$mu[s, ], p$shape[s, ],
    p$perror[s], p$pmiss[s],
    pgrowth = pgrowth[s]
  )
  expect_equal(out[["lp"]], alone[["lp"]], tolerance = 1e-12)
})

test_that("far rows take a fast path with the same lpmf", {
  d <- function(x) {
    return(as.Date("2014-08-01") + x)
  }
  ll <- strata_linelist()
  # Two rows far before their observation time, one without one and two
  # near it.
  ll$obs <- c(d(200), d(30), Inf, d(300), d(10))
  p <- strata_pars()
  s <- p$stratum
  first <- d(0)
  for (primary in c("uniform", "expgrowth", "late start")) {
    cd_data <- as_epidist_chronodist_model(
      ll, ebola_delays(),
      pathway = "pathway", obs_time = "obs", max_delay = 60,
      primary = if (primary == "late start") "uniform" else primary,
      date_min = if (primary == "late start") as.Date(first),
      pmiss_by_event = FALSE
    )
    ix <- .cd_data_index(cd_data)
    expect_identical(ix$far > 0L, c(TRUE, FALSE, TRUE, TRUE, FALSE))
    expect_identical(ix$late > 0L, !.cd_is_inf(cd_data$cd_tobs))
    growth <- primary == "expgrowth"
    fns <- if (growth) ebola_growth_fns() else ebola_fns()
    pgrowth <- if (growth) c(0.05, -0.1, 0.02)[s]
    # One stratum per row, as each row has its own root window.
    args <- list(
      fns, cd_data, seq_along(s), p$w, p$mu[s, ], p$shape[s, ],
      p$perror[s], p$pmiss[s],
      pgrowth = pgrowth, stan_pmf = growth
    )
    fast <- do.call(strata_lpmf, args)
    full <- do.call(strata_lpmf, c(args, list(near_only = TRUE)))
    expect_equal(fast[["lp"]], full[["lp"]], tolerance = 1e-8)
    expect_equal(fast[["lp"]], fast[["expected"]], tolerance = 1e-8)
  }
})

# The closed-form tables of a stratum built from scratch, as the lpmf builds
# them for the first stratum of a slice.
fresh_tables <- function(fns, pmf, conv, tb, rho, D, used, pp) {
  n_t <- nrow(tb$lags) + nrow(tb$tails)
  n_out <- max(4 * D - 3, 2 * length(pmf) + 2 * length(conv))
  todo <- fns$chronodist_tables_todo(
    rows(tb$lags), rows(tb$tails), used, rows(pp$pairs),
    rep(1L, length(pmf)), rep(0L, n_t)
  )
  return(fns$chronodist_tables(
    rep(list(rep(0, n_out)), n_t + 1), todo, pmf, lapply(pmf, cumsum), conv,
    lapply(conv, cumsum), rows(tb$lags), rows(tb$tails), rho, D, used,
    rows(pp$pairs)
  ))
}

test_that("tables of unused delays are zero and the rest are unchanged", {
  fns <- ebola_fns()
  st <- .cd_delay_structure(ebola_delays())
  D <- 60L
  pp <- .cd_pairs(st)
  tb <- .cd_tables(st, 4L, TRUE, pp)
  K <- 4L
  P <- nrow(pp$pairs)
  pmf <- lapply(1:4, function(k) {
    return(.cd_pmf("gamma", list(1 + k / 4, 1 + k), D)[1, ])
  })
  conv <- lapply(seq_len(P), function(p) {
    return(as.vector(.cd_conv_pmf(
      matrix(pmf[[pp$pairs[p, 1]]], nrow = 1),
      matrix(pmf[[pp$pairs[p, 2]]], nrow = 1)
    )))
  })
  tabs <- function(used) {
    return(fresh_tables(fns, pmf, conv, tb, 0.03, D, used, pp))
  }
  basis_used <- function(b, used) {
    if (b == 0) {
      return(TRUE)
    }
    if (b <= 2 * K) {
      return(used[(b - 1) %% K + 1] == 1L)
    }
    p <- (b - 2 * K - 1) %% P + 1
    return(all(used[pp$pairs[p, ]] == 1L))
  }
  full <- tabs(rep(1L, K))
  for (used in list(c(1L, 0L, 0L, 0L), c(1L, 1L, 1L, 0L), c(0L, 1L, 0L, 1L))) {
    part <- tabs(used)
    combos <- rbind(tb$lags, tb$tails)
    for (l in seq_len(nrow(combos))) {
      keep <- basis_used(combos[l, 1], used) && basis_used(combos[l, 2], used)
      expect_equal(
        part[[l]], if (keep) full[[l]] else 0 * full[[l]],
        tolerance = 1e-10, label = paste(toString(used), l)
      )
    }
    mass <- vapply(seq_len(2 * K + 2 * P), basis_used, logical(1), used)
    last <- length(full)
    idx <- seq_len(2 * K + 2 * P)
    expect_equal(
      part[[last]][idx], ifelse(mass, full[[last]][idx], 0),
      tolerance = 1e-10, label = toString(used)
    )
  }
})

test_that("the lpmf has profile blocks only when asked and still parses", {
  toy <- toy_structure()
  data <- as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    max_delay = 6L, obs_time = as.Date("2025-01-10"), primary = "uniform",
    pmiss_by_event = FALSE
  )
  expect_false(grepl("profile(", .cd_stan_lpmf(data), fixed = TRUE))
  code <- .cd_stan_lpmf(data, profile = TRUE)
  for (stage in c("cd_pmf", "cd_pairs", "cd_tables", "cd_lnorm", "cd_rows")) {
    expect_true(
      grepl(sprintf("profile(\"%s\")", stage), code, fixed = TRUE),
      label = stage
    )
  }
  mod <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(cd_functions_code(data, profile = TRUE)),
    compile = FALSE
  )
  expect_true(mod$check_syntax(quiet = TRUE))
})

# The closed-form Stan likelihood of one individual for draw `s` of `pars`,
# with the delay CDFs, pair pmfs and tables built as the lpmf builds them.
# An infinite `tobs` has no truncation. With `fast`, a row far from a finite
# `tobs` takes the fast path the lpmf gives it. Otherwise it takes the full
# path.
stan_closed <- function(fns, dates, g, tobs, tref, win, pars, st, D,
                        entry = 0L, s = 1L, fast = FALSE) {
  inf <- .cd_is_inf(tobs)
  if (inf) tobs <- .cd_inf_time
  growth <- !is.null(pars$pgrowth)
  pp <- .cd_pairs(st)
  tb <- .cd_tables(st, length(pars$pmf), TRUE, pp)
  pmf <- lapply(pars$pmf, function(m) m[s, ])
  conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
    return(as.vector(.cd_conv_pmf(
      pars$pmf[[pp$pairs[p, 1]]][s, , drop = FALSE],
      pars$pmf[[pp$pairs[p, 2]]][s, , drop = FALSE]
    )))
  })
  rho <- if (growth) pars$pgrowth[s] else 0
  tab <- fresh_tables(fns, pmf, conv, tb, rho, D, rep(1L, length(pmf)), pp)
  pm <- if (is.matrix(pars$pmiss)) {
    pars$pmiss[s, ]
  } else {
    rep(pars$pmiss[s], length(dates))
  }
  stan_dates <- dates
  stan_dates[is.na(stan_dates)] <- .cd_missing_date
  far <- .cd_row_far(matrix(stan_dates, 1), g, tobs, st, D)
  if (!fast && !inf) far <- 0L
  rix <- .cd_row_index(
    matrix(stan_dates, 1), g, tobs, st, D, length(pmf), pp,
    far = far, split = fast
  )
  ix <- stan_index(rix)
  kids <- .cd_kids(st)
  cf <- fns$chronodist_cf_kinds(pars$perror[s], pm, win, entry)
  lnorm <- if (growth) fns$chronodist_root_lnorm(rho, win) else log(win)
  # A root curve: its weights and their running sums, as the lpmf builds
  # them once per log density.
  on_curve <- !is.null(pars$lroot)
  wq <- if (on_curve) exp(pars$lroot[s, ]) else 1
  lq <- if (on_curve) as.array(pars$lroot[s, ]) else numeric(1)
  prior <- if (on_curve) 2L else as.integer(growth)
  # A far row with a finite observation time sums its roots up to
  # `depth * (D - 1)` days before it without truncation, and a split near
  # row sums them up to its latest record. Both look the rest up.
  t_ev <- tobs
  tcut <- tobs
  late_tail <- 0
  if (far > 0L) {
    t_ev <- .cd_inf_time
    tcut <- tobs - st$depth[g] * (D - 1L)
  } else if (rix$late > 0L) {
    tcut <- rix$root[1, 2]
  }
  # A split near row looks up the terms of each child's message that pin no
  # recorded date.
  kfree <- list()
  if (rix$late > 0L) {
    ks <- kids$kids[g, kids$kids[g, ] > 0L]
    kfree <- lapply(ks, function(e) {
      return(fns$chronodist_kid_free(
        e, kids$below[g, e], g, rows(pp$index), rows(st$pdelay), ix[[1]], 1L,
        cf, lapply(pmf, cumsum), lapply(conv, cumsum), D
      ))
    })
  }
  if (rix$late > 0L && tobs > tcut) {
    tails <- fns$chronodist_late_tail(
      pmf, st$parent[g, ], st$pdelay[g, ], st$order[g, ], st$active[g, ],
      ix[[1]], 1L, cf, entry, st$depth[g], win, rho, prior, lq, D
    )
    # The lpmf builds the same tail from the unpinned terms.
    r <- st$order[g, 1]
    closed <- fns$chronodist_late_tail_closed(
      kfree, cf[2, ix[[1]][[1]][r]], st$depth[g], win, rho, prior, lq, D
    )
    expect_equal(closed, tails, tolerance = 1e-12)
    late_tail <- tails[tobs - tcut]
  }
  if (far > 0L) kfree <- list()
  return(fns$chronodist_closed_ll(
    stan_dates, g, t_ev, tcut, tref, win, ix[[1]], ix[[2]], ix[[3]],
    ix[[4]], 1L, cf, pmf,
    lapply(pmf, cumsum), conv, lapply(conv, cumsum), tab, rho,
    prior, lnorm, lq, as.array(wq),
    c(0, cumsum(wq)), as.integer(far == 0L), rows(st$order), st$depth,
    rows(kids$kids), rows(kids$below), rows(pp$index), rows(st$pdelay),
    rows(tb$lagid), rows(tb$tailid), late_tail, kfree, D
  ))
}

toy_fns <- function(D = 6L) {
  toy <- toy_structure()
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  return(compile_cd_functions(as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )))
}

test_that("the fast path of far and near rows matches the full path", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(53)
  n_far <- 0L
  n_near <- 0L
  for (i in 1:150) {
    D <- sample(3:6, 1)
    prior <- sample(c("uniform", "expgrowth", "curve"), 1)
    pars <- random_pars(
      D, prior == "expgrowth", stats::runif(1) < 0.5, 4
    )
    x <- random_case(st, D)
    tobs <- max(x$dates, na.rm = TRUE) + sample(0:20, 1)
    # The root window ends at the observation time, as the data build it.
    win <- sample(c(1L, 9L, 20L, 40L), 1)
    tref <- tobs - win + 1L
    if (prior == "curve") pars$lroot <- toy_lroot(win)
    entry <- sample(c(0L, seq_along(st$events)), 1)
    sd <- ifelse(is.na(x$dates), .cd_missing_date, x$dates)
    far <- .cd_row_far(matrix(sd, 1), 1L, tobs, st, D) > 0L
    n_far <- n_far + far
    # A near row with a record before its observation time has late roots.
    n_near <- n_near + (!far && max(x$dates, na.rm = TRUE) < tobs)
    args <- list(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    full <- do.call(stan_closed, args)
    fast <- do.call(stan_closed, c(args, list(fast = TRUE)))
    expect_equal(fast, full, tolerance = 1e-8, label = paste("case", i))
  }
  expect_gt(n_far, 50L)
  expect_gt(n_near, 30L)
})

test_that("the closed-form Stan likelihood matches R on random cases", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(26)
  for (i in 1:150) {
    D <- sample(c(4L, 7L), 1)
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
    expected <- up$loglik[1] + up$lnorm[1]
    ll_stan <- stan_closed(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    # A window that starts after every day the root can take leaves no
    # mass. Stan floors that, as it does any zero likelihood.
    if (expected == -Inf) {
      expect_lt(ll_stan, -600, label = paste(D, i))
      next
    }
    expect_equal(ll_stan, expected, tolerance = 1e-10, label = paste(D, i))
  }
})

test_that("root messages on a run of days match those day by day", {
  # Runs before, across and after the recorded dates and the observation
  # time, so CDF and pmf terms are constant on some and vary on others.
  st <- toy_structure()$st
  fns <- toy_fns()
  kids <- .cd_kids(st)
  pp <- .cd_pairs(st)
  withr::local_seed(3)
  for (i in 1:40) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    pars <- random_pars(D, FALSE, FALSE, 4)
    x <- random_case(st, D)
    pmf <- lapply(pars$pmf, function(m) m[1, ])
    conv <- lapply(seq_len(nrow(pp$pairs)), function(p) {
      return(as.vector(.cd_conv_pmf(
        pars$pmf[[pp$pairs[p, 1]]][1, , drop = FALSE],
        pars$pmf[[pp$pairs[p, 2]]][1, , drop = FALSE]
      )))
    })
    dates <- x$dates
    dates[is.na(dates)] <- .cd_missing_date
    tlim <- if (rt) x$tobs else .cd_inf_time
    ix <- stan_index(.cd_row_index(
      matrix(dates, 1), 1L, tlim, st, D, length(pmf), pp,
      far = as.integer(!rt)
    ))
    cf <- fns$chronodist_cf_kinds(
      pars$perror[1], rep(pars$pmiss[1], 4), 20L, 0L
    )
    args <- list(
      1L, rows(kids$kids), rows(kids$below), rows(pp$index),
      rows(st$pdelay), dates, ix[[1]], 1L, cf, pmf, lapply(pmf, cumsum),
      conv, lapply(conv, cumsum), D, tlim
    )
    a <- x$tobs - sample(-3:(3 * D), 1)
    n <- sample.int(2 * D, 1)
    vec <- do.call(fns$chronodist_root_msg_vec, c(list(a, n), args))
    by_day <- vapply(a + seq_len(n) - 1L, function(s) {
      return(do.call(fns$chronodist_root_msg, c(list(s), args)))
    }, numeric(1))
    expect_equal(pmax(vec, 0), by_day, tolerance = 1e-12, label = i)
    # The terms that pin no recorded date, looked up by days before the
    # observation time, give the same product.
    kfree <- lapply(kids$kids[1, kids$kids[1, ] > 0L], function(e) {
      return(fns$chronodist_kid_free(
        e, kids$below[1, e], 1L, rows(pp$index), rows(st$pdelay), ix[[1]],
        1L, cf, lapply(pmf, cumsum), lapply(conv, cumsum), D
      ))
    })
    cached <- do.call(
      fns$chronodist_root_msg_cached, c(list(a, n), args, list(kfree))
    )
    expect_equal(cached, vec, tolerance = 1e-12, label = i)
  }
})

test_that("the closed-form Stan likelihood matches brute force with a curve", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(125)
  for (i in 1:150) {
    D <- sample(c(4L, 7L), 1)
    rt <- stats::runif(1) < 0.6
    pars <- random_pars(D, FALSE, stats::runif(1) < 0.5, 4)
    x <- random_case(st, D)
    entry <- if (rt) sample(c(0L, seq_along(st$events)), 1) else 0L
    # The window starts on `tref`, before or after the earliest day the
    # root can take, and may end after `tobs`.
    tref <- -sample(0:(3L * D), 1)
    win <- x$tobs - tref + 1L
    pars$lroot <- toy_lroot(win + sample(0:3, 1))
    tobs <- if (rt) x$tobs else Inf
    up <- .cd_upward(
      x$dates, 1L, tobs, tref, win, pars, st, D,
      entry = entry
    )
    expected <- up$loglik[1] + up$lnorm[1]
    # Brute force on the smaller cases, as it enumerates every date.
    if (i <= 15L && D == 4L) {
      bf <- brute_loglik(
        x$dates, 1L, tobs, tref, win, pars, st, D,
        entry = entry
      ) + brute_cond_lnorm(1L, entry, pars, st, D, win, tobs = tobs)
      expect_equal(expected, bf, tolerance = 1e-10, label = paste(D, i))
    }
    ll_stan <- stan_closed(
      fns, x$dates, 1L, tobs, tref, win, pars, st, D, entry
    )
    if (expected == -Inf) {
      expect_lt(ll_stan, -600, label = paste(D, i))
      next
    }
    expect_equal(ll_stan, expected, tolerance = 1e-10, label = paste(D, i))
  }
})

test_that("the R row indices match the Stan grid and recorded dates", {
  st <- toy_structure()$st
  fns <- toy_fns()
  withr::local_seed(31)
  for (i in 1:200) {
    D <- sample(3:7, 1)
    rt <- stats::runif(1) < 0.6
    x <- random_case(st, D)
    dates <- x$dates
    dates[is.na(dates)] <- .cd_missing_date
    tobs <- if (rt) x$tobs else .cd_inf_time
    ix <- .cd_row_index(matrix(dates, 1), 1L, tobs, st, D, 3L)
    obs <- fns$chronodist_recorded(dates, st$active[1, ])
    grid <- fns$chronodist_grid(
      dates, obs, st$depth[1], D, tobs, -1000000L, 1000000L
    )
    lab <- paste("case", i)
    expect_identical(
      as.integer(ix$cfcol[1, ] > length(dates)), as.integer(obs),
      label = lab
    )
    # The grid starts `depth * D` days before the earliest record.
    expect_identical(
      ix$root[1, ], as.integer(grid[1:2] + c(st$depth[1] * D, 0L)),
      label = lab
    )
  }
})

test_that("closed-form indices hold across pathways and numbers of children", {
  # Pathway a has one child of the root, b two (one with a leaf below it)
  # and c three, which the tables skip.
  st <- .cd_delay_structure(chronodist_delays(
    from = c("onset", "onset", "hosp", "onset"),
    to = c("report", "hosp", "death", "test"),
    pathway = list(c("a", "b", "c"), c("b", "c"), c("b", "c"), "c")
  ))
  fns <- toy_fns()
  D <- 3L
  kids <- .cd_kids(st)
  expect_identical(rowSums(kids$kids > 0), c(1, 2, 3))
  withr::local_seed(41)
  for (i in 1:30) {
    g <- sample.int(3, 1)
    rt <- stats::runif(1) < 0.5
    pars <- list(
      pmf = lapply(1:4, function(k) {
        return(.cd_pmf("lognormal", list(0.2 * k, 0.6), D))
      }),
      perror = 0.1, pmiss = 0.2
    )
    on <- st$active[g, ] == 1L
    dates <- ifelse(on & stats::runif(5) < 0.7, sample(0:4, 5, TRUE), NA)
    if (all(is.na(dates))) dates[which(on)[1]] <- 0L
    dates <- as.integer(dates - min(dates, na.rm = TRUE))
    tobs <- if (rt) max(dates, na.rm = TRUE) + sample(0:3, 1) else Inf
    sd <- dates
    sd[is.na(sd)] <- .cd_missing_date
    ix <- .cd_row_index(
      matrix(sd, 1), g, min(tobs, .cd_inf_time), st, D, 4L
    )
    lab <- paste("case", i, "pathway", g)
    if (g == 3L) {
      expect_true(all(ix$basis == -1L), label = lab)
    }
    bf <- brute_loglik(dates, g, tobs, 0L, 1L, pars, st, D) +
      brute_cond_lnorm(g, 0L, pars, st, D, 1L, tobs = tobs)
    ll <- stan_closed(fns, dates, g, tobs, 0L, 1L, pars, st, D)
    expect_equal(ll, bf, tolerance = 1e-10, label = lab)
  }
})

test_that("the closed-form Stan likelihood resolves the grid mismatch", {
  # Only death recorded, with late observation times and with none, far
  # past the recorded date.
  st <- toy_structure()$st
  D <- 6L
  fns <- toy_fns()
  dates <- c(NA, NA, NA, 0L)[
    match(st$events, c("onset", "report", "hosp", "death"))
  ]
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, n = 1)
    for (tobs in if (rt) c(8L, 13L, 16L) else Inf) {
      bf <- brute_loglik(dates, 1L, tobs, 0L, 1L, pars, st, D) +
        brute_cond_lnorm(1L, 0L, pars, st, D, 1L, tobs = tobs)
      ll_stan <- stan_closed(fns, dates, 1L, tobs, 0L, 1L, pars, st, D)
      expect_equal(ll_stan, bf, tolerance = 1e-10, label = paste(rt, tobs))
    }
  }
})

test_that("the closed-form Stan likelihood covers one and three children", {
  fns <- toy_fns()
  D <- 5L
  withr::local_seed(12)
  pmf <- function(m, s) {
    return(.cd_pmf("lognormal", list(c(m, m + 0.2), c(s, s)), D))
  }
  # one child of the root, with a leaf below it
  one <- .cd_delay_structure(chronodist_delays(
    from = c("onset", "hosp"), to = c("hosp", "death")
  ))
  # three children of the root, summed day by day; events are in the
  # order onset, hosp, report, death, test
  three <- .cd_delay_structure(chronodist_delays(
    from = c("onset", "onset", "hosp", "onset"),
    to = c("report", "hosp", "death", "test")
  ))
  cases <- list(
    list(st = one, dates = list(c(0L, 2L, 5L), c(NA, 1L, 4L), c(0L, NA, NA))),
    list(st = three, dates = list(
      c(0L, 3L, 1L, 6L, 2L), c(NA, NA, 1L, 6L, 0L), c(0L, 9L, NA, NA, NA)
    ))
  )
  for (case in cases) {
    st <- case$st
    n_k <- max(st$pdelay)
    for (rt in c(TRUE, FALSE)) {
      # A flat prior, growth and a root curve.
      for (prior in 0:2) {
        growth <- prior == 1L
        pars <- list(
          pmf = lapply(seq_len(n_k), function(k) {
            return(pmf(0.5 + 0.2 * k, 0.5))
          }),
          perror = c(0.05, 0.1), pmiss = c(0.2, 0.3),
          pgrowth = if (growth) c(0.05, -0.1)
        )
        # A curve over the window and two days past it.
        if (prior == 2L) pars$lroot <- toy_lroot(11L)
        for (dates in case$dates) {
          for (end in c(10L, 30L)) {
            # A window of 9 days up to `end`: `tref` is its first day.
            tref <- end - 8L
            tobs <- if (rt) end else Inf
            up <- .cd_upward(dates, 1L, tobs, tref, 9L, pars, st, D)
            ll_stan <- stan_closed(
              fns, dates, 1L, tobs, tref, 9L, pars, st, D
            )
            # A window after every day the root can take: Stan floors it.
            if (up$loglik[1] == -Inf) {
              expect_identical(end, 30L)
              expect_lt(ll_stan, -600)
              next
            }
            expect_equal(ll_stan, up$loglik[1] + up$lnorm[1],
              tolerance = 1e-10,
              label = paste(toString(dates), rt, prior, tobs)
            )
          }
        }
      }
    }
  }
})

test_that("the Stan normaliser matches R", {
  fns <- toy_fns()
  withr::local_seed(20)
  deep <- .cd_delay_structure(chronodist_delays(
    from = c("onset", "onset", "hosp", "icu"),
    to = c("report", "hosp", "icu", "death")
  ))
  for (st in list(toy_structure()$st, deep)) {
    n_e <- length(st$events)
    for (i in 1:30) {
      D <- sample(c(3L, 5L), 1)
      growth <- stats::runif(1) < 0.5
      pars <- random_pars(D, growth, stats::runif(1) < 0.5, n_e)
      pars$pmf <- c(pars$pmf, pars$pmf)[seq_len(max(st$pdelay))]
      win <- sample(c(1L, 4L, 9L, 30L), 1)
      entry <- sample(c(0L, seq_len(n_e)), 1)
      pm <- if (is.matrix(pars$pmiss)) {
        pars$pmiss[1, ]
      } else {
        rep(pars$pmiss[1], n_e)
      }
      lnorm <- fns$chronodist_cond_lnorm(
        lapply(pars$pmf, function(m) m[1, ]), st$parent[1, ],
        st$pdelay[1, ], st$order[1, ], entry, st$depth[1], win,
        if (growth) pars$pgrowth[1] else 0, as.integer(growth), numeric(1),
        pm, D
      )
      expect_equal(
        lnorm, .cd_cond_lnorm(pars, 1L, entry, st, D, win, win - 1L)[1],
        tolerance = 1e-10, label = paste(n_e, i)
      )
    }
  }
})

# Dates of onset, report, hosp and death in the order of the toy tree.
toy_dates <- function(st, x) {
  return(x[match(st$events, c("onset", "report", "hosp", "death"))])
}

test_that("the closed-form Stan likelihood is floored like the grid", {
  # A report before onset with no chance of error has zero likelihood. The
  # grid floors its messages at 1e-300, so the closed form is floored too.
  st <- toy_structure()$st
  D <- 6L
  pars <- toy_pars(D, n = 1)
  pars$perror <- 0
  dates <- toy_dates(st, c(5L, 0L, NA, NA))
  ll <- stan_closed(toy_fns(), dates, 1L, 12L, 0L, 1L, pars, st, D)
  expect_true(is.finite(ll))
  expect_lt(ll, -600)
})

test_that("closed-form messages are not negative when a CDF rounds above 1", {
  fns <- toy_fns()
  # Two unrecorded events, h above leaf x, each certain to be recorded had
  # it happened. Their CDFs round just above 1, so the terms
  # `B F + C (1 - F)` and `F_h - F_hx` cancel to slightly below zero.
  up <- 1 + 4 * .Machine$double.eps
  # Coefficients by kind of record. Both are unrecorded, so they use the
  # first two columns.
  cf <- cbind(rbind(c(0, 0), c(0, 0), c(1, 1)), matrix(0, 3, 4))
  cfcol <- list(c(1L, 2L))
  cdf <- c(0.5, up, up)
  msg <- fns$chronodist_leaf_at(
    0L, 1L, rep(.cd_missing_date, 2), cfcol, 1L, cf, c(0.5, 0.5, 0),
    cdf, 3L, 1L
  )
  expect_gte(msg, 0)
  cf[2, 1] <- 0.2
  msg <- fns$chronodist_path_at(
    0L, 1L, 2L, rep(.cd_missing_date, 2), cfcol, 1L, cf,
    c(0.5, 0.5, 0),
    c(0.5, 1, 1), c(0.25, 0.5, 0.25, 0, 0), c(0.25, 0.75, up, up, up), 0,
    3L, 2L
  )
  expect_gte(msg, 0)
  # In a whole likelihood the negative message gave NaN.
  st <- toy_structure()$st
  D <- 6L
  pars <- toy_pars(D, n = 1)
  # A sum that exceeds 1 even with R's extended-precision `cumsum()`.
  pars$pmf[[1]] <- matrix(
    c(0.5, 0.5, 4 * .Machine$double.eps, 0, 0, 0),
    1
  )
  expect_gt(cumsum(pars$pmf[[1]][1, ])[3], 1)
  pars$perror <- 0
  pars$pmiss <- matrix(toy_dates(st, c(0.1, 0, 0.2, 0.3)), 1)
  dates <- toy_dates(st, c(0L, NA, NA, NA))
  ll <- stan_closed(fns, dates, 1L, 3L, 0L, 1L, pars, st, D)
  expect_false(is.nan(ll))
  expect_lt(ll, -600)
  # The clamps and the floor must not hide a broken pmf.
  pars$pmf[[1]][1, 2] <- NaN
  ll <- stan_closed(fns, dates, 1L, 3L, 0L, 1L, pars, st, D)
  expect_true(is.nan(ll))
})

test_that("the growth root prior does not overflow on long runs", {
  fns <- toy_fns()
  # log(sum(exp(-r k))) for k from 0 to win - 1, computed stably.
  lse <- function(r, win) {
    lw <- -r * seq(0, win - 1)
    return(max(lw) + log(sum(exp(lw - max(lw)))))
  }
  for (r in c(-0.5, -0.1, -1e-9, 1e-9, 0.05, 0.5)) {
    for (win in c(2L, 80L, 2000L)) {
      expect_equal(
        fns$chronodist_root_lnorm(r, win), lse(r, win),
        tolerance = 1e-12, label = paste(r, win)
      )
      expect_equal(.cd_root_lnorm(r, win), lse(r, win),
        tolerance = 1e-12, label = paste("R", r, win)
      )
    }
  }
  # At moderate rates the naive sum does not overflow and is the reference.
  for (r in c(-0.1, 0.05)) {
    for (win in c(2L, 80L)) {
      naive <- log(sum(exp(-r * (0:(win - 1)))))
      expect_equal(fns$chronodist_root_lnorm(r, win), naive,
        tolerance = 1e-12, label = paste("naive", r, win)
      )
      expect_equal(.cd_root_lnorm(r, win), naive,
        tolerance = 1e-12, label = paste("naive R", r, win)
      )
    }
  }
  # Fast decline over a long window: the root falls about 1500 days before
  # the observation time, where exp(-rho * u) alone overflows.
  st <- toy_structure()$st
  D <- 6L
  dates <- toy_dates(st, c(0L, 1L, NA, NA))
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, growth = TRUE, n = 1)
    pars$pgrowth <- -0.5
    tobs <- if (rt) 1500L else Inf
    up <- .cd_upward(dates, 1L, tobs, 1500L, 2000L, pars, st, D)
    expected <- up$loglik + up$lnorm
    expect_true(is.finite(expected))
    ll <- stan_closed(fns, dates, 1L, tobs, 1500L, 2000L, pars, st, D)
    expect_equal(ll, expected, tolerance = 1e-10, label = rt)
  }
})

test_that("the Stan likelihood matches R with a root curve", {
  toy <- toy_structure()
  D <- 6L
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
    hosp = as.Date(NA), death = as.Date(NA)
  )
  data <- as_epidist_chronodist_model(
    ll, toy$delays,
    obs_time = as.Date("2025-01-02"), max_delay = D, primary = "uniform",
    pmiss_by_event = FALSE
  )
  fns <- compile_cd_functions(data)
  ev <- c("onset", "report", "hosp", "death")
  tref <- -7L
  withr::local_seed(3)
  lq <- toy_lroot(30L, n = 1)
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D, n = 1)
    pars$lroot <- lq
    pm <- rep(pars$pmiss, 4)
    for (entry in c(0L, 3L)) {
      if (!rt && entry > 0L) next
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[match(toy$st$events, ev)]
        win <- x$tobs - tref + 1L
        tobs <- if (rt) x$tobs else .cd_inf_time
        up <- .cd_upward(
          dates, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        lnorm <- if (rt) {
          fns$chronodist_cond_lnorm(
            lapply(pars$pmf, function(m) m[1, ]), toy$st$parent[1, ],
            toy$st$pdelay[1, ], toy$st$order[1, ], entry, toy$st$depth[1],
            win, 0, 2L, as.vector(lq), pm, D
          )
        } else {
          fns$chronodist_inf_lnorm(pm, toy$st$active[1, ])
        }
        sd <- dates
        sd[is.na(sd)] <- .cd_missing_date
        ll_stan <- stan_ll(
          fns,
          sd, 1L, tobs, tref, win,
          lapply(pars$pmf, function(m) m[1, ]),
          pars$perror, pm, 0, 2L, as.vector(lq),
          rows(toy$st$active), rows(toy$st$parent), rows(toy$st$pdelay),
          rows(toy$st$order),
          toy$st$depth, D, entry
        )
        expect_equal(ll_stan - lnorm, up$loglik,
          tolerance = 1e-10,
          label = paste(case, rt, entry)
        )
      }
    }
  }
})

test_that("the Stan likelihoods give no weight before date_min", {
  st <- toy_structure()$st
  fns <- toy_fns()
  D <- 6L
  win <- 8L
  ev <- c("onset", "report", "hosp", "death")
  for (growth in c(FALSE, TRUE)) {
    pars <- toy_pars(D, growth = growth, n = 1)
    for (y in list(c(0L, 2L, 1L, 4L), c(NA, 1L, NA, NA), c(NA, NA, 0L, 2L))) {
      y <- y[match(st$events, ev)]
      anchor <- min(y, na.rm = TRUE)
      tobs <- win - 1L - anchor
      tref <- -anchor
      dates <- y - anchor
      bf <- brute_loglik(dates, 1L, tobs, tref, win, pars, st, D) +
        brute_cond_lnorm(1L, 0L, pars, st, D, win)
      sd <- dates
      sd[is.na(sd)] <- .cd_missing_date
      ll_stan <- stan_ll(
        fns,
        sd, 1L, tobs, tref, win, lapply(pars$pmf, function(m) m[1, ]),
        pars$perror, rep(pars$pmiss, 4), if (growth) pars$pgrowth else 0,
        as.integer(growth), numeric(1), rows(st$active), rows(st$parent),
        rows(st$pdelay), rows(st$order), st$depth, D, 0L
      )
      cf <- stan_closed(fns, dates, 1L, tobs, tref, win, pars, st, D)
      label <- paste(growth, toString(y))
      expect_equal(ll_stan, bf, tolerance = 1e-10, label = label)
      expect_equal(cf, bf, tolerance = 1e-10, label = label)
    }
  }
})

test_that("the lpmf with a root curve matches log_lik", {
  toy <- toy_structure()
  D <- 5L
  data <- suppressMessages(as_epidist_chronodist_model(
    toy_linelist(), toy$delays,
    obs_time = as.Date("2025-01-10"), max_delay = D, primary = "curve",
    pmiss_by_event = FALSE
  ))
  data$n <- c(1, 3, 2)
  fns <- compile_cd_functions(data)
  W <- attr(data, "cd_W")
  withr::local_seed(5)
  lq <- toy_lroot(W, n = 1)
  dp <- toy_dpars(n = 1)
  # log_lik with the curve fixed at `lq`, which the lpmf takes as data.
  attr(data, "root_lq") <- as.vector(lq)
  prep <- mock_prep(data, dp)
  ll <- vapply(seq_len(nrow(data)), .cd_log_lik, numeric(1), prep = prep)
  lpmf_args <- cd_lpmf_args(data, c(dp, lroot = 0))
  lpmf_args$lq <- as.vector(lq)
  lp <- do.call(fns$chronodist_lpmf, lpmf_args)
  expect_equal(sum(ll), lp, tolerance = 1e-8)
})
