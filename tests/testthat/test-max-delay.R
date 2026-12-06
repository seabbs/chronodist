max_delay_linelist <- function() {
  onset <- as.Date("2025-01-01") + 0:39
  return(data.frame(
    onset = onset,
    report = onset + rep(2:5, 10)
  ))
}

test_that("the default max_delay is set from the recorded delays", {
  delays <- chronodist_delays("onset", "report")
  ll <- max_delay_linelist()
  d <- suppressMessages(as_epidist_chronodist_model(ll, delays))
  q <- stats::quantile(rep(2:5, 10), 0.95, names = FALSE)
  expect_identical(attr(d, "max_delay"), as.integer(ceiling(2 * q) + 1))
  expect_message(
    as_epidist_chronodist_model(ll, delays),
    "max_delay"
  )
})

test_that("obs_time_threshold scales the default max_delay", {
  delays <- chronodist_delays("onset", "report")
  ll <- max_delay_linelist()
  d <- suppressMessages(
    as_epidist_chronodist_model(ll, delays, obs_time_threshold = 3)
  )
  expect_identical(attr(d, "max_delay"), 16L)
})

test_that("a few wrong dates do not set the default max_delay", {
  delays <- chronodist_delays("onset", "report")
  ll <- max_delay_linelist()
  ll$report[1] <- ll$onset[1] + 100
  d <- suppressMessages(as_epidist_chronodist_model(ll, delays))
  expect_lt(attr(d, "max_delay"), 20L)
})

test_that("the default max_delay uses every delay of every pathway", {
  delays <- chronodist_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death"),
    pathway = list(c("a", "b"), "b", "b")
  )
  onset <- as.Date("2025-01-01") + 0:19
  ll <- data.frame(
    pathway = rep(c("a", "b"), 10),
    onset = onset,
    report = onset + 1,
    hosp = as.Date(ifelse(seq_len(20) %% 2 == 0, onset + 2, NA)),
    death = as.Date(ifelse(seq_len(20) %% 2 == 0, onset + 12, NA)),
    stringsAsFactors = FALSE
  )
  d <- suppressMessages(
    as_epidist_chronodist_model(ll, delays, pathway = "pathway")
  )
  # The longest delay is hosp to death, 10 days.
  expect_identical(attr(d, "max_delay"), 21L)
})

test_that("delays into the same event are kept apart", {
  # Onset to death in two people and hosp to death in the rest. Pooled,
  # the 95th percentile would miss the onset to death delay.
  delays <- chronodist_delays(
    c("onset", "onset", "hosp"), c("death", "hosp", "death"),
    pathway = list("a", "b", "b")
  )
  onset <- as.Date("2025-01-01") + 0:39
  b <- seq_len(40) > 2
  ll <- data.frame(
    pathway = ifelse(b, "b", "a"),
    onset = onset,
    hosp = as.Date(ifelse(b, onset + 1, NA)),
    death = onset + ifelse(b, 2, 20),
    stringsAsFactors = FALSE
  )
  d <- suppressMessages(
    as_epidist_chronodist_model(ll, delays, pathway = "pathway")
  )
  expect_identical(attr(d, "max_delay"), 41L)
})

test_that("a given max_delay is used as it is", {
  delays <- chronodist_delays("onset", "report")
  ll <- max_delay_linelist()
  expect_no_message(
    as_epidist_chronodist_model(ll, delays, max_delay = 30)
  )
  d <- as_epidist_chronodist_model(ll, delays, max_delay = 30)
  expect_identical(attr(d, "max_delay"), 30L)
})

test_that("max_delay must be given when no delay is recorded", {
  delays <- chronodist_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date(c("2025-01-01", NA)),
    report = as.Date(c(NA, "2025-01-05"))
  )
  expect_error(
    as_epidist_chronodist_model(ll, delays),
    "max_delay"
  )
})

test_that("the default max_delay takes earlier rows off the truncated path", {
  # With delays of two to five days, a row whose latest date is three
  # weeks before the observation time cannot be truncated. It is near its
  # observation time with a fixed max_delay of 30, but far with the
  # default.
  delays <- chronodist_delays("onset", "report")
  ll <- max_delay_linelist()
  obs <- as.Date("2025-03-01")
  st <- .cd_delay_structure(delays)
  n_far <- function(data) {
    dates <- as.matrix(data[c("cd_d1", "cd_d2")])
    far <- .cd_row_far(
      dates, data$cd_pathway, data$cd_tobs, st, attr(data, "max_delay")
    )
    return(sum(far > 0L))
  }
  fixed <- as_epidist_chronodist_model(
    ll, delays,
    obs_time = obs, max_delay = 30
  )
  default <- suppressMessages(
    as_epidist_chronodist_model(ll, delays, obs_time = obs)
  )
  expect_gt(n_far(default), n_far(fixed))
  # Rows within a tree's depth of max_delay of the observation time stay
  # on the truncated path.
  latest <- as.integer(obs - ll$report)
  expect_identical(
    n_far(default), sum(latest >= attr(default, "max_delay") - 1L)
  )
})
