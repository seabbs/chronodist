# A missing date is stored as this in the `cd_d*` columns, so they stay
# integer and can be passed to Stan.
.cd_missing_date <- -100000L

#' Prepare a multi-event line list for the `chronodist` model
#'
#' Converts a line list with one row per individual and one date column per
#' event into an `epidist_chronodist_model` object for [epidist::epidist()].
#'
#' Individuals with no recorded date are dropped, as they cannot appear in a
#' line list.
#'
#' Every row has an observation time, as in
#' [epidist::as_epidist_marginal_model()].
#' By default it is the latest recorded date.
#' - An unrecorded event is missing, with probability `pmiss`, or has not
#'   happened by the observation time.
#' - Recorded dates must be on or before the observation time.
#' - This corrects the right truncation of every delay.
#' - Each likelihood is conditioned on at least one recorded date.
#' - With `entry`, each likelihood is also conditioned on the entry event
#'   having happened by the observation time. Use it for a line list defined
#'   by a later event, such as hospital admission.
#' - Use `obs_time = Inf` to fit without truncation.
#'
#' By default `max_delay` is `obs_time_threshold` times the longest
#' recorded delay, plus one day, as
#' [epidist::as_epidist_marginal_model()] treats observation times beyond
#' that as having no truncation. The longest recorded delay is the largest
#' 95th percentile of the delays between recorded dates, one per delay, so
#' that a few wrong dates do not set it. Delays longer than `max_delay - 1`
#' days are read as wrong dates, so raise `max_delay` if a delay may have a
#' longer tail, and lower it to fit faster.
#'
#' Rows whose latest recorded date is at least the tree's depth times
#' `max_delay - 1` days before their observation time cannot be truncated
#' unless every recorded date is wrong. Their likelihood is computed on a
#' cheaper path that gives the same value.
#'
#' By default each event has its own missingness probability, named `pmiss`
#' followed by the lower case letters of the event name (for example
#' `pmissonset` and `pmissdeath`). Each takes its own formula, such as
#' `pmissdeath ~ site`. Events are often missing at very different rates, and
#' a shared `pmiss` then reads the extra unrecorded dates of the most often
#' missing event as not yet happened, which lengthens the delays into it.
#' `pmiss_by_event = FALSE` uses one `pmiss` for every event.
#' A pathway with a single event cannot inform `pmiss`, so its prior alone
#' sets it there.
#'
#' The root event falls in the *root window*, from `date_min` to the latest
#' finite observation time, or to the latest recorded date if that is later.
#'
#' By default (`primary = "curve"`) the root's date follows a curve over the
#' root window. The log of the curve is the distributional parameter
#' `lroot`, a smooth in `root_day`, the day of the window counted from zero.
#' Its default formula is `lroot ~ s(root_day, k = min(5, W))`, where `W` is
#' the number of days in the window, with a `normal(0, 1)` prior on the
#' smooth's standard deviation (`sds`). This lets the growth rate change
#' over the window, but not quickly. For an outbreak that changes faster,
#' raise `k` through the `formula` of [epidist::epidist()], for example
#' `brms::bf(mu ~ 1, lroot ~ s(root_day, k = 10))`, or loosen the prior with
#' `brms::prior(normal(0, 2), class = "sds", dpar = "lroot")`. The `lroot`
#' formula takes any `brms` smooth in `root_day` alone. A window of one or
#' two days is too short for a curve, so the prior is then flat, as with
#' `primary = "uniform"`. The curve is normalised over the window, so only
#' its shape is estimated. A fixed curve,
#' for example from `epinowcast` or `EpiNow2`, can be given instead as a data
#' frame with columns `date` and `incidence` covering every day of the
#' window. A smooth curve adds one row per day of the window, with no
#' individuals, to the data `brms` sees. They add nothing to the likelihood
#' but are counted by `loo()` and shown by `pp_check()`.
#'
#' The default priors are on the link scale of each parameter.
#' - Delay parameters take `epidist`'s family priors. Any it leaves out take
#'   `normal(1.5, 1)` for the location and `normal(0, 1)` otherwise.
#' - `perror`: `normal(-3, 1.5)`.
#' - `pmiss`, or each `pmiss<event>`: `normal(-2, 1.5)`.
#' - `pgrowth`: `normal(0, 0.25)`, as in `epidist`.
#' - The standard deviation of the root curve smooth: `normal(0, 1)`.
#'
#' See them with [epidist::epidist_prior()] and change them with the `prior`
#' argument of [epidist::epidist()].
#'
#' @param data A data frame with one row per individual.
#' @param delays A [chronodist_delays()] object.
#' @param pathway Optional name of a column giving each individual's
#'   pathway. Its values must match the pathways in `delays`. The pathway is
#'   assumed known, so it must not encode an outcome that may not have
#'   happened by the observation time. The column is kept, so it can also be
#'   used in formulas.
#' @param obs_time The date the line list was extracted, or the name of a
#'   column of per-row extraction dates. `NULL` (the default) uses the latest
#'   recorded date. `Inf`, for all rows or for some rows of a column, is no
#'   right truncation. See Details.
#' @param date_min The earliest date an erroneous date can take, and the
#'   first day of the root window (see Details). Defaults to the earliest
#'   recorded date less the tree's depth times `max_delay`, the furthest a
#'   root can fall before a recorded date. This widens the range of wrong
#'   dates beyond the recorded dates. Erroneous dates are uniform over
#'   `date_min` to the row's observation time, or to the end of the root
#'   window when that is `Inf`.
#' @param max_delay Maximum length of every delay in days. Delays are
#'   truncated to `0` to `max_delay - 1` days. `NULL` (the default) sets it
#'   from the recorded delays (see Details).
#' @param obs_time_threshold Ratio of the default `max_delay` to the
#'   longest recorded delay, as in
#'   [epidist::as_epidist_marginal_model()]. Default is 2. Not used when
#'   `max_delay` is given.
#' @param entry Optional name of the event that puts an individual in the line
#'   list. It must be in every pathway. `NULL` (the default) or the root
#'   event means the line list is defined by the root event.
#' @param pmiss_by_event Logical. Whether each event has its own missingness
#'   probability (the default) rather than one shared by every event.
#' @param primary The distribution of each primary event within its day, and
#'   the prior on the date of the root event. `"curve"` (the default) is
#'   uniform within the day, with a smooth root curve over calendar time as
#'   the prior on the root's date. `"uniform"` is uniform within the day
#'   with a flat prior on the root's date, the prior of `chronofix`.
#'   `"expgrowth"` adds the growth rate `pgrowth` as a distributional
#'   parameter for both. A data frame of `date` and `incidence` gives a
#'   fixed root curve. See Details.
#' @param id Optional name of an identifier column, carried through.
#' @return A data frame of class `epidist_chronodist_model`.
#' @family chronodist_model
#' @export
#' @examples
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05"))
#' )
#' # Observed up to the latest recorded date
#' as_epidist_chronodist_model(ll, delays)
#' # Observed up to a later date
#' as_epidist_chronodist_model(ll, delays, obs_time = as.Date("2025-01-10"))
#' # No right truncation
#' as_epidist_chronodist_model(ll, delays, obs_time = Inf)
as_epidist_chronodist_model <- function(data, delays,
                                        pathway = NULL, obs_time = NULL,
                                        date_min = NULL, max_delay = NULL,
                                        obs_time_threshold = 2,
                                        pmiss_by_event = TRUE, entry = NULL,
                                        primary = c(
                                          "curve", "uniform", "expgrowth"
                                        ),
                                        id = NULL) {
  checkmate::assert_data_frame(data, min.rows = 1)
  checkmate::assert_class(delays, "chronodist_delays")
  checkmate::assert_count(max_delay, positive = TRUE, null.ok = TRUE)
  checkmate::assert_number(obs_time_threshold, lower = 0)
  checkmate::assert_flag(pmiss_by_event)
  fixed_curve <- NULL
  if (is.data.frame(primary)) {
    fixed_curve <- primary
    primary <- "curve"
  }
  primary <- match.arg(primary)
  st <- .cd_delay_structure(delays)
  if (pmiss_by_event) .cd_pmiss_dpars(st$events)
  entry <- .cd_check_entry(entry, st)
  checkmate::assert_names(names(data), must.include = st$events)
  date_mat <- .cd_date_matrix(data, st$events)
  g <- .cd_resolve_pathway(data, pathway, st, date_mat)
  n_obs <- rowSums(!is.na(date_mat))
  if (any(n_obs == 0)) {
    cli::cli_inform(
      "Dropping {sum(n_obs == 0)} row{?s} with no recorded dates."
    )
  }
  keep <- n_obs > 0
  data <- data[keep, , drop = FALSE]
  date_mat <- date_mat[keep, , drop = FALSE]
  g <- g[keep]
  if (is.null(max_delay)) {
    max_delay <- .cd_default_max_delay(date_mat, g, st, obs_time_threshold)
  }
  win <- .cd_root_window(
    data, date_mat, obs_time, date_min, max(st$depth) * as.integer(max_delay)
  )
  # A smooth needs at least three days in the window.
  if (primary == "curve" && is.null(fixed_curve) &&
    win$end - win$start + 1L < 3L) {
    cli::cli_inform(
      "The root window is too short for a curve, so the root prior is flat."
    )
    primary <- "uniform"
  }
  out <- .cd_model_columns(
    data, date_mat, g, win,
    smooth = primary == "curve" && is.null(fixed_curve)
  )
  if (!is.null(id)) out$.id <- data[[id]]

  attr(out, "delays") <- delays
  attr(out, "structure") <- st
  attr(out, "obs_time") <- as.Date(win$end)
  attr(out, "date_min") <- as.Date(win$start)
  attr(out, "max_delay") <- as.integer(max_delay)
  attr(out, "pmiss_by_event") <- pmiss_by_event
  attr(out, "entry") <- entry
  attr(out, "primary") <- primary
  if (primary == "curve") {
    attr(out, "cd_W") <- as.integer(win$end - win$start + 1L)
  }
  if (!is.null(fixed_curve)) {
    attr(out, "root_lq") <- .cd_fixed_curve(fixed_curve, win$start, win$end)
  }
  class(out) <- c("epidist_chronodist_model", "data.frame")
  epidist::assert_epidist(out)
  return(out)
}

#' Recorded dates of a line list as an integer matrix
#' @param data The line list.
#' @param events Event names, which are columns of `data`.
#' @return An integer matrix with one row per individual and one column per
#'   event, `NA` where unrecorded.
#' @keywords internal
.cd_date_matrix <- function(data, events) {
  date_mat <- vapply(
    lapply(data[events], as.Date), as.integer, integer(nrow(data))
  )
  return(matrix(date_mat, nrow = nrow(data), dimnames = list(NULL, events)))
}

#' Pathway of each individual in a line list
#'
#' Checks that every pathway is in `delays` and that nobody has a date for
#' an event outside their pathway.
#' @param data The line list.
#' @param pathway `NULL` for a single pathway, or the name of the column of
#'   `data` giving each individual's pathway.
#' @param st The tree structure from [.cd_delay_structure()].
#' @param date_mat Matrix of recorded dates from [.cd_date_matrix()].
#' @return The index of each individual's pathway in `st$pathways`.
#' @keywords internal
.cd_resolve_pathway <- function(data, pathway, st, date_mat) {
  if (is.null(pathway)) {
    if (length(st$pathways) != 1) {
      cli::cli_abort(paste(
        "{.arg delays} has several pathways, so {.arg pathway} must be",
        "supplied."
      ))
    }
    grp <- rep(st$pathways, nrow(data))
  } else {
    checkmate::assert_names(names(data), must.include = pathway)
    grp <- as.character(data[[pathway]])
  }
  g <- match(grp, st$pathways)
  if (anyNA(g)) {
    cli::cli_abort(
      "Pathways {.val {unique(grp[is.na(g)])}} are not in {.arg delays}."
    )
  }
  inactive <- !is.na(date_mat) & st$active[g, , drop = FALSE] == 0L
  if (any(inactive)) {
    cli::cli_abort(c(
      "Some individuals have dates for events not in their pathway.",
      x = "{sum(rowSums(inactive) > 0)} row{?s} affected."
    ))
  }
  return(g)
}

#' Observation times and root window of a line list
#'
#' The root window runs from `date_min` to the latest finite observation
#' time, or to the latest recorded date if that is later. Each row's window
#' ends at its observation time, or at the end of the whole window without
#' truncation.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.cd_date_matrix()].
#' @param obs_time,date_min As in [as_epidist_chronodist_model()].
#' @param reach The furthest a root can fall before a recorded date, in
#'   days.
#' @return A list with `row_obs`, each row's observation time (`Inf` for
#'   no truncation), `inf`, whether it is `Inf`, `row_end`, the end of each
#'   row's window, and `start` and `end`, the first and last days of the
#'   whole window. Days are integers since the epoch.
#' @keywords internal
.cd_root_window <- function(data, date_mat, obs_time, date_min, reach) {
  row_obs <- .cd_obs_time(obs_time, data, date_mat)
  if (any(date_mat > row_obs, na.rm = TRUE)) {
    cli::cli_abort("Recorded dates must be on or before {.arg obs_time}.")
  }
  inf <- is.infinite(row_obs)
  last <- as.integer(max(c(row_obs[!inf], date_mat), na.rm = TRUE))
  # By default the window starts as far before the earliest recorded date
  # as a root can fall, so no root is cut off.
  first <- if (is.null(date_min)) {
    min(date_mat, na.rm = TRUE) - reach
  } else {
    as.integer(as.Date(date_min))
  }
  if (first > min(date_mat, na.rm = TRUE)) {
    cli::cli_abort(
      "{.arg date_min} must be on or before the earliest recorded date."
    )
  }
  return(list(
    row_obs = row_obs, inf = inf,
    row_end = as.integer(ifelse(inf, last, row_obs)),
    start = first, end = last
  ))
}

#' Model columns of a line list
#'
#' Dates become days since each row's earliest recorded date (its anchor),
#' with `.cd_missing_date` where unrecorded.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.cd_date_matrix()].
#' @param g Pathway index of each row.
#' @param win The root window from [.cd_root_window()].
#' @param smooth Whether the root prior is a smooth curve.
#' @return A data frame with the columns of `data` that are not event
#'   dates, and the model's columns.
#' @keywords internal
.cd_model_columns <- function(data, date_mat, g, win, smooth) {
  events <- colnames(date_mat)
  out <- data[setdiff(names(data), events)]
  anchor <- apply(date_mat, 1, min, na.rm = TRUE)
  rel <- date_mat - anchor
  out$.anchor <- as.Date(anchor)
  out$.obs_time <- as.Date(win$row_obs)
  out$cd_pathway <- g
  out$cd_tobs <- as.integer(
    ifelse(win$inf, .cd_inf_time, win$row_end - anchor)
  )
  # The first day of the row's root window.
  out$cd_tref <- as.integer(win$start - anchor)
  # Days in the row's root window, which are also the days a wrong date
  # can fall on.
  out$cd_win <- as.integer(win$row_end - win$start + 1L)
  # Rows of individuals take the first day of the window, so they add no
  # new value of `root_day` to the smooth's basis.
  if (smooth) out$root_day <- 0L
  rel[is.na(rel)] <- .cd_missing_date
  for (e in seq_along(events)) {
    out[[paste0("cd_d", e)]] <- as.integer(rel[, e])
  }
  out$cd_stratum <- 1L
  out$y <- as.integer(rowSums(!is.na(date_mat)))
  out$n <- 1
  rownames(out) <- NULL
  return(out)
}

#' Default maximum delay from the recorded delays
#'
#' Follows [epidist::as_epidist_marginal_model()], which treats observation
#' times more than `obs_time_threshold` times the longest delay as having
#' no truncation. Wrong dates make the longest recorded delay too long, so
#' the 95th percentile of each delay stands in for it.
#'
#' @param date_mat Matrix of recorded dates as integers, one column per
#'   event.
#' @param g Pathway of each row.
#' @param st The tree structure from [.cd_delay_structure()].
#' @param obs_time_threshold Ratio of the maximum delay to the longest
#'   recorded delay.
#' @return The maximum delay, an integer.
#' @keywords internal
.cd_default_max_delay <- function(date_mat, g, st, obs_time_threshold) {
  longest <- NULL
  for (e in seq_along(st$events)) {
    rows <- which(st$parent[cbind(g, e)] > 0L)
    p <- st$parent[cbind(g[rows], e)]
    delay <- date_mat[cbind(rows, e)] - date_mat[cbind(rows, p)]
    # Two delays can end in the same event, so each delay is kept apart.
    k <- st$pdelay[cbind(g[rows], e)]
    for (kk in unique(k)) {
      x <- delay[k == kk]
      x <- x[!is.na(x) & x >= 0L]
      if (length(x) > 0) {
        longest <- max(longest, stats::quantile(x, 0.95, names = FALSE))
      }
    }
  }
  if (is.null(longest)) {
    cli::cli_abort(c(
      "No delay is recorded, so {.arg max_delay} cannot be set from the
      data.",
      i = "Give {.arg max_delay}."
    ))
  }
  max_delay <- as.integer(ceiling(obs_time_threshold * longest) + 1)
  cli::cli_inform(c(
    i = paste(
      "Using a {.arg max_delay} of {max_delay} days,",
      "{obs_time_threshold} times the longest recorded delay",
      "(the largest 95th percentile of each delay)."
    ),
    " " = paste(
      "Raise {.arg max_delay} if a delay may be longer,",
      "or lower it to fit faster."
    )
  ))
  return(max_delay)
}

#' A fixed root curve from an incidence curve
#'
#' @param curve A data frame with columns `date` and `incidence`, such as
#'   the median incidence by date from `epinowcast` or `EpiNow2`.
#' @param date_min,obs_time First and last day of the root window, as
#'   integers.
#' @return The log of the curve over the window, normalised over it.
#' @keywords internal
.cd_fixed_curve <- function(curve, date_min, obs_time) {
  checkmate::assert_names(names(curve), must.include = c("date", "incidence"))
  checkmate::assert_numeric(curve$incidence, any.missing = FALSE)
  days <- date_min:obs_time
  at <- match(days, as.integer(as.Date(curve$date)))
  if (anyNA(at)) {
    cli::cli_abort(c(
      "The root curve must cover every day from {.arg date_min} to the
      latest {.arg obs_time}.",
      x = "It has no value on {sum(is.na(at))} of them."
    ))
  }
  inc <- curve$incidence[at]
  if (any(inc <= 0)) {
    cli::cli_abort("The root curve must be positive on every day.")
  }
  return(log(inc) - log(sum(inc)))
}

#' Observation time of each row of a line list
#' @param obs_time `NULL`, a date, `Inf`, or the name of a column of
#'   `data`.
#' @param data The line list.
#' @param date_mat Matrix of recorded dates as integers.
#' @return A numeric vector with one observation time per row, as days
#'   since the epoch, `Inf` for no truncation. With `obs_time = NULL` every
#'   row gets the latest recorded date.
#' @keywords internal
.cd_obs_time <- function(obs_time, data, date_mat) {
  n <- nrow(data)
  if (is.null(obs_time)) {
    return(rep(max(date_mat, na.rm = TRUE), n))
  }
  if (is.character(obs_time) && length(obs_time) == 1 &&
    obs_time %in% names(data)) {
    out <- .cd_as_time(data[[obs_time]])
    if (anyNA(out)) {
      cli::cli_abort("Column {.val {obs_time}} has missing dates.")
    }
    return(out)
  }
  checkmate::assert_scalar(obs_time)
  return(rep(.cd_as_time(obs_time), n))
}

#' Dates as days since the epoch, keeping `Inf`
#' @param x Dates, or `Inf`.
#' @return A numeric vector.
#' @keywords internal
.cd_as_time <- function(x) {
  if (is.numeric(x) && !inherits(x, "Date")) {
    out <- rep(NA_real_, length(x))
    out[is.infinite(x) & x > 0] <- Inf
    fin <- is.finite(x)
    out[fin] <- as.numeric(as.Date(x[fin]))
    return(out)
  }
  return(as.numeric(as.Date(x)))
}

# Rows with `obs_time = Inf` hold this in `cd_tobs`. It is far beyond any
# date, so no event counts as not yet happened.
.cd_inf_time <- 1000000000L

#' Whether an observation time is infinite
#' @param tobs Observation times, relative or absolute.
#' @return A logical vector.
#' @keywords internal
.cd_is_inf <- function(tobs) {
  return(tobs >= .cd_inf_time)
}

#' Check the entry event of a line list
#' @param entry `NULL` or an event name.
#' @param st The tree structure from [.cd_delay_structure()].
#' @return `NULL` when the line list is defined by the root event of every
#'   pathway, otherwise `entry`.
#' @keywords internal
.cd_check_entry <- function(entry, st) {
  if (is.null(entry)) {
    return(NULL)
  }
  checkmate::assert_string(entry)
  e <- match(entry, st$events)
  if (is.na(e)) {
    cli::cli_abort(
      "{.arg entry} must be one of the events: {.val {st$events}}."
    )
  }
  if (any(st$active[, e] == 0L)) {
    cli::cli_abort(
      "{.arg entry} must be an event in every pathway."
    )
  }
  if (all(st$order[, 1] == e)) {
    return(NULL)
  }
  return(entry)
}

#' Index of the entry event
#' @param entry `NULL` or an event name, as returned by [.cd_check_entry()].
#' @param st The tree structure from [.cd_delay_structure()].
#' @return The entry event's index, or `0` when the line list is defined by
#'   the root event.
#' @keywords internal
.cd_entry_index <- function(entry, st) {
  if (is.null(entry)) {
    return(0L)
  }
  return(match(entry, st$events))
}

#' Columns the `chronodist` model passes to Stan
#'
#' Their order is the order of the `vint` variables in the model.
#' @param st The tree structure from [.cd_delay_structure()].
#' @return Character vector of column names.
#' @keywords internal
.cd_vint_cols <- function(st) {
  n_e <- length(st$events)
  return(c(
    "cd_pathway", "cd_tobs", "cd_tref", "cd_win",
    paste0("cd_d", seq_len(n_e)), "cd_stratum"
  ))
}

#' @method assert_epidist epidist_chronodist_model
#' @importFrom epidist assert_epidist
#' @export
assert_epidist.epidist_chronodist_model <- function(data, ...) {
  checkmate::assert_data_frame(data)
  cols <- .cd_vint_cols(attr(data, "structure"))
  checkmate::assert_names(names(data), must.include = c(cols, "y", "n"))
  for (col in cols) {
    checkmate::assert_integerish(data[[col]], any.missing = FALSE)
  }
  checkmate::assert_numeric(data$n, lower = 0)
  return(invisible(NULL))
}

#' Check if an object is an `epidist_chronodist_model`
#' @param data An object.
#' @return A logical.
#' @family chronodist_model
#' @export
#' @examples
#' delays <- chronodist_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' is_epidist_chronodist_model(as_epidist_chronodist_model(ll, delays))
#' is_epidist_chronodist_model(ll)
is_epidist_chronodist_model <- function(data) {
  return(inherits(data, "epidist_chronodist_model"))
}
