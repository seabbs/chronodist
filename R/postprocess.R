#' Posterior draws of each delay
#'
#' Evaluates every delay's distributional parameters for the rows of
#' `newdata`. The mean, standard deviation and any quantiles of each
#' (untruncated) delay distribution are added with
#' [epidist::add_summaries()], as for other `epidist` models.
#'
#' The draws are in the long format of `tidybayes`, with one row per draw,
#' row of `newdata` and delay, so they work with `tidybayes` and `ggdist`
#' summaries such as `ggdist::median_qi()`.
#'
#' @param object A fit from [epidist::epidist()] with an
#'   `epidist_chronodist_model`.
#' @param newdata Rows to evaluate the parameters at. Defaults to one row
#'   per stratum of the variables in the model's formulas, from
#'   [epidist::epidist_strata()]. The day of the root curve, `root_day`, is
#'   left out, as the curve is shared by every row.
#' @param ndraws Number of posterior draws. `NULL` uses all of them. With a
#'   subset, `.chain` and `.iteration` are `NA`, as in `tidybayes`.
#' @param probs Optional quantiles of each delay to add, passed to
#'   [epidist::add_summaries()]. A column `q50` holds the median, for
#'   example.
#' @return A data frame with the strata columns of `newdata` (the variables
#'   in the model's formulas), then `.row` (the row of `newdata`),
#'   `.chain`, `.iteration`, `.draw`, `delay`, `from`, `to`,
#'   `delay_pathways` (the pathways the delay applies to), `family`, the
#'   delay's distributional parameters in the family's own names (for
#'   example `mu` and `sigma`), `mean`, `sd` and any quantiles.
#'   Parameters a delay's family does not have are `NA`. It has the
#'   `chronodist_delay_draws` class, which gives it
#'   [plot()][plot.chronodist_delay_draws] and `autoplot()` methods.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' draws <- chronodist_delay_draws(fit, ndraws = 100)
#' head(draws)
#' }
#' @export
chronodist_delay_draws <- function(object, newdata = NULL, ndraws = NULL,
                                   probs = NULL) {
  fit_data <- .cd_fit_data(object)
  if (is.null(newdata)) newdata <- .cd_default_newdata(object)
  pp <- .cd_prepare(object, newdata, ndraws)
  return(.cd_delay_draws(
    pp$prep, fit_data, pp$index, seq_len(nrow(newdata)), probs,
    strata = .cd_strata_cols(object, newdata)
  ))
}

#' The delay family of a `chronodist` fit, for `epidist`
#'
#' The post-processing of `epidist`, such as
#' [epidist::delay_summary_draws()] and [epidist::add_summaries()], reads
#' one delay family from a fit. For a `chronodist` fit this is the family of
#' the first delay, whose parameters keep the plain names (`mu`, `sigma`,
#' ...). [chronodist_delay_draws()] summarises every delay.
#'
#' @param family The family of a fit from [epidist::epidist()] with an
#'   `epidist_chronodist_model`.
#' @param ... Not used.
#' @return A list with the first delay's distribution `name` and its
#'   distributional parameters `dpars`, from
#'   [epidist::epidist_delay_family()].
#' @family postprocess
#' @exportS3Method epidist::epidist_delay_family
epidist_delay_family.chronodist_family <- function(family, ...) {
  first <- family$chronodist$delays$family[[1]]
  return(epidist::epidist_delay_family(first))
}

#' Variables that define the strata of a fit
#'
#' The variables of the formulas of every distributional parameter, as
#' in [epidist::epidist_strata()], without the day of the root curve.
#' @param object A fit, or a list with its `data` and `formula`.
#' @return A character vector.
#' @keywords internal
.cd_strata_vars <- function(object) {
  dpars <- brms::brmsterms(object$formula)$dpars
  vars <- unique(unlist(lapply(dpars, function(x) {
    return(all.vars(x$allvars))
  })))
  return(setdiff(intersect(vars, names(object$data)), "root_day"))
}

#' Default rows to evaluate a fit at
#'
#' One row per stratum, from [epidist::epidist_strata()].
#' @inheritParams .cd_strata_vars
#' @return A data frame with the strata variables first.
#' @keywords internal
.cd_default_newdata <- function(object) {
  return(as.data.frame(
    epidist::epidist_strata(object, vars = .cd_strata_vars(object))
  ))
}

#' Strata columns of the rows a fit is evaluated at
#' @inheritParams .cd_strata_vars
#' @param newdata The rows.
#' @return A data frame of the strata variables in `newdata`, or `NULL`
#'   when there are none.
#' @keywords internal
.cd_strata_cols <- function(object, newdata) {
  vars <- intersect(.cd_strata_vars(object), names(newdata))
  if (length(vars) == 0) {
    return(NULL)
  }
  out <- as.data.frame(newdata)[vars]
  rownames(out) <- NULL
  return(out)
}

#' The draw and row columns of long draws for several rows
#'
#' Draws vary fastest, then rows, as in `tidybayes`.
#' @param index The `index` of [.cd_prepare()].
#' @param rows Rows of `newdata`.
#' @param strata `NULL` or the strata columns of `newdata`, put first.
#' @return A data frame with the strata columns, `.row` and the columns of
#'   `index`, one row per draw and row.
#' @keywords internal
.cd_long_rows <- function(index, rows, strata = NULL) {
  n_s <- nrow(index)
  out <- data.frame(
    .row = rep(rows, each = n_s),
    index[rep(seq_len(n_s), length(rows)), , drop = FALSE]
  )
  if (!is.null(strata)) {
    out <- cbind(strata[rep(rows, each = n_s), , drop = FALSE], out)
  }
  rownames(out) <- NULL
  return(out)
}

#' Draws of a distributional parameter for several rows
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @param rows Rows of `prep`.
#' @return A numeric vector with draws varying fastest, then rows.
#' @keywords internal
.cd_dpar_long <- function(prep, dpar, rows) {
  x <- brms::get_dpar(prep, dpar, i = rows)
  return(as.numeric(matrix(x, nrow = prep$ndraws, ncol = length(rows))))
}

#' Long draws of each delay from a `brmsprep`
#' @param prep A `brmsprep` object.
#' @param data The `epidist_chronodist_model` behind it.
#' @param index The `index` of [.cd_prepare()] for the draws in `prep`.
#' @param rows Rows of `prep` to use.
#' @param probs Optional quantiles, as in [chronodist_delay_draws()].
#' @param strata `NULL` or a data frame with the strata columns of each row
#'   of `prep`, put first.
#' @return A data frame as returned by [chronodist_delay_draws()].
#' @keywords internal
.cd_delay_draws <- function(prep, data, index, rows, probs = NULL,
                            strata = NULL) {
  delays <- attr(data, "delays")
  spec <- .cd_dpar_spec(data)
  long <- .cd_long_rows(index, rows, strata)
  out <- lapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    d <- data.frame(
      long,
      delay = paste(delays$from[k], "to", delays$to[k]),
      from = delays$from[k], to = delays$to[k],
      delay_pathways = toString(delays$pathway[[k]]),
      family = delays$dist[k],
      stringsAsFactors = FALSE
    )
    for (j in seq_along(fam$dpars)) {
      d[[fam$dpars[j]]] <- .cd_dpar_long(prep, spec$delay[[k]][j], rows)
    }
    return(.cd_add_summaries(d, fam, probs))
  })
  return(.cd_new_delay_draws(.cd_rbind_fill(out)))
}

#' Add delay summaries with `epidist`
#'
#' Uses [epidist::add_summaries()].
#' @param draws Draws of one delay with its parameters as columns.
#' @param family The delay's family.
#' @param probs Optional quantiles.
#' @return `draws` with `mean`, `sd` and any quantile columns, as a data
#'   frame.
#' @keywords internal
.cd_add_summaries <- function(draws, family, probs = NULL) {
  out <- as.data.frame(
    epidist::add_summaries(draws, family = family, probs = probs)
  )
  attr(out, "epidist_family") <- NULL
  attr(out, "epidist_vars") <- NULL
  return(out)
}

#' Bind data frames, filling missing columns with `NA`
#' @param x A list of data frames.
#' @return A data frame.
#' @keywords internal
.cd_rbind_fill <- function(x) {
  cols <- unique(unlist(lapply(x, names)))
  x <- lapply(x, function(d) {
    d[setdiff(cols, names(d))] <- NA_real_
    return(d[cols])
  })
  out <- do.call(rbind, x)
  rownames(out) <- NULL
  return(out)
}

#' Prepare predictions for a set of posterior draws
#'
#' Passes the draws to [brms::prepare_predictions()] and numbers them with
#' [epidist::epidist_draw_index()]. With a subset of draws, `.chain` and
#' `.iteration` are `NA`, as in `tidybayes`. With a root curve, rows for the
#' days of its window are added after those of `newdata`.
#' @param object A `brmsfit`.
#' @param newdata Data to predict for.
#' @param ndraws Number of draws, or `NULL` for all of them.
#' @return A list with `prep`, a `brmsprep`, and `index`, a data frame with
#'   columns `.chain`, `.iteration` and `.draw`.
#' @keywords internal
.cd_prepare <- function(object, newdata, ndraws = NULL) {
  if (!is.null(ndraws) && ndraws >= brms::ndraws(object)) {
    ndraws <- NULL
  }
  info <- object$family$chronodist
  if (identical(info$primary, "curve") && is.null(info$root_lq) &&
    !any(newdata$n == 0)) {
    # The root curve is read from rows holding the days of its window,
    # placed after the rows asked for.
    newdata <- rbind(
      as.data.frame(newdata), .cd_window_rows(as.data.frame(newdata), info$cd_W)
    )
  }
  prep <- brms::prepare_predictions(object, newdata = newdata, ndraws = ndraws)
  index <- as.data.frame(epidist::epidist_draw_index(object, ndraws = ndraws))
  return(list(prep = prep, index = index))
}

#' Posterior draws of the error and missingness probabilities
#'
#' The draws are in the long format of `tidybayes`, with one row per draw
#' and row of `newdata` and one column per probability.
#'
#' @inheritParams chronodist_delay_draws
#' @return A data frame with the strata columns of `newdata`, then `.row`,
#'   `.chain`, `.iteration`, `.draw`, `perror` and `pmiss`, or one
#'   `pmiss<event>` column per event.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_prob_draws(fit))
#' }
#' @export
chronodist_prob_draws <- function(object, newdata = NULL, ndraws = NULL) {
  fit_data <- .cd_fit_data(object)
  if (is.null(newdata)) newdata <- .cd_default_newdata(object)
  pp <- .cd_prepare(object, newdata, ndraws)
  return(.cd_prob_draws(
    pp$prep, fit_data, pp$index, seq_len(nrow(newdata)),
    strata = .cd_strata_cols(object, newdata)
  ))
}

#' Long draws of the error and missingness probabilities from a `brmsprep`
#' @inheritParams .cd_delay_draws
#' @return A data frame as returned by [chronodist_prob_draws()].
#' @keywords internal
.cd_prob_draws <- function(prep, data, index, rows, strata = NULL) {
  out <- .cd_long_rows(index, rows, strata)
  for (dp in c("perror", .cd_dpar_spec(data)$pmiss)) {
    out[[dp]] <- .cd_dpar_long(prep, dp, rows)
  }
  return(out)
}

#' Posterior draws of the true dates of each individual
#'
#' For each posterior draw, samples each individual's true event dates and
#' whether each recorded date is wrong, given the delays, error and
#' missingness probabilities of that draw. The draws are in the long format
#' of `tidybayes`. [chronodist_dates()] summarises the same samples.
#'
#' @param object A fit from [epidist::epidist()] with an
#'   `epidist_chronodist_model`.
#' @param data The `epidist_chronodist_model` the model was fitted to, with
#'   one row per individual. `fit$data` is aggregated to unique patterns, so
#'   pass the data from [as_epidist_chronodist_model()] instead.
#' @param ndraws Number of posterior draws to use. With a subset, `.chain`
#'   and `.iteration` are `NA`, as in `tidybayes`.
#' @return A data frame with one row per individual, event in their group
#'   and draw. Columns are `.row`, `id`, `pathway`, `event`, `.chain`,
#'   `.iteration`, `.draw`, the `recorded` date, the sampled true `date`
#'   and `error`, whether the recorded date is wrong in that draw (`NA` if
#'   it is unrecorded). A true date after the observation time means the
#'   event has not happened yet.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_date_draws(fit, data, ndraws = 20))
#' }
#' @export
chronodist_date_draws <- function(object, data, ndraws = 100) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  data <- .cd_drop_window_rows(data)
  pp <- .cd_prepare(object, data, ndraws)
  return(.cd_date_rows(pp$prep, data, function(s) {
    return(.cd_row_draws(s, pp$index))
  }))
}

#' Sample the true dates of every row and apply a function to each
#'
#' [chronodist_dates()] summarises each row as it goes rather than building
#' the long draws of [chronodist_date_draws()], which keeps it fast and small
#' for large line lists.
#' @param prep A `brmsprep` object for the rows of `data`.
#' @param data An `epidist_chronodist_model`.
#' @param fun A function of one row's samples, a list with `row`, `id`,
#'   `pathway`, `events`, `recorded` (dates), `tobs` (the row's observation
#'   time as days since 1970-01-01), `true` (a draws by events
#'   matrix of true dates as days since 1970-01-01) and `error` (a draws by
#'   events logical matrix, `NA` for unrecorded events). It returns a data
#'   frame.
#' @return The row-bound output of `fun`.
#' @keywords internal
.cd_date_rows <- function(prep, data, fun) {
  st <- attr(data, "structure")
  max_delay <- attr(data, "max_delay")
  date_mat <- as.matrix(data[paste0("cd_d", seq_along(st$events))])
  date_mat[date_mat == .cd_missing_date] <- NA
  entry <- .cd_entry_index(attr(data, "entry"), attr(data, "structure"))
  cache <- new.env()
  out <- vector("list", nrow(data))
  for (i in seq_len(nrow(data))) {
    pars <- .cd_row_pars(prep, i, cache)
    dates <- unname(date_mat[i, ])
    g <- data$cd_pathway[i]
    # A wrong date is uniform over the row's root window.
    nerr <- data$cd_win[i]
    up <- .cd_upward(
      dates, g, data$cd_tobs[i], data$cd_tref[i], data$cd_win[i], pars,
      st, max_delay, nerr,
      entry = entry
    )
    smp <- .cd_sample(dates, g, pars, st, max_delay, nerr, up)
    anchor <- as.integer(data$.anchor[i])
    ev <- which(st$active[g, ] == 1L)
    out[[i]] <- fun(list(
      row = i,
      id = if (".id" %in% names(data)) data$.id[i] else i,
      pathway = st$pathways[g],
      events = st$events[ev],
      recorded = as.Date(anchor + dates[ev]),
      tobs = as.numeric(data$.obs_time[i]),
      true = anchor + smp$true[, ev, drop = FALSE],
      error = smp$error[, ev, drop = FALSE]
    ))
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  return(out)
}

#' Long draws of one row's true dates
#' @param s One row's samples, as passed to `fun` by [.cd_date_rows()].
#' @param index The `index` of [.cd_prepare()] for the draws.
#' @return A data frame as returned by [chronodist_date_draws()].
#' @keywords internal
.cd_row_draws <- function(s, index) {
  n_s <- nrow(s$true)
  n_ev <- length(s$events)
  return(data.frame(
    .row = s$row, id = s$id, pathway = s$pathway,
    event = rep(s$events, each = n_s),
    index[rep(seq_len(n_s), n_ev), , drop = FALSE],
    recorded = rep(s$recorded, each = n_s),
    date = as.Date(as.vector(s$true)),
    error = as.vector(s$error),
    stringsAsFactors = FALSE
  ))
}

#' Summarise the true dates of each individual
#'
#' Summarises the same samples as [chronodist_date_draws()]. This gives the
#' same outputs as `chronofix`: the posterior probability that each recorded
#' date is wrong and a posterior for every true date, including those that
#' are missing or wrong. It also gives the probability that an unrecorded
#' event has already happened.
#'
#' @inheritParams chronodist_date_draws
#' @param thresholds Posterior error probabilities above which a recorded
#'   date is a possible, likely and highly likely error, as in `chronofix`.
#' @return A data frame with one row per individual and event in their
#'   group, giving the recorded date, the posterior probability it is wrong
#'   (`p_error`), the probability the event has happened by the observation
#'   time (`p_happened`, one with `obs_time = Inf`), the posterior median
#'   (`estimate`) and 95% interval of the true date, and a `status`. The
#'   true date of an unrecorded event is summarised over
#'   the draws in which it has happened by the observation time, so an
#'   imputed date is never after it.
#'   It is `NA` if the event has not happened in any draw.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_dates(fit, data))
#' }
#' @export
chronodist_dates <- function(object, data, ndraws = 100,
                             thresholds = c(0.05, 0.5, 0.95)) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  data <- .cd_drop_window_rows(data)
  pp <- .cd_prepare(object, data, ndraws)
  out <- .cd_date_rows(pp$prep, data, .cd_row_summary)
  out$status <- .cd_status(out, thresholds)
  return(out)
}

#' Summarise one row's true dates
#' @inheritParams .cd_row_draws
#' @return A data frame as returned by [chronodist_dates()], without
#'   `status`.
#' @keywords internal
.cd_row_summary <- function(s) {
  summ <- .cd_true_summary(s$true, is.na(s$recorded), s$tobs)
  return(data.frame(
    .row = s$row, id = s$id, pathway = s$pathway, event = s$events,
    recorded = s$recorded, p_error = colMeans(s$error),
    p_happened = colMeans(s$true <= s$tobs),
    estimate = as.Date(summ$estimate), lower = as.Date(summ$lower),
    upper = as.Date(summ$upper), stringsAsFactors = FALSE
  ))
}

#' Status of each date, following `chronofix_linelist()`
#' @param x Output rows of [chronodist_dates()].
#' @param thresholds Error probability thresholds.
#' @return A character vector.
#' @keywords internal
.cd_status <- function(x, thresholds) {
  status <- rep("Correct", nrow(x))
  unrecorded <- is.na(x$recorded)
  status[unrecorded] <- "Imputed missing"
  status[unrecorded & x$p_happened < 0.5] <- "Not yet happened"
  pe <- x$p_error
  status[!unrecorded & pe >= thresholds[1]] <- "Possible error"
  status[!unrecorded & pe >= thresholds[2]] <- "Likely error"
  status[!unrecorded & pe >= thresholds[3]] <- "Highly likely error"
  return(status)
}

#' Imputed line lists
#'
#' There is no single corrected line list, only a posterior over the true
#' dates. Each imputed line list is one joint posterior draw of every
#' person's true dates, so the delays within a person are consistent.
#' Run the analysis on each
#' imputation and pool the results, for example with Rubin's rules as in
#' `mice::pool()`.
#'
#' An unrecorded event that has not happened by the observation time in a
#' draw stays `NA` in that imputation.
#'
#' `summary = "median"` instead returns a single best guess in the style of
#' `chronofix_linelist()`. Recorded dates are kept unless they are highly
#' likely errors, in which case the posterior median true date replaces
#' them. Missing dates are imputed with the posterior median when the event
#' has probably happened. This understates the uncertainty, so it warns.
#'
#' @inheritParams chronodist_date_draws
#' @param m Number of imputations, each from a different posterior draw.
#'   If the fit has fewer draws, it warns and uses all of them.
#' @param summary `"none"`, the default, for `m` imputed line lists, or
#'   `"median"` for a single best guess.
#' @param ... With `summary = "median"`, passed to [chronodist_dates()], for
#'   example `ndraws`.
#' @return By default a data frame in long format with one row per
#'   imputation and person. Columns are `.imputation`, `.chain`,
#'   `.iteration`, `.draw`, `id`, `pathway` and one date column per event.
#'   With `summary = "median"` a data frame with one row per person and, for
#'   each event, the corrected date and its status.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_linelist(fit, data, m = 5))
#' chronodist_linelist(fit, data, summary = "median")
#' }
#' @export
chronodist_linelist <- function(object, data, m = 10,
                                summary = c("none", "median"), ...) {
  checkmate::assert_class(data, "epidist_chronodist_model")
  data <- .cd_drop_window_rows(data)
  summary <- match.arg(summary)
  if (summary == "median") {
    cli::cli_warn(c(
      "A single best-guess line list understates the uncertainty in the
       corrected and imputed dates.",
      i = "Use the default imputations and pool results over them."
    ))
    return(.cd_median_linelist(chronodist_dates(object, data, ...)))
  }
  checkmate::assert_count(m, positive = TRUE)
  pp <- .cd_prepare(object, data, m)
  if (nrow(pp$index) < m) {
    cli::cli_warn(c(
      "{.arg m} is {m} but the fit has only {nrow(pp$index)} posterior draws.",
      i = "Returning {nrow(pp$index)} imputations."
    ))
  }
  return(.cd_imputations(pp$prep, data, pp$index))
}

#' Imputed line lists from a `brmsprep`
#' @inheritParams .cd_delay_draws
#' @return A data frame as returned by [chronodist_linelist()].
#' @keywords internal
.cd_imputations <- function(prep, data, index) {
  long <- .cd_date_rows(prep, data, function(s) {
    true <- s$true
    later <- sweep(true > s$tobs, 2, is.na(s$recorded), "&")
    true[later] <- NA
    n_s <- nrow(true)
    return(data.frame(
      .imputation = rep(seq_len(n_s), length(s$events)),
      .row = s$row, id = s$id, pathway = s$pathway,
      event = rep(s$events, each = n_s),
      date = as.Date(as.vector(true)), stringsAsFactors = FALSE
    ))
  })
  wide <- as.data.frame(
    tidyr::pivot_wider(long, names_from = "event", values_from = "date")
  )
  wide <- wide[order(wide$.imputation, wide$.row), ]
  out <- cbind(
    .imputation = wide$.imputation, index[wide$.imputation, , drop = FALSE],
    wide[setdiff(names(wide), c(".imputation", ".row"))]
  )
  rownames(out) <- NULL
  return(out)
}

#' A single best-guess line list
#' @param dates Output of [chronodist_dates()].
#' @return A data frame as returned by `chronodist_linelist(summary =
#'   "median")`.
#' @keywords internal
.cd_median_linelist <- function(dates) {
  to_fix <- dates$status %in% c("Highly likely error", "Imputed missing")
  dates$corrected <- dates$recorded
  dates$corrected[to_fix] <- dates$estimate[to_fix]
  out <- as.data.frame(tidyr::pivot_wider(
    dates[c(".row", "id", "pathway", "event", "corrected", "status")],
    names_from = "event", values_from = c("corrected", "status"),
    names_glue = "{event}_{.value}", names_vary = "slowest"
  ))
  names(out) <- sub("_corrected$", "", names(out))
  out$.row <- NULL
  return(out)
}

#' Posterior median and 95% interval of each event's true date
#'
#' The median and interval are quantiles of type 1, so each is a date.
#' For an unrecorded event the summary is over the draws in which the
#' event has happened by the observation time, as that is the date a
#' missing event would be imputed with.
#' @param true_ev Matrix of true date draws, draws by events.
#' @param unrecorded Logical, whether each event is unrecorded.
#' @param tobs Observation time on the same scale as `true_ev`.
#' @return A list of numeric vectors `estimate`, `lower` and `upper`.
#' @keywords internal
.cd_true_summary <- function(true_ev, unrecorded, tobs) {
  n_ev <- ncol(true_ev)
  out <- list(
    estimate = rep(NA_real_, n_ev), lower = rep(NA_real_, n_ev),
    upper = rep(NA_real_, n_ev)
  )
  for (e in seq_len(n_ev)) {
    x <- true_ev[, e]
    if (unrecorded[e]) {
      x <- x[x <= tobs]
    }
    if (length(x) == 0) {
      next
    }
    qs <- stats::quantile(x, c(0.5, 0.025, 0.975), type = 1, names = FALSE)
    out$estimate[e] <- qs[1]
    out$lower[e] <- qs[2]
    out$upper[e] <- qs[3]
  }
  return(out)
}

#' Get a distributional parameter as a vector of draws
#' @param prep A `brmsprep` object.
#' @param dpar Parameter name.
#' @param i Row.
#' @return A numeric vector of draws.
#' @keywords internal
.cd_get_dpar <- function(prep, dpar, i) {
  x <- brms::get_dpar(prep, dpar, i = i)
  if (length(x) == 1) x <- rep(x, prep$ndraws)
  return(as.numeric(x))
}

#' The `epidist_chronodist_model` behind a fit
#' @param object A fit.
#' @return The fitted data with its attributes.
#' @keywords internal
.cd_fit_data <- function(object) {
  return(.cd_set_attrs(object$data, .cd_info(object)))
}

#' Posterior draws of the root curve
#'
#' The prior on the date of the root event fitted with
#' `primary = "curve"` in [as_epidist_chronodist_model()]. It is the share
#' of root events, usually onsets, on each day of the root window, among
#' individuals who would be in the line list without truncation. The draws
#' are in the long format of `tidybayes`.
#'
#' @inheritParams chronodist_delay_draws
#' @inheritParams chronodist_date_draws
#' @return A data frame with columns `.chain`, `.iteration`, `.draw`,
#'   `date` and `prior`, the probability of the root falling on that date.
#'   Each draw's `prior` sums to one over the root window.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- chronodist_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_chronodist(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_chronodist_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(chronodist_root_draws(fit, ndraws = 20))
#' }
#' @export
chronodist_root_draws <- function(object, ndraws = NULL) {
  info <- .cd_fit_data(object)
  if (!identical(attr(info, "primary"), "curve")) {
    cli::cli_abort(
      "{.arg object} has no root curve.
       Fit it with {.code primary = \"curve\"}."
    )
  }
  pp <- .cd_prepare(object, object$data[1, , drop = FALSE], ndraws)
  lq <- .cd_row_pars(pp$prep, 1L)$lroot
  W <- ncol(lq)
  n_s <- nrow(lq)
  return(data.frame(
    pp$index[rep(seq_len(n_s), W), , drop = FALSE],
    date = rep(attr(info, "date_min") + seq_len(W) - 1L, each = n_s),
    prior = as.vector(exp(lq)),
    row.names = NULL
  ))
}

#' Drop the rows that hold the days of the root window
#'
#' A fit with a smooth root curve has one row per day of the root window,
#' with no individuals (see [.cd_window_rows()]). They are dropped when such
#' data, for example `fit$data`, are passed to the date functions.
#' @param data An `epidist_chronodist_model`.
#' @return `data` without rows whose weight `n` is zero.
#' @keywords internal
.cd_drop_window_rows <- function(data) {
  keep <- data$n != 0
  if (all(keep)) {
    return(data)
  }
  out <- data[keep, , drop = FALSE]
  rownames(out) <- NULL
  return(.cd_set_attrs(out, .cd_extra_attrs(data)))
}
