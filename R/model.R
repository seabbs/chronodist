#' The `chronodist` model as an `epidist` model type
#'
#' `chronodist` registers a model for line lists with several event dates per
#' individual as an [epidist::epidist()] model type. The model follows
#' `chronofix`. True event dates are linked by delays on a tree. A recorded
#' date is wrong with probability `perror`, in which case it is uniform over
#' the possible dates. Dates may be missing. Rather than sampling the true
#' dates and error indicators, the likelihood sums over them, in closed form
#' for trees of depth one or two and on a daily grid otherwise, so the model
#' can be fitted by `brms` with Hamiltonian Monte Carlo.
#'
#' The distributional parameters are, for each delay, its location and second
#' parameter (see [chronodist_delays()]), `perror` (logit link), `pmiss`
#' (logit link, or one `pmiss<event>` per event with
#' `pmiss_by_event = TRUE`), `pgrowth` (identity link, with
#' `primary = "expgrowth"`) and `lroot`, the log root curve (with
#' `primary = "curve"`). Each takes a `brms` formula, for example
#' `brms::bf(mu ~ 1, muhd ~ age, perror ~ site)`.
#'
#' Every delay is discretised to daily dates with the double censored
#' distributions of `primarycensored`, truncated at `max_delay`. Chaining
#' daily distributions through an unrecorded intermediate event ignores the
#' time within that day, which is an approximation.
#'
#' @name chronodist-model
#' @keywords internal
NULL

#' @method epidist_family_model epidist_chronodist_model
#' @importFrom epidist epidist_family_model
#' @export
epidist_family_model.epidist_chronodist_model <- function(data, family, ...) {
  delays <- attr(data, "delays")
  attr(data, "delays") <- .cd_set_families(
    delays, .cd_delay_families(family, delays)
  )
  spec <- .cd_dpar_spec(data)
  n_vint <- length(.cd_vint_cols(attr(data, "structure")))
  fam <- brms::custom_family(
    "chronodist",
    dpars = spec$dpars, links = spec$links,
    lb = spec$lb, ub = spec$ub,
    type = "int",
    # The row data are sliced to the rows brms passes to the likelihood, so
    # the same call works with and without `reduce_sum` threading.
    vars = c(
      paste0("vint", seq_len(n_vint), "[start:end]"), "vreal1[start:end]",
      "cd_active", "cd_parent", "cd_pdelay", "cd_order", "cd_depth",
      "cd_srange", "cd_spaths", "cd_spmf", "cd_D", "cd_NF", "cd_entry",
      "cd_pairs", "cd_pair",
      "cd_closed", "cd_lags", "cd_tails", "cd_lagid", "cd_tailid",
      "cd_cfcol", "cd_root", "cd_basis", "cd_offset", "cd_far", "cd_late",
      "cd_kids",
      "cd_below", "start", "primary_params",
      if (identical(attr(data, "primary"), "curve")) "cd_lq"
    ),
    loop = FALSE,
    log_lik = .cd_log_lik,
    posterior_predict = .cd_posterior_predict
  )
  fam$chronodist <- c(.cd_info(data), list(spec = spec))
  # The class gives `epidist` the delay family behind it, through
  # `epidist_delay_family.chronodist_family()`.
  class(fam) <- c("chronodist_family", class(fam))
  return(fam)
}

#' Attributes of an `epidist_chronodist_model` kept with a fit
#' @return Character vector of attribute names.
#' @keywords internal
.cd_attrs <- function() {
  return(c(
    "delays", "structure", "obs_time", "date_min",
    "max_delay", "primary", "pmiss_by_event",
    "entry", "cd_W", "root_lq"
  ))
}

#' The settings of a `chronodist` model
#'
#' The settings are the attributes named in [.cd_attrs()]. Data keep them
#' as attributes. The family keeps them in `chronodist`, as do a fit and a
#' `brmsprep` through their family.
#' @param x An `epidist_chronodist_model`, or anything
#'   [.cd_family_info()] takes.
#' @param fit `NULL`, or anything [.cd_family_info()] takes. Its delays,
#'   which carry the fitted families, replace those of `x`.
#' @return A named list.
#' @keywords internal
.cd_info <- function(x, fit = NULL) {
  info <- if (is.data.frame(x)) attributes(x) else .cd_family_info(x)
  info <- info[intersect(.cd_attrs(), names(info))]
  if (!is.null(fit)) {
    info$delays <- .cd_family_info(fit)$delays
  }
  return(info)
}

#' What the `chronodist` family keeps of a model
#'
#' @param x A `chronodist` family, or an object with one as its `family`,
#'   such as a `brmsfit` or a `brmsprep`.
#' @return The settings in [.cd_attrs()] and `spec`, the output of
#'   [.cd_dpar_spec()].
#' @keywords internal
.cd_family_info <- function(x) {
  # A family's own `family` element is its name.
  fam <- if (is.list(x$family)) x$family else x
  info <- fam$chronodist
  if (is.null(info)) {
    cli::cli_abort(
      "Not from an {.cls epidist_chronodist_model}: no settings in the family."
    )
  }
  return(info)
}

#' Set attributes from a list
#'
#' @param x An object.
#' @param attrs A named list of attributes.
#' @param overwrite Whether to replace attributes `x` already has.
#' @return `x` with the attributes set.
#' @keywords internal
.cd_set_attrs <- function(x, attrs, overwrite = TRUE) {
  for (a in names(attrs)) {
    if (overwrite || is.null(attr(x, a))) attr(x, a) <- attrs[[a]]
  }
  return(x)
}

#' Attributes of a data frame other than its names, row names and class
#'
#' @param x A data frame.
#' @return A named list.
#' @keywords internal
.cd_extra_attrs <- function(x) {
  attrs <- attributes(x)
  return(attrs[setdiff(names(attrs), c("names", "row.names", "class"))])
}

#' Distributional parameters of a `chronodist` model
#' @param data An `epidist_chronodist_model`.
#' @return A list with `dpars`, `links`, `lb`, `ub` and `delay` (the
#'   parameter names of each delay).
#' @keywords internal
.cd_dpar_spec <- function(data) {
  delays <- attr(data, "delays")
  delay_dpars <- .cd_delay_dpars(delays)
  links <- unlist(lapply(delays$family, function(f) {
    return(c(f$link, f$other_links))
  }))
  delay_lb <- unlist(lapply(delays$family, function(f) {
    return(c(NA_real_, as.numeric(lapply(f$other_bounds, `[[`, "lb"))))
  }))
  dpars <- c(unlist(delay_dpars), "perror")
  links <- c(links, "logit")
  pmiss <- .cd_pmiss_names(data)
  dpars <- c(dpars, pmiss)
  links <- c(links, rep("logit", length(pmiss)))
  primary <- epidist::epidist_primary(.cd_primary_name(data))
  lb <- c(delay_lb, rep(NA_real_, length(dpars) - length(delay_lb)))
  ub <- rep(NA_real_, length(dpars))
  dpars <- c(dpars, primary$dpars)
  links <- c(links, primary$links)
  lb <- c(lb, as.numeric(lapply(primary$bounds, `[[`, "lb")))
  ub <- c(ub, as.numeric(lapply(primary$bounds, `[[`, "ub")))
  if (.cd_smooth_curve(data)) {
    dpars <- c(dpars, "lroot")
    links <- c(links, "identity")
    lb <- c(lb, NA_real_)
    ub <- c(ub, NA_real_)
  }
  prob <- dpars %in% c("perror", pmiss)
  lb[prob] <- 0
  ub[prob] <- 1
  return(list(
    dpars = dpars, links = links, lb = lb, ub = ub, delay = delay_dpars,
    pmiss = pmiss
  ))
}

#' Whether a `chronodist` model has a smooth root curve
#' @param data An `epidist_chronodist_model`.
#' @return `TRUE` with `primary = "curve"`, and `FALSE` otherwise or for a
#'   fixed root curve.
#' @keywords internal
.cd_smooth_curve <- function(data) {
  return(
    identical(attr(data, "primary"), "curve") &&
      is.null(attr(data, "root_lq"))
  )
}

#' Missingness dpar names of a `chronodist` model
#' @param data An `epidist_chronodist_model`.
#' @return `"pmiss"` when shared, or one name per event, in event order.
#' @keywords internal
.cd_pmiss_names <- function(data) {
  if (isTRUE(attr(data, "pmiss_by_event"))) {
    return(.cd_pmiss_dpars(attr(data, "structure")$events))
  }
  return("pmiss")
}

#' Per-event missingness dpar names
#' @param events Event names.
#' @return `pmiss` followed by the lower case letters of each event name.
#' @keywords internal
.cd_pmiss_dpars <- function(events) {
  key <- .cd_name_key(events)
  if (!all(nzchar(key)) || anyDuplicated(key)) {
    cli::cli_abort(c(
      "Event names must give unique missingness parameter names.",
      i = paste(
        "They use only the lower case letters of each event name.",
        "Rename the events, or set {.code pmiss_by_event = FALSE}."
      )
    ))
  }
  return(paste0("pmiss", key))
}

#' @method epidist_formula_model epidist_chronodist_model
#' @importFrom epidist epidist_formula_model
#' @export
epidist_formula_model.epidist_chronodist_model <- function(data, formula,
                                                           ...) {
  vint <- toString(.cd_vint_cols(attr(data, "structure")))
  lhs <- stats::as.formula(
    paste0("y | vreal(n) + vint(", vint, ") ~ .")
  )
  formula <- stats::update(formula, lhs)
  if (.cd_smooth_curve(data)) {
    if (is.null(formula$pforms$lroot)) {
      # Five basis functions, cut to the days of a short window.
      k <- min(5L, attr(data, "cd_W"))
      formula <- formula + brms::lf(
        stats::as.formula(sprintf("lroot ~ s(root_day, k = %d)", k))
      )
    }
    formula$pforms$lroot <- .cd_inline_curve_vars(formula$pforms$lroot)
    .cd_check_curve_formula(formula$pforms$lroot)
  }
  return(formula)
}

#' Put the values of variables into the formula of a smooth root curve
#'
#' The curve's basis is built away from the user's environment, so a
#' variable such as `k` in `s(root_day, k = k)` would not be found there.
#' Numeric variables found in the formula's environment are replaced by
#' their values.
#' @param f The `lroot` formula.
#' @return The formula with those variables replaced.
#' @keywords internal
.cd_inline_curve_vars <- function(f) {
  env <- environment(f)
  vars <- setdiff(all.vars(f), c("lroot", "root_day"))
  vals <- Filter(
    is.numeric,
    mget(vars, envir = env, inherits = TRUE, ifnotfound = list(NULL))
  )
  if (length(vals) == 0) {
    return(f)
  }
  out <- do.call(substitute, list(f, vals))
  return(stats::as.formula(out, env = env))
}

#' Check the formula of a smooth root curve
#'
#' The curve is computed once on the days of its window from the smooths'
#' basis (see [.cd_stan_lq()]), so it takes only smooths of `root_day`.
#' @param f The `lroot` formula.
#' @return `NULL`, invisibly. Errors otherwise.
#' @keywords internal
.cd_check_curve_formula <- function(f) {
  extra <- setdiff(all.vars(f), c("lroot", "root_day"))
  if (length(extra) > 0) {
    cli::cli_abort(c(
      "The root curve {.code lroot} can only depend on {.code root_day}.",
      x = "It uses {.val {extra}}."
    ))
  }
  smooths <- attr(stats::terms(f), "term.labels")
  if (length(smooths) == 0 || !all(grepl("^(s|t2)\\(", smooths))) {
    cli::cli_abort(c(
      "The root curve {.code lroot} must be made of smooths, such as
      {.code s(root_day)}.",
      x = "It has {.val {smooths}}."
    ))
  }
  return(invisible(NULL))
}

#' @method epidist_transform_data_model epidist_chronodist_model
#' @importFrom epidist epidist_transform_data_model
#' @export
epidist_transform_data_model.epidist_chronodist_model <- function(data,
                                                                  family,
                                                                  formula,
                                                                  ...) {
  # The delay families were resolved with the family, and the prior and
  # Stan code read them from the data.
  data <- .cd_set_attrs(data, .cd_info(data, family))
  vint <- .cd_vint_cols(attr(data, "structure"))
  vars <- setdiff(
    all.vars(brms::brmsterms(formula)$allvars),
    c("y", "n", vint)
  )
  covs <- intersect(vars, names(data))
  by_cols <- unique(c("y", setdiff(vint, "cd_stratum"), covs))
  agg <- .cd_aggregate(data, by_cols)
  # The root curve is shared by every row, so the day of its window does
  # not split rows into strata.
  agg <- .cd_order_strata(agg, data, formula, setdiff(covs, "root_day"))
  if (.cd_smooth_curve(data)) {
    agg <- rbind(agg, .cd_window_rows(agg, attr(data, "cd_W")))
  }
  agg <- .cd_set_attrs(agg, .cd_extra_attrs(data))
  class(agg) <- class(data)
  n_agg <- sum(agg$n > 0)
  if (n_agg < nrow(data)) {
    cli::cli_inform(
      "Aggregated {nrow(data)} individuals to {n_agg} unique patterns."
    )
  }
  return(agg)
}

#' Sum the rows of a data set that share every model column
#' @param data An `epidist_chronodist_model`.
#' @param by_cols The columns rows must share.
#' @return A data frame with `by_cols` and `n`, the number of individuals.
#' @keywords internal
.cd_aggregate <- function(data, by_cols) {
  agg <- stats::aggregate(
    data["n"],
    by = data[by_cols], FUN = sum, drop = TRUE
  )
  return(agg[c(by_cols, "n")])
}

#' Sort aggregated rows into strata
#'
#' Rows sharing covariates share every distributional parameter, so the
#' delay distributions are computed once per stratum. The normaliser and
#' the range of wrong dates also depend on the row's root window, and on
#' whether it is truncated. Rows are sorted by stratum, so a threaded slice
#' touches few strata. Strata are ordered by each delay's pmf, fewest pmfs
#' first, so neighbouring strata share most of them and the lpmf rebuilds a
#' delay's pmf only when it changes.
#' @param agg Aggregated rows from [.cd_aggregate()].
#' @param data The `epidist_chronodist_model` behind them.
#' @param formula The model formula.
#' @param covs The covariates that split rows into strata.
#' @return `agg` sorted, with `cd_stratum` and the attributes `cd_srow`, the
#'   first row of each stratum, and `cd_spmf`, the pmf of each delay in each
#'   stratum.
#' @keywords internal
.cd_order_strata <- function(agg, data, formula, covs) {
  key <- .cd_key(c(covs, "cd_win"), agg)
  key <- paste(key, .cd_is_inf(agg$cd_tobs), sep = "\r")
  # Each delay's pmf depends only on the covariates of its own parameters.
  dkey <- lapply(.cd_delay_vars(data, formula, covs), .cd_key, data = agg)
  first <- function(k) {
    return(match(k, unique(k)))
  }
  n_pmf <- vapply(dkey, function(k) length(unique(k)), integer(1))
  ord <- do.call(
    order, c(lapply(dkey[order(n_pmf)], first), list(first(key)))
  )
  agg <- agg[ord, , drop = FALSE]
  key <- key[ord]
  rownames(agg) <- NULL
  agg$cd_stratum <- match(key, unique(key))
  srow <- match(unique(key), key)
  attr(agg, "cd_srow") <- srow
  attr(agg, "cd_spmf") <- matrix(
    vapply(dkey, function(k) first(k[ord])[srow], integer(length(srow))),
    nrow = length(srow)
  )
  return(agg)
}

#' Key of each row from some of its columns
#' @param data A data frame.
#' @param cols Column names.
#' @return A character vector, `"1"` for every row without columns.
#' @keywords internal
.cd_key <- function(cols, data) {
  if (length(cols) == 0) {
    return(rep("1", nrow(data)))
  }
  return(do.call(paste, c(unname(as.list(data[cols])), sep = "\r")))
}

#' Covariates each delay's pmf depends on
#'
#' The covariates of the formulas of the delay's own parameters, and with
#' `primary = "expgrowth"` those of `pgrowth`, which shapes every pmf. A
#' non-linear formula takes every covariate.
#' @param data An `epidist_chronodist_model`.
#' @param formula The model formula.
#' @param covs Every covariate of the model.
#' @return A list with the covariates of each delay.
#' @keywords internal
.cd_delay_vars <- function(data, formula, covs) {
  bterms <- brms::brmsterms(formula)$dpars
  vars_of <- function(dpars) {
    out <- lapply(dpars, function(dp) {
      bt <- bterms[[dp]]
      if (is.null(bt)) {
        return(character(0))
      }
      if (!inherits(bt, "btl")) {
        return(covs)
      }
      return(intersect(all.vars(bt$allvars), covs))
    })
    return(unique(unlist(out)))
  }
  primary <- epidist::epidist_primary(.cd_primary_name(data))
  spec <- .cd_dpar_spec(data)
  return(lapply(spec$delay, function(dpars) {
    return(vars_of(c(dpars, primary$dpars)))
  }))
}

#' Default priors of the `chronodist` model
#'
#' The one place the model's default priors are set, on the link scale of
#' each parameter. They are listed in [as_epidist_chronodist_model()].
#' @return A named list of prior strings: `delay_mu` and `delay_other` for
#'   delay parameters without an `epidist` family prior, `perror`, `pmiss`
#'   (each missingness probability), `pgrowth` and `lroot_sds` (the standard
#'   deviation of the root curve smooth).
#' @keywords internal
.cd_priors <- function() {
  return(list(
    delay_mu = "normal(1.5, 1)",
    delay_other = "normal(0, 1)",
    perror = "normal(-3, 1.5)",
    pmiss = "normal(-2, 1.5)",
    pgrowth = "normal(0, 0.25)",
    lroot_sds = "normal(0, 1)"
  ))
}

#' @method epidist_model_prior epidist_chronodist_model
#' @importFrom epidist epidist_model_prior
#' @export
epidist_model_prior.epidist_chronodist_model <- function(data, formula, ...) {
  spec <- .cd_dpar_spec(data)
  defaults <- .cd_priors()
  intercept <- function(dpar, prior = defaults[[dpar]]) {
    return(brms::prior_string(prior, class = "Intercept", dpar = dpar))
  }
  prior <- c(
    list(.cd_delay_priors(attr(data, "delays")), intercept("perror")),
    lapply(spec$pmiss, intercept, prior = defaults$pmiss)
  )
  if ("pgrowth" %in% spec$dpars) {
    prior <- c(prior, list(intercept("pgrowth")))
  }
  if ("lroot" %in% spec$dpars) {
    # The curve is normalised over its window, so its level has no effect.
    prior <- c(prior, list(
      intercept("lroot", "constant(0)"),
      brms::prior_string(defaults$lroot_sds, class = "sds", dpar = "lroot")
    ))
  }
  return(Reduce(`+`, prior))
}

#' @method epidist_stancode epidist_chronodist_model
#' @importFrom epidist epidist_stancode
#' @export
epidist_stancode.epidist_chronodist_model <- function(data, family, formula,
                                                      ...) {
  st <- attr(data, "structure")
  seq_pairs <- .cd_pairs(st)
  ix <- .cd_data_index(data)
  tabs <- .cd_tables(
    st, nrow(attr(data, "delays")), any(ix$far[data$n > 0] == 0L), seq_pairs
  )
  strata <- .cd_strata(data)
  kids <- .cd_kids(st)
  # Integer data: scalars, then arrays with their dimensions. The arrays are
  # passed to the lpmf in this order.
  scalars <- list(
    cd_G = nrow(st$active), cd_E = ncol(st$active),
    cd_S = length(.cd_srow(data)), cd_K = ncol(strata$pmf),
    cd_D = attr(data, "max_delay"),
    cd_entry = .cd_entry_index(attr(data, "entry"), st),
    cd_P = nrow(seq_pairs$pairs), cd_NL = nrow(tabs$lags),
    cd_NR = nrow(tabs$tails), cd_NB = nrow(tabs$lagid),
    cd_NF = as.integer(nrow(st$active) * 2L^ncol(st$active))
  )
  arrays <- list(
    cd_active = list(st$active, "cd_G, cd_E"),
    cd_parent = list(st$parent, "cd_G, cd_E"),
    cd_pdelay = list(st$pdelay, "cd_G, cd_E"),
    cd_order = list(st$order, "cd_G, cd_E"),
    cd_depth = list(as.array(st$depth), "cd_G"),
    cd_srange = list(strata$range, "cd_S, 2"),
    cd_spaths = list(strata$paths, "cd_S, cd_G"),
    cd_spmf = list(strata$pmf, "cd_S, cd_K"),
    cd_pairs = list(seq_pairs$pairs, "cd_P, 2"),
    cd_pair = list(seq_pairs$index, "cd_G, cd_E"),
    cd_closed = list(as.array(seq_pairs$closed), "cd_G"),
    cd_lags = list(tabs$lags, "cd_NL, 2"),
    cd_tails = list(tabs$tails, "cd_NR, 2"),
    cd_lagid = list(tabs$lagid, "cd_NB, cd_NB"),
    cd_tailid = list(tabs$tailid, "cd_NB, cd_NB + 1"),
    cd_cfcol = list(ix$cfcol, "N, cd_E"),
    cd_root = list(ix$root, "N, 2"),
    cd_basis = list(ix$basis, "N, 2, 5"),
    cd_offset = list(ix$offset, "N, 2, 5"),
    cd_far = list(as.array(ix$far), "N"),
    cd_late = list(as.array(ix$late), "N"),
    cd_kids = list(kids$kids, "cd_G, cd_E"),
    cd_below = list(kids$below, "cd_G, cd_E")
  )
  sv <- Reduce(`+`, c(
    list(
      brms::stanvar(block = "functions", scode = .cd_pcd_stan_functions()),
      brms::stanvar(block = "functions", scode = .cd_stan_functions()),
      brms::stanvar(block = "functions", scode = .cd_stan_lpmf(data))
    ),
    lapply(names(scalars), function(name) {
      return(brms::stanvar(
        x = scalars[[name]], name = name, scode = sprintf("int %s;", name)
      ))
    }),
    unname(Map(function(name, a) {
      return(.cd_int_array_stanvar(a[[1]], name, a[[2]]))
    }, names(arrays), arrays)),
    list(
      brms::stanvar(
        block = "parameters", scode = "array[0] real primary_params;",
        pll_args = "array[] real primary_params"
      ),
      # With threading brms passes `start` and `end` to the likelihood.
      # Without it, the likelihood takes every row.
      brms::stanvar(
        block = "model", position = "start",
        scode = "int start = 1;\n  int end = N;"
      )
    )
  ))
  if (identical(attr(data, "primary"), "curve")) {
    sv <- sv + .cd_stan_lq(data, formula)
  }
  return(sv)
}

#' The root curve as Stan code
#'
#' The log root curve `cd_lq`, normalised over the root window, is computed
#' once per log density evaluation and passed to every slice of the
#' likelihood, so it works with `reduce_sum` threading. A fixed curve is
#' data. A smooth curve is the `lroot` smooths on the rows that hold the
#' days of the window, from the basis `brms` builds for them. Its
#' intercept is left out, as normalising removes it.
#' @param data An `epidist_chronodist_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @return A `stanvars` object.
#' @keywords internal
.cd_stan_lq <- function(data, formula) {
  W <- attr(data, "cd_W")
  sv <- brms::stanvar(x = W, name = "cd_W", scode = "int cd_W;")
  if (!.cd_smooth_curve(data)) {
    return(sv + brms::stanvar(
      x = as.array(attr(data, "root_lq")), name = "cd_lq",
      scode = "vector[cd_W] cd_lq;", pll_args = "data vector cd_lq"
    ))
  }
  rows <- which(data$n == 0)
  rows <- rows[order(data$root_day[rows])]
  # The smooth terms and their blocks, as brms numbers them.
  f <- stats::update(formula$pforms$lroot, .cd_y ~ .)
  gdata <- data.frame(root_day = data$root_day[rows], .cd_y = 0)
  blocks <- sub(
    "^Zs_", "",
    grep("^Zs_[0-9]+_[0-9]+$", names(brms::make_standata(f, gdata)),
      value = TRUE
    )
  )
  lp <- paste(
    c(
      "Xs_lroot[cd_grid] * bs_lroot",
      sprintf("Zs_lroot_%s[cd_grid] * s_lroot_%s", blocks, blocks)
    ),
    collapse = " + "
  )
  return(sv +
    .cd_int_array_stanvar(as.array(rows), "cd_grid", "cd_W") +
    brms::stanvar(
      block = "tparameters", position = "end",
      scode = sprintf("  vector[cd_W] cd_lq = log_softmax(%s);", lp),
      pll_args = "vector cd_lq"
    ))
}

#' An integer array `stanvar` that `reduce_sum` threading can pass on
#'
#' brms guesses the type of a stanvar passed to `partial_log_lik_lpmf` from
#' its data, so gives multi-dimensional arrays and arrays of length one the
#' wrong type. The type is given here.
#' @param x The data.
#' @param name The Stan name.
#' @param dims The Stan dimensions, for example `"cd_G, cd_E"`.
#' @return A `stanvars` object.
#' @keywords internal
.cd_int_array_stanvar <- function(x, name, dims) {
  commas <- strrep(",", nchar(gsub("[^,]", "", dims)))
  return(brms::stanvar(
    x = x, name = name,
    scode = sprintf("array[%s] int %s;", dims, name),
    pll_args = sprintf("data array[%s] int %s", commas, name)
  ))
}

#' The `primarycensored` Stan functions
#'
#' Loaded as Stan code (`cpp = FALSE`), so the model needs no C++ header and
#' compiles with either `brms` backend.
#' @return Stan code as a string.
#' @keywords internal
.cd_pcd_stan_functions <- function() {
  return(primarycensored::pcd_load_stan_functions(cpp = FALSE))
}

#' The generic `chronodist` Stan functions
#'
#' Prefixed by [.cd_stan_sentinels()], which the Stan file calls.
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_functions <- function() {
  path <- system.file("stan", "chronodist_functions.stan",
    package = "chronodist"
  )
  return(paste(c(.cd_stan_sentinels(), readLines(path)), collapse = "\n"))
}

#' Stan functions returning the sentinel values
#'
#' The sentinels are defined once, in R, as `.cd_inf_time` and
#' `.cd_missing_date`.
#' @return Stan code as a character vector.
#' @keywords internal
.cd_stan_sentinels <- function() {
  return(c(
    "/**",
    "  * Observation time that stands for none",
    "  * @ingroup chronodist",
    "  */",
    sprintf("int chronodist_inf_time() {\n  return %d;\n}", .cd_inf_time),
    "/**",
    "  * Value of a missing recorded date",
    "  * @ingroup chronodist",
    "  */",
    sprintf(
      "int chronodist_missing_date() {\n  return %d;\n}", .cd_missing_date
    )
  ))
}

#' Stratum representative rows
#' @param data An `epidist_chronodist_model` after
#'   [epidist::epidist_transform_data_model()].
#' @return The first row of each stratum.
#' @keywords internal
.cd_srow <- function(data) {
  return(as.integer(attr(data, "cd_srow")))
}

#' Rows, pathways and delay pmfs of each stratum
#'
#' Rows are sorted by stratum, so the rows of a stratum that hold
#' individuals are a block. The root window rows, which hold none, are left
#' out.
#' @param data An `epidist_chronodist_model` after
#'   [epidist::epidist_transform_data_model()].
#' @return A list with `range`, a matrix of each stratum's first and last
#'   row (`1` and `0` for a stratum with no such rows), `paths`, a strata
#'   by pathways matrix with `1` for each pathway with a row in the stratum,
#'   and `pmf`, a strata by delays matrix numbering the distinct pmfs of
#'   each delay. Strata with the same number share that delay's pmf.
#' @keywords internal
.cd_strata <- function(data) {
  n_s <- length(.cd_srow(data))
  n_g <- nrow(attr(data, "structure")$active)
  rng <- matrix(c(1L, 0L), n_s, 2, byrow = TRUE)
  paths <- matrix(0L, n_s, n_g)
  for (s in seq_len(n_s)) {
    i <- which(data$cd_stratum == s & data$n > 0)
    if (length(i) == 0) next
    if (any(diff(i) != 1L)) {
      cli::cli_abort("The rows of a stratum must be contiguous.")
    }
    rng[s, ] <- c(min(i), max(i))
    paths[s, unique(data$cd_pathway[i])] <- 1L
  }
  return(list(range = rng, paths = paths, pmf = attr(data, "cd_spmf")))
}

#' The `chronodist` lpmf for a given data set
#'
#' A vectorised lpmf. Each delay's daily pmf and CDF are built with
#' `primarycensored` once per stratum of rows sharing their distributional
#' parameters, along with the pmf and CDF of each pair of delays in sequence
#' that the closed form needs. So is the log probability of being in the
#' line list for each pathway, `chronodist_cond_lnorm()`, which does not
#' depend on a row's dates or observation time. Every row's recorded dates
#' are passed to `chronodist_closed_ll()` where its pathway allows, and to
#' the grid likelihood `chronodist_ll()` otherwise, less that log
#' probability, and weighted by how many individuals share them. What the
#' closed form needs from each row's dates is built once in R
#' ([.cd_row_index()]), so each row only looks it up.
#'
#' With `options(chronodist.profile = TRUE)` each stage is wrapped in a Stan
#' `profile()` block, so its time shows in `cmdstanr`'s `$profiles()`.
#' @param data An `epidist_chronodist_model`.
#' @param profile Whether to add Stan `profile()` blocks.
#' @return Stan code as a string.
#' @keywords internal
.cd_stan_lpmf <- function(data,
                          profile = getOption("chronodist.profile", FALSE)) {
  stage <- function(name, code) {
    if (!isTRUE(profile)) {
      return(code)
    }
    return(c(sprintf("  profile(\"%s\") {", name), code, "  }"))
  }
  spec <- .cd_dpar_spec(data)
  delays <- attr(data, "delays")
  n_e <- length(attr(data, "structure")$events)
  n_k <- nrow(delays)
  growth <- identical(attr(data, "primary"), "expgrowth")
  root_curve <- identical(attr(data, "primary"), "curve")
  # The code of the root prior: flat, growth or a root curve.
  root_code <- if (root_curve) 2L else as.integer(growth)
  primary <- epidist::epidist_primary_stancode(
    .cd_primary_name(data),
    index = "i"
  )
  pmf <- vapply(seq_len(n_k), function(k) {
    fam <- delays$family[[k]]
    # `primarycensored` may take a different parameterisation from the
    # family's own Stan density, as for the Stacy form of gengamma.
    native <- fam$pcd_param
    if (is.null(native)) native <- fam$param
    for (i in seq_along(fam$dpars)) {
      native <- gsub(
        paste0("\\b", fam$dpars[i], "\\b"),
        paste0(spec$delay[[k]][i], "[i]"), native
      )
    }
    return(paste(
      sprintf("      if (used[%d] && spmf[s, %d] != held[%d]) {", k, k, k),
      sprintf(
        "        pmf[%d] = chronodist_delay_pmf(D, %d, {%s}, %s);",
        k, fam$pcd_id, native, primary
      ),
      sprintf("        cdf[%d] = cumulative_sum(pmf[%d]);", k, k),
      sprintf("        held[%d] = spmf[s, %d];", k, k),
      sprintf("        kstep[%d] = step;", k),
      "      }",
      sep = "\n"
    ))
  }, character(1))
  dates <- paste0("d", seq_len(n_e))
  gr <- if (growth) "pgrowth[i]" else "0"
  lnorm_code <- c(
    "    {",
    "      int i = r;",
    "      for (h in 1:G) {",
    "        if (!gused[h]) {",
    "          continue;",
    "        }",
    "        if (tobs[i] >= chronodist_inf_time()) {",
    "          lnorm[h] = chronodist_inf_lnorm(pm, active[h]);",
    "        } else {",
    sprintf(
      paste(
        "          lnorm[h] = chronodist_cond_lnorm(pmf, parent[h],",
        "pdelay[h], order[h], entry, depth[h], win[i], %s, %d, lq,",
        "pm, D);"
      ),
      gr, root_code
    ),
    "        }",
    "      }",
    "    }"
  )
  return(paste(
    c(
      sprintf(
        "real chronodist_lpmf(array[] int y, %s,",
        toString(paste("vector", spec$dpars))
      ),
      sprintf(
        paste0(
          "    array[] int g, array[] int tobs, array[] int tref, ",
          "array[] int win, %s,"
        ),
        toString(paste("array[] int", dates))
      ),
      "    array[] int stratum, data array[] real w,",
      "    array[,] int active, array[,] int parent, array[,] int pdelay,",
      "    array[,] int order, array[] int depth,",
      "    data array[,] int srange, data array[,] int spaths,",
      "    data array[,] int spmf,",
      "    data int D, data int NF, data int entry,",
      "    data array[,] int pairs, data array[,] int pair,",
      "    data array[] int closed, data array[,] int lags,",
      "    data array[,] int tails, data array[,] int lagid,",
      "    data array[,] int tailid, data array[,] int cfcol,",
      "    data array[,] int root, data array[,,] int basis,",
      "    data array[,,] int term_offset, data array[] int far,",
      "    data array[] int late,",
      "    data array[,] int kids, data array[,] int below, int start,",
      sprintf(
        "    array[] real primary_params%s) {",
        if (root_curve) ", vector lq" else ""
      ),
      "  int N = size(y);",
      "  int last = start + N - 1;",
      "  int G = size(depth);",
      "  int P = size(pairs);",
      "  int NT = size(lags) + size(tails) + 1;",
      # Delays a slice never uses stay at zero.
      sprintf(
        "  array[%d] vector[D] pmf = rep_array(rep_vector(0, D), %d);",
        n_k, n_k
      ),
      "  array[size(pmf)] vector[D] cdf = pmf;",
      paste(
        "  array[P] vector[2 * D - 1] conv =",
        "rep_array(rep_vector(0, 2 * D - 1), P);"
      ),
      "  array[P] vector[2 * D - 1] cconv = conv;",
      sprintf(
        "  array[NT] vector[max(4 * D - 3, %d + 2 * P)] tab;", 2L * n_k
      ),
      # The pmf each delay holds, and the step at which each delay, pair
      # and table was last built, so each is built again only when it
      # changes.
      sprintf("  array[%d] int held = rep_array(0, %d);", n_k, n_k),
      sprintf("  array[%d] int kstep = rep_array(0, %d);", n_k, n_k),
      "  array[P] int pstep = rep_array(0, P);",
      "  array[NT - 1] int tstep = rep_array(0, NT - 1);",
      "  int step = 0;",
      "  array[G] real lnorm;",
      sprintf("  array[%d] int di;", n_e),
      sprintf("  vector[%d] pm;", n_e),
      sprintf("  matrix[3, %d] cf;", 3L * n_e),
      "  real rho;",
      "  real lwin;",
      "  real tgt = 0;",
      # The likelihood of roots after every recorded date, by pathway and
      # recorded pattern and by the number of days before the observation
      # time, and the step it was built at.
      "  array[NF] vector[max(depth) * (D - 1)] ftail;",
      "  array[NF] int fstep = rep_array(0, NF);",
      # The terms of each child's message that pin no recorded date, by
      # pathway and recorded pattern, which near rows look up and the
      # likelihood of roots after every recorded date is built from.
      sprintf("  array[NF, %d] vector[2 * D - 2] kfree;", n_e),
      "  array[NF] int kfstep = rep_array(0, NF);",
      "  array[0] vector[2 * D - 2] none;",
      if (!root_curve) "  vector[1] lq = rep_vector(0, 1);",
      # The root curve's weights and their running sums, for the closed
      # form.
      "  vector[num_elements(lq)] wq = exp(lq);",
      "  vector[num_elements(lq) + 1] cw = append_row(0, cumulative_sum(wq));",
      # Rows are sorted by stratum, so each stratum's rows in this slice are
      # a block, and the slice holds only strata from its first row's to
      # its largest.
      "  for (s in stratum[1]:max(stratum)) {",
      # Ternaries rather than max() and min(), which do not compile for the
      # slice bounds `reduce_sum` passes.
      "    int r = (srange[s, 1] > start ? srange[s, 1] : start) - start + 1;",
      "    int r_hi = (srange[s, 2] < last ? srange[s, 2] : last) - start + 1;",
      "    if (r > r_hi) {",
      "      continue;",
      "    }",
      "    step += 1;",
      "    array[G] int gused = spaths[s];",
      sprintf(
        "    array[%d] int used = chronodist_paths_delays(gused, active,", n_k
      ),
      sprintf("      pdelay, %d);", n_k),
      # Every parameter is shared within a stratum, so so is everything
      # built from them.
      "    {",
      "      int i = r;",
      sprintf(
        "      pm[%d] = %s[i];", seq_len(n_e), rep_len(spec$pmiss, n_e)
      ),
      if (growth) {
        c(
          "      rho = pgrowth[i];",
          "      lwin = chronodist_root_lnorm(pgrowth[i], win[i]);"
        )
      } else {
        c("      rho = 0;", "      lwin = log(win[i]);")
      },
      "    }",
      # A wrong date is uniform over the row's root window.
      "    cf = chronodist_cf_kinds(perror[r], pm, log(win[r]), entry);",
      stage("cd_pmf", c(
        "    {",
        "      int i = r;",
        pmf,
        "    }"
      )),
      stage("cd_pairs", c(
        "    for (p in 1:P) {",
        "      int k1 = pairs[p, 1];",
        "      int k2 = pairs[p, 2];",
        "      if (used[k1] && used[k2]",
        "          && pstep[p] < max(kstep[k1], kstep[k2])) {",
        "        array[2] vector[2 * D - 1] pc = chronodist_pair_pmf(",
        "          pmf[k1], pmf[k2]",
        "        );",
        "        conv[p] = pc[1];",
        "        cconv[p] = pc[2];",
        "        pstep[p] = step;",
        "      }",
        "    }"
      )),
      # A root curve sums over the root's days without the tables.
      if (!root_curve) {
        stage("cd_tables", c(
          "    {",
          "      int i = r;",
          "      array[NT - 1] int todo = chronodist_tables_todo(lags,",
          "        tails, used, pairs, kstep, tstep);",
          sprintf(
            paste(
              "      tab = chronodist_tables(tab, todo, pmf, cdf, conv,",
              "cconv, lags, tails, %s, D, used, pairs);"
            ),
            if (growth) "pgrowth[i]" else "0"
          ),
          "      for (l in 1:(NT - 1)) {",
          "        if (todo[l]) {",
          "          tstep[l] = step;",
          "        }",
          "      }",
          "    }"
        ))
      },
      "    lnorm = rep_array(0, G);",
      stage("cd_lnorm", lnorm_code),
      stage("cd_rows", c(
        "    for (i in r:r_hi) {",
        if (root_curve) {
          c(
            "      if (w[i] == 0) {",
            "        continue;",
            "      }"
          )
        },
        # Filled element by element: whole-array assignments allocate and
        # check sizes once per row.
        sprintf("      di[%d] = %s[i];", seq_len(n_e), dates),
        "      real lp;",
        "      int ri = start + i - 1;",
        "      if (closed[g[i]]) {",
        # A far row sums its early roots with no observation time. A near
        # row sums its roots up to its latest record. Both look up the
        # later roots, which make every record wrong.
        "        int fk = far[ri];",
        "        int lk = late[ri];",
        "        int t_ev = fk > 0 ? chronodist_inf_time() : tobs[i];",
        "        int tcut = tobs[i];",
        "        if (fk > 0) {",
        "          tcut -= depth[g[i]] * (D - 1);",
        "        } else if (lk > 0) {",
        "          tcut = root[ri, 2];",
        "        }",
        "        int nk = 0;",
        sprintf("        while (nk < %d && kids[g[i], nk + 1] > 0) {", n_e),
        "          nk += 1;",
        "        }",
        "        if (lk > 0 && kfstep[lk] != step) {",
        "          for (j in 1:nk) {",
        "            int e = kids[g[i], j];",
        "            kfree[lk, j] = chronodist_kid_free(e, below[g[i], e],",
        "              g[i], pair, pdelay, cfcol, ri, cf, cdf, cconv, D);",
        "          }",
        "          kfstep[lk] = step;",
        "        }",
        "        real tail = 0;",
        "        if (lk > 0 && tobs[i] > tcut) {",
        "          if (fstep[lk] != step) {",
        "            int reach = depth[g[i]] * (D - 1);",
        "            ftail[lk][1:reach] = chronodist_late_tail_closed(",
        "              kfree[lk, 1:nk], cf[2, cfcol[ri, order[g[i], 1]]],",
        sprintf(
          "              depth[g[i]], win[i], %s, %d, lq, D);",
          gr, root_code
        ),
        "            fstep[lk] = step;",
        "          }",
        "          tail = ftail[lk][tobs[i] - tcut];",
        "        }",
        "        int cached = fk == 0 && lk > 0;",
        "        lp = chronodist_closed_ll(di, g[i], t_ev, tcut, tref[i],",
        "          win[i], cfcol, root, basis, term_offset, ri,",
        "          cf, pmf, cdf, conv, cconv, tab,",
        sprintf(
          "          rho, %d, lwin, wq, cw, fk == 0, order, depth, kids,",
          root_code
        ),
        "          below, pair, pdelay, lagid, tailid, tail,",
        "          cached ? kfree[lk] : none, D);",
        "      } else {",
        "        lp = chronodist_ll(di, g[i], tobs[i], tref[i], win[i],",
        sprintf(
          "          pmf, cdf, perror[i], pm, rho, %d, lq, active, parent,",
          root_code
        ),
        "          pdelay, order, depth, D, log(win[i]), entry);",
        "      }",
        "      tgt += w[i] * (lp - lnorm[g[i]]);",
        "    }"
      )),
      "  }",
      "  return tgt;",
      "}"
    ),
    collapse = "\n"
  ))
}

#' Rows that hold the days of the root window
#'
#' One row per day of the root window, with `root_day` from `0` and a
#' weight `n` of zero, so they add nothing to the likelihood. `brms` builds
#' the basis of the smooth root curve `lroot` on these rows. Every other
#' column is copied from the first row, so the rows fall in its stratum and
#' pathway.
#' @param data Rows of an `epidist_chronodist_model`.
#' @param W Number of days in the root window.
#' @return A data frame with `W` rows and the columns of `data`.
#' @keywords internal
.cd_window_rows <- function(data, W) {
  out <- data[rep(1L, W), , drop = FALSE]
  out$root_day <- seq_len(W) - 1L
  out$n <- 0
  rownames(out) <- NULL
  return(out)
}
