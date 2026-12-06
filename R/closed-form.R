#' Whether the closed-form likelihood applies to a pathway
#'
#' The closed form covers trees of depth one or two in which every event
#' below the root has at most one child, such as onset to report and onset
#' to hospitalisation to outcome. Other trees use the grid.
#'
#' @param g Pathway index.
#' @param st The tree structure from [.cd_delay_structure()].
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.cd_closed_ok <- function(g, st) {
  if (st$depth[g] > 2L) {
    return(FALSE)
  }
  ord <- st$order[g, st$order[g, ] > 0]
  kids <- tabulate(st$parent[g, ord[-1]], nbins = ncol(st$parent))
  inner <- ord[-1][kids[ord[-1]] > 0]
  return(all(kids[inner] <= 1L))
}

#' Look up a daily table at integer offsets
#'
#' @param tab A draw by day matrix over offsets `0` to `ncol(tab) - 1`.
#' @param x Integer offsets.
#' @param cdf Whether `tab` is cumulative. A pmf is `0` outside its support.
#'   A CDF is `0` below it and `1` from its last offset on.
#' @return A draw by offset matrix.
#' @keywords internal
.cd_lookup <- function(tab, x, cdf = FALSE) {
  L <- ncol(tab)
  out <- matrix(0, nrow(tab), length(x))
  inside <- x >= 0 & x < L - as.integer(cdf)
  out[, inside] <- tab[, x[inside] + 1L]
  if (cdf) out[, x >= L - 1L] <- 1
  return(out)
}

#' Daily pmf of the sum of two delays
#'
#' The one convolution of the R reference code, as
#' `chronodist_convolve_fwd()` is in Stan.
#'
#' @param p1,p2 Draw by day pmf matrices from `0` days.
#' @return A draw by day matrix over `0` to
#'   `ncol(p1) + ncol(p2) - 2` days.
#' @keywords internal
.cd_conv_pmf <- function(p1, p2) {
  n_2 <- ncol(p2)
  out <- matrix(0, nrow(p2), ncol(p1) + n_2 - 1L)
  for (v in seq_len(ncol(p1))) {
    idx <- v:(v + n_2 - 1L)
    out[, idx] <- out[, idx] + p1[, v] * p2
  }
  return(out)
}

#' Cumulative sum along each row of a matrix
#'
#' @param m A matrix.
#' @return A matrix of the same size.
#' @keywords internal
.cd_row_cumsum <- function(m) {
  out <- t(apply(m, 1, cumsum))
  if (nrow(m) == 1L || ncol(m) == 1L) out <- matrix(out, nrow(m))
  return(out)
}

#' Coefficients of the evidence each event's record gives
#'
#' The evidence about an event's true date `t` is
#' `A * 1(t = date) + B * 1(t <= T) + C * 1(t > T)`, with `T` the
#' observation time.
#'
#' @inheritParams .cd_upward
#' @param obs Whether each event is recorded.
#' @param tlim Observation time.
#' @return A list of draw by event matrices `A`, `B` and `C`.
#' @keywords internal
.cd_evidence_coef <- function(dates, obs, pars, win, tlim, entry) {
  n_s <- length(pars$perror)
  n_e <- length(dates)
  pmiss <- .cd_pmiss_matrix(pars$pmiss, n_s, n_e)
  kept <- 1 - pmiss
  pe <- matrix(pars$perror, n_s, n_e)
  ok <- obs & !is.na(dates) & dates <= tlim
  pinned <- kept * (1 - pe) * rep(ok, each = n_s)
  before <- kept * pe / win
  after <- matrix(0, n_s, n_e)
  un <- !obs
  before[, un] <- pmiss[, un]
  after[, un & seq_len(n_e) != entry] <- 1
  return(list(A = pinned, B = before, C = after))
}

#' Message from a child of the root, in closed form
#'
#' For a leaf `x` with parent date `s`:
#' `A_x f_x(d_x - s) + B_x F_x(T - s) + C_x (1 - F_x(T - s))`. For an event
#' `h` with one leaf `x` below it, `h` is pinned to its record or free:
#' `A_h f_h(d_h - s) m_x(d_h) + B_h [A_x f_hx(d_x - s) + B_x F_hx(T - s) +
#' C_x (F_h(T - s) - F_hx(T - s))] + C_h C_x (1 - F_h(T - s))`, where `f`
#' and `F` are delay pmfs and CDFs, `f_hx` and `F_hx` those of the sum of the
#' two delays, and `m_x` the leaf's own message.
#'
#' @param e The child event.
#' @param s Root dates.
#' @param ctx Row context built by [.cd_closed()].
#' @return A draw by root date matrix.
#' @keywords internal
.cd_child_msg <- function(e, s, ctx) {
  leaf_msg <- function(x, u) {
    k <- ctx$pdelay[x]
    out <- ctx$cf$B[, x] * .cd_lookup(ctx$cdf[[k]], ctx$tlim - u, TRUE) +
      ctx$cf$C[, x] * (1 - .cd_lookup(ctx$cdf[[k]], ctx$tlim - u, TRUE))
    if (ctx$obs[x]) {
      out <- out + ctx$cf$A[, x] * .cd_lookup(ctx$pmf[[k]], ctx$dates[x] - u)
    }
    return(out)
  }
  x <- ctx$child[e]
  if (x == 0L) {
    return(leaf_msg(e, s))
  }
  kh <- ctx$pdelay[e]
  kx <- ctx$pdelay[x]
  f_hx <- .cd_conv_pmf(ctx$pmf[[kh]], ctx$pmf[[kx]])
  c_hx <- .cd_row_cumsum(f_hx)
  F_h <- .cd_lookup(ctx$cdf[[kh]], ctx$tlim - s, TRUE)
  F_hx <- .cd_lookup(c_hx, ctx$tlim - s, TRUE)
  cf <- ctx$cf
  free <- cf$B[, x] * F_hx + cf$C[, x] * (F_h - F_hx)
  if (ctx$obs[x]) {
    free <- free + cf$A[, x] * .cd_lookup(f_hx, ctx$dates[x] - s)
  }
  out <- cf$B[, e] * free + cf$C[, e] * cf$C[, x] * (1 - F_h)
  if (ctx$obs[e]) {
    out <- out + cf$A[, e] * as.vector(leaf_msg(x, ctx$dates[e])) *
      .cd_lookup(ctx$pmf[[kh]], ctx$dates[e] - s)
  }
  return(out)
}

#' Log normalising constant of the growth root prior
#'
#' @param rho Growth rates.
#' @param win Number of days in the window.
#' @return `log(sum(exp(-rho * (0:(win - 1)))))` for each rate.
#' @keywords internal
.cd_root_lnorm <- function(rho, win) {
  return(vapply(rho, function(x) {
    # The largest weight is factored out so the sum cannot overflow.
    lw <- -x * seq(0, win - 1)
    return(max(lw) + log(sum(exp(lw - max(lw)))))
  }, numeric(1)))
}

#' Total weight of the root prior over a run of days
#'
#' @inheritParams .cd_root_weight
#' @param a,b First and last day.
#' @return One total for each draw.
#' @keywords internal
.cd_root_wsum <- function(a, b, tref, win, pars) {
  if (b < a) {
    return(rep(0, length(pars$perror)))
  }
  return(rowSums(.cd_root_weight(a:b, tref, win, pars)))
}

#' Root days on which the closed-form messages vary
#'
#' Below every recorded date by more than the deepest path, and outside a
#' path's length of the observation time, every message to the root is
#' constant. Those runs are summed in closed form.
#'
#' @param lo,tc First and last day the root can take.
#' @param min_obs,max_obs Earliest and latest recorded dates.
#' @param tlim Observation time.
#' @param depth Depth of the tree.
#' @param D Maximum delay.
#' @param near Whether the observation time is close enough to truncate.
#' @return A list with `days`, the days to sum one by one, and `runs`, a
#'   two-column matrix of first and last days of constant runs.
#' @keywords internal
.cd_closed_days <- function(lo, tc, min_obs, max_obs, tlim, depth, D,
                            near) {
  reach <- depth * (D - 1L)
  iv <- rbind(c(min_obs - reach, max_obs))
  if (near) iv <- rbind(iv, c(tlim - reach + 1L, tlim))
  iv[, 1] <- pmax(iv[, 1], lo)
  iv[, 2] <- pmin(iv[, 2], tc)
  iv <- iv[iv[, 1] <= iv[, 2], , drop = FALSE]
  days <- sort(unique(unlist(lapply(seq_len(nrow(iv)), function(i) {
    return(iv[i, 1]:iv[i, 2])
  }))))
  rest <- if (lo <= tc) setdiff(lo:tc, days) else integer(0)
  if (length(rest) == 0) {
    return(list(days = days, runs = matrix(0L, 0, 2)))
  }
  brk <- cumsum(c(1L, diff(rest) != 1L))
  runs <- unname(do.call(rbind, lapply(split(rest, brk), range)))
  return(list(days = days, runs = runs))
}

#' Closed-form likelihood for one individual
#'
#' The same likelihood as [.cd_upward()], summed in closed form rather than
#' on a daily grid. Each event's evidence is a mixture of a point mass at its
#' recorded date and indicators of falling before or after the observation
#' time (see [.cd_evidence_coef()]). Expanding that mixture pins each true
#' date or leaves it free, and the sum over free dates below the root is a
#' delay pmf, CDF or the pmf or CDF of two delays in sequence. Only the sum
#' over the root's date remains. It runs over the days on which the messages
#' vary, and over runs of constant messages in closed form. Applies to the
#' pathways [.cd_closed_ok()] accepts.
#'
#' The model uses the Stan version, `chronodist_closed_ll()`. This R version
#' is the reference the tests check it and the brute-force sums against.
#'
#' @inheritParams .cd_upward
#' @return The log-likelihood for each draw. An impossible row gives `-Inf`
#'   here, but about -690 in Stan, which floors the likelihood at 1e-300.
#' @keywords internal
.cd_closed <- function(dates, g, tobs, tref, win, pars, st, D, entry = 0L) {
  obs <- st$active[g, ] == 1L & !is.na(dates)
  depth <- st$depth[g]
  near <- !.cd_is_inf(tobs)
  min_obs <- min(dates[obs])
  max_obs <- max(dates[obs])
  # Under a root curve the reference is the grid, which the Stan closed
  # form is checked against.
  if (!is.null(pars$lroot)) {
    return(.cd_upward(
      dates, g, tobs, tref, win, pars, st, D,
      entry = entry
    )$loglik)
  }
  # The root can fall on any day of its window, up to the observation time.
  # A wrong date lets it fall far from every record.
  lo <- tref
  tc <- min(lo + win - 1L, tobs)
  tlim <- if (near) tobs else .cd_inf_time
  ord <- st$order[g, st$order[g, ] > 0]
  r <- ord[1]
  parent <- st$parent[g, ]
  child <- integer(length(dates))
  for (e in ord[-1]) {
    if (parent[e] != r) child[parent[e]] <- e
  }
  ctx <- list(
    dates = dates, obs = obs, tlim = tlim, pdelay = st$pdelay[g, ],
    child = child, pmf = pars$pmf,
    cdf = lapply(pars$pmf, .cd_row_cumsum),
    cf = .cd_evidence_coef(dates, obs, pars, win, tlim, entry)
  )
  kids <- ord[parent[ord] == r]
  root_msg <- function(s) {
    out <- matrix(1, length(pars$perror), length(s))
    for (e in kids) out <- out * .cd_child_msg(e, s, ctx)
    return(out)
  }
  lik <- 0
  if (obs[r] && dates[r] <= tc && dates[r] >= lo) {
    lik <- ctx$cf$A[, r] *
      as.vector(.cd_root_weight(dates[r], tref, win, pars)) *
      as.vector(root_msg(dates[r]))
  }
  span <- .cd_closed_days(
    lo, tc, min_obs, max_obs, tlim, depth, D, near
  )
  free <- rowSums(
    .cd_root_weight(span$days, tref, win, pars) * root_msg(span$days)
  )
  for (i in seq_len(nrow(span$runs))) {
    a <- span$runs[i, 1]
    free <- free + as.vector(root_msg(a)) *
      .cd_root_wsum(a, span$runs[i, 2], tref, win, pars)
  }
  lik <- lik + ctx$cf$B[, r] * free
  return(log(lik) - .cd_cond_lnorm(pars, g, entry, st, D, win, tobs))
}

#' Pairs of delays in sequence used by the closed-form likelihood
#'
#' An event below the root with a leaf below it needs the pmf of its own
#' delay followed by the leaf's. Each distinct pair is built once per
#' stratum in Stan.
#'
#' @param st The tree structure from [.cd_delay_structure()].
#' @return A list with `pairs`, a matrix of delay index pairs with at least
#'   one row, `index`, a pathway by event matrix of each event's pair (`0`
#'   for none), and `closed`, whether each pathway uses the closed form.
#' @keywords internal
.cd_pairs <- function(st) {
  n_g <- nrow(st$parent)
  closed <- vapply(seq_len(n_g), .cd_closed_ok, logical(1), st = st)
  index <- matrix(0L, n_g, ncol(st$parent))
  seq_pairs <- matrix(0L, 0, 2)
  for (g in which(closed)) {
    ord <- st$order[g, st$order[g, ] > 0]
    for (x in ord[-1]) {
      h <- st$parent[g, x]
      if (st$parent[g, h] == 0L) next
      key <- c(st$pdelay[g, h], st$pdelay[g, x])
      p <- which(seq_pairs[, 1] == key[1] & seq_pairs[, 2] == key[2])
      if (length(p) == 0) {
        seq_pairs <- rbind(seq_pairs, key)
        p <- nrow(seq_pairs)
      }
      index[g, h] <- p
    }
  }
  # Stan data cannot hold an empty matrix here, so a dummy pair stands in.
  if (nrow(seq_pairs) == 0) seq_pairs <- matrix(1L, 1, 2)
  return(list(
    pairs = unname(seq_pairs), index = index, closed = as.integer(closed)
  ))
}

#' Children of the root of each pathway
#'
#' @param st The tree structure from [.cd_delay_structure()].
#' @return A list of pathway by event matrices: `kids`, the children of the
#'   root in topological order padded with `0`, and `below`, the event below
#'   each child of the root (`0` for none).
#' @keywords internal
.cd_kids <- function(st) {
  kids <- below <- matrix(0L, nrow(st$parent), ncol(st$parent))
  for (g in seq_len(nrow(st$parent))) {
    ord <- st$order[g, st$order[g, ] > 0]
    pa <- st$parent[g, ord[-1]]
    at_root <- pa == ord[1]
    kids[g, seq_len(sum(at_root))] <- ord[-1][at_root]
    below[g, pa[!at_root]] <- ord[-1][!at_root]
  }
  return(list(kids = kids, below = below))
}

#' Closed-form indices of each row
#'
#' Everything the closed-form likelihood needs from a row that does not
#' depend on parameters, built once in R rather than in every gradient. As
#' in epidist's marginal model, Stan then only looks these up.
#'
#' @param dates Integer matrix of recorded dates, one row per row of data and
#'   one column per event, `.cd_missing_date` or `NA` where unrecorded.
#' @param g Pathway of each row.
#' @param tobs Observation time of each row.
#' @param st The tree structure from [.cd_delay_structure()].
#' @param D Maximum delay.
#' @param n_k Number of delays.
#' @param pairs Output of [.cd_pairs()].
#' @param far Output of [.cd_row_far()]. Rows far from their observation
#'   time are indexed as if it were infinite.
#' @param split Whether rows near their observation time sum their roots
#'   up to their latest recorded date and look the later roots up. `FALSE`
#'   sums every root of a near row, which the tests use as the reference.
#'   The lookup assumes each row's root window ends at its observation
#'   time, as [as_epidist_chronodist_model()] builds it.
#' @return A list of integer arrays, each with one row per row of data:
#'   - `cfcol`, by event: the column of the event's evidence coefficients in
#'     Stan, `kind * E + e` for event `e` of `E` with a record of kind `0`
#'     (unrecorded), `1` (recorded by the observation time) or `2` (recorded
#'     after it), so above `E` means recorded;
#'   - `root`: the earliest and the latest recorded date;
#'   - `basis` and `offset`, by child of the root (up to two) and term (five):
#'     the basis function (`-1` for no term, `0` for a constant) and offset
#'     of each term of the child's message to the root. Basis functions are
#'     numbered as in [.cd_tables()];
#'   - `far`: as `far`;
#'   - `late`: the pathway and recorded pattern of each row with a finite
#'     observation time, and `0` for every other row. A root after a row's
#'     latest recorded date, or after `depth * (D - 1)` days before its
#'     observation time if far, makes every record wrong. So the likelihood
#'     of those roots depends only on the pathway, the pattern and how far
#'     the observation time is from the cut. The Stan likelihood builds it
#'     once per stratum, pathway and pattern and looks each row's value up.
#'     A row without an observation time sums every root, as none is cut.
#' @keywords internal
.cd_row_index <- function(dates, g, tobs, st, D, n_k, pairs = .cd_pairs(st),
                          far = .cd_row_far(dates, g, tobs, st, D),
                          split = TRUE) {
  n <- nrow(dates)
  n_e <- ncol(dates)
  n_p <- nrow(pairs$pairs)
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .cd_missing_date
  near <- far == 0L
  tlim <- ifelse(near, tobs, .cd_inf_time)
  kind <- ifelse(obs, 1L + (dates > tlim), 0L)
  cfcol <- kind * n_e + rep(seq_len(n_e), each = n)
  rec <- dates
  rec[!obs] <- NA_integer_
  min_obs <- suppressWarnings(apply(rec, 1, min, na.rm = TRUE))
  max_obs <- suppressWarnings(apply(rec, 1, max, na.rm = TRUE))
  root <- cbind(min_obs, max_obs)
  # Rows without a recorded date in the pathway are not used.
  root[!is.finite(root)] <- 0L
  ix <- list(
    cfcol = unname(cfcol), root = unname(root),
    basis = array(-1L, c(n, 2L, 5L)), offset = array(0L, c(n, 2L, 5L)),
    far = as.integer(far),
    late = as.integer(ifelse(
      !.cd_is_inf(tobs) & (!near | split),
      .cd_row_pattern(dates, g, st), 0L
    ))
  )
  for (x in c("cfcol", "root")) storage.mode(ix[[x]]) <- "integer"
  term <- function(ix, i, kid, j, b, offset) {
    ix$basis[i, kid, j] <- as.integer(b)
    ix$offset[i, kid, j] <- as.integer(offset)
    return(ix)
  }
  kids <- .cd_kids(st)
  for (h in which(pairs$closed == 1L)) {
    n_kids <- sum(kids$kids[h, ] > 0)
    if (n_kids > 2L) next
    i <- which(g == h)
    for (j in seq_len(n_kids)) {
      e <- kids$kids[h, j]
      x <- kids$below[h, e]
      k <- st$pdelay[h, e]
      p <- pairs$index[h, e]
      at_e <- i[obs[i, e]]
      ix <- term(ix, at_e, j, 1L, k, dates[at_e, e])
      if (x == 0L) {
        i_near <- i[near[i]]
        ix <- term(ix, i_near, j, 2L, n_k + k, tlim[i_near])
        ix <- term(ix, i, j, 3L, 0L, 0L)
        next
      }
      at_x <- i[obs[i, x]]
      ix <- term(ix, at_x, j, 2L, 2L * n_k + p, dates[at_x, x])
      i_near <- i[near[i]]
      ix <- term(ix, i_near, j, 3L, 2L * n_k + n_p + p, tlim[i_near])
      ix <- term(ix, i_near, j, 4L, n_k + k, tlim[i_near])
      ix <- term(ix, i, j, 5L, 0L, 0L)
    }
  }
  return(ix)
}

#' Closed-form indices of each row of a prepared data set
#' @param data An `epidist_chronodist_model`.
#' @return Output of [.cd_row_index()].
#' @keywords internal
.cd_data_index <- function(data) {
  st <- attr(data, "structure")
  dates <- as.matrix(data[paste0("cd_d", seq_along(st$events))])
  return(.cd_row_index(
    dates, data$cd_pathway, data$cd_tobs, st, attr(data, "max_delay"),
    nrow(attr(data, "delays"))
  ))
}

#' Rows far from their observation time
#'
#' A row is far when its latest recorded date is at least `depth * (D - 1)`
#' days before its observation time, or that time is infinite. Every event
#' below a root up to `depth * (D - 1)` days before the observation time
#' has happened by then. A later root makes every recorded date wrong. So
#' a far row's likelihood is a sum over earlier roots without truncation,
#' plus a term that depends only on which events are recorded. The Stan
#' likelihood builds that term once per stratum, pathway and recorded
#' pattern.
#'
#' @inheritParams .cd_row_index
#' @return An integer vector, `0` for a row near its observation time and
#'   otherwise the index of its pathway and recorded pattern, from `1` to
#'   the number of pathways times `2^E`.
#' @keywords internal
.cd_row_far <- function(dates, g, tobs, st, D) {
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .cd_missing_date
  rec <- dates
  rec[!obs] <- NA_integer_
  max_obs <- suppressWarnings(apply(rec, 1, max, na.rm = TRUE))
  far <- .cd_is_inf(tobs) |
    max_obs <= tobs - st$depth[g] * (as.integer(D) - 1L)
  return(as.integer(ifelse(far, .cd_row_pattern(dates, g, st), 0L)))
}

#' Pathway and recorded pattern of each row
#'
#' @inheritParams .cd_row_index
#' @return An integer vector indexing each row's pathway and which of its
#'   events are recorded, from `1` to the number of pathways times `2^E`.
#' @keywords internal
.cd_row_pattern <- function(dates, g, st) {
  n_e <- ncol(dates)
  obs <- st$active[g, , drop = FALSE] == 1L & !is.na(dates) &
    dates != .cd_missing_date
  pattern <- as.vector(obs %*% 2L^(seq_len(n_e) - 1L))
  return(as.integer((g - 1L) * 2L^n_e + pattern + 1L))
}

#' Tables the closed-form likelihood sums the root's date with
#'
#' Each message to the root is a sum of terms, each a coefficient times a
#' basis function of the root date: a delay pmf or CDF, or the pmf or CDF of
#' a pair of delays in sequence. Basis functions are numbered pmfs
#' `1:K`, CDFs `K + 1:K`, pair pmfs `2K + 1:P` and pair CDFs `2K + P + 1:P`.
#' With two children of the root, the sum over the root's date of a product
#' of two terms is a lag table when one term is a pmf (`lags`), and a tail
#' sum of a CDF or of the product of two CDFs otherwise (`tails`, with `0`
#' for a single CDF). Only the combinations some pathway needs are listed.
#' For rows far from their observation time every CDF term is one, so
#' without near rows no CDF tables are needed.
#'
#' @param st The tree structure from [.cd_delay_structure()].
#' @param n_k Number of delays.
#' @param near Whether any row is near its observation time.
#' @param pairs Output of [.cd_pairs()].
#' @return A list with `lags` and `tails`, two-column matrices of basis
#'   function pairs with at least one row, and `lagid` and `tailid`, basis
#'   by basis (for `tailid`, basis by basis plus one) matrices of each
#'   combination's position in the Stan tables, which hold the lag tables
#'   and then the tail tables.
#' @keywords internal
.cd_tables <- function(st, n_k, near, pairs = .cd_pairs(st)) {
  n_p <- nrow(pairs$pairs)
  n_b <- 2L * n_k + 2L * n_p
  is_pmf <- function(b) {
    return(b <= n_k | (b > 2L * n_k & b <= 2L * n_k + n_p))
  }
  lags <- matrix(0L, 0, 2)
  tails <- matrix(0L, 0, 2)
  for (g in which(pairs$closed == 1L)) {
    ord <- st$order[g, st$order[g, ] > 0]
    kids <- ord[st$parent[g, ord] == ord[1]]
    if (length(kids) > 2L) next
    basis <- lapply(kids, function(e) {
      k <- st$pdelay[g, e]
      p <- pairs$index[g, e]
      b <- if (p == 0L) {
        c(k, n_k + k)
      } else {
        c(k, 2L * n_k + p, 2L * n_k + n_p + p, n_k + k)
      }
      if (!near) b <- b[is_pmf(b)]
      return(b)
    })
    one <- unlist(basis)
    one <- one[!is_pmf(one)]
    tails <- rbind(tails, cbind(one, rep(0L, length(one))))
    if (length(kids) < 2L) next
    combos <- expand.grid(b1 = basis[[1]], b2 = basis[[2]])
    both_cdf <- !is_pmf(combos$b1) & !is_pmf(combos$b2)
    cdfs <- combos[both_cdf, , drop = FALSE]
    tails <- rbind(tails, cbind(pmin(cdfs$b1, cdfs$b2), pmax(cdfs$b1, cdfs$b2)))
    # The first of a lag pair is a pmf: the smaller when both are.
    pmfs <- combos[!both_cdf, , drop = FALSE]
    swap <- !is_pmf(pmfs$b1) | (is_pmf(pmfs$b2) & pmfs$b2 < pmfs$b1)
    lags <- rbind(lags, cbind(
      ifelse(swap, pmfs$b2, pmfs$b1), ifelse(swap, pmfs$b1, pmfs$b2)
    ))
  }
  lags <- unique(lags)
  tails <- unique(tails)
  # Stan data cannot hold an empty matrix here, so dummies stand in.
  if (nrow(lags) == 0) lags <- matrix(1L, 1, 2)
  if (nrow(tails) == 0) tails <- matrix(c(n_k + 1L, 0L), 1, 2)
  lagid <- matrix(0L, n_b, n_b)
  lagid[lags] <- seq_len(nrow(lags))
  # Stan stores the tail tables after the lag tables.
  tailid <- matrix(0L, n_b, n_b + 1L)
  tailid[cbind(tails[, 1], tails[, 2] + 1L)] <- nrow(lags) +
    seq_len(nrow(tails))
  return(list(
    lags = unname(lags), tails = unname(tails), lagid = lagid,
    tailid = tailid
  ))
}
