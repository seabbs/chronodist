/**
  * @defgroup chronodist Line list likelihood with errors and truncation
  *
  * One individual's recorded event dates are explained by true dates on a
  * tree of delays. A recorded date is correct with probability 1 - perror
  * and otherwise uniform over the `win` days of the root window. A recorded
  * event must have happened by the observation time and is recorded with
  * probability 1 - pmiss, which may differ by event. An unrecorded event is
  * missing or has not happened yet. An observation time of
  * chronodist_inf_time() stands for none, so every event has happened.
  *
  * The true dates are summed out by passing messages from the leaves of the
  * tree to its root. For trees of depth one or two in which every event
  * below the root has at most one child, chronodist_closed_ll() does this
  * in closed form from tables built once per stratum. Other trees use a
  * daily grid in chronodist_ll(). Dates are relative to the earliest
  * recorded date and chronodist_missing_date() marks a missing one.
  *
  * The root event falls in a window of `win` days from `tref`. Its prior,
  * `root_prior`, is 0 for flat over the window, 1 for exponential growth
  * at rate `pgrowth` towards the window's last day, and 2 for the root
  * curve `lq`, the log prior of each day of the window
  * (chronodist_root_lw()).
  *
  * Sources:
  * - The observation model (true dates on a tree of delays, a recorded date
  *   that is correct or uniformly wrong, missing dates) is that of
  *   chronofix by Ed Knock and Rebecca Nash (MIT licence,
  *   https://github.com/epic-ic/chronofix). chronofix samples the true
  *   dates and error indicators by MCMC. Here they are summed out instead,
  *   and right truncation by the observation time is new.
  * - Summing out the dates leaf to root is the sum-product algorithm on a
  *   tree (Pearl 1988, Probabilistic Reasoning in Intelligent Systems;
  *   Kschischang, Frey and Loeliger 2001, doi:10.1109/18.910572).
  * - The daily delay pmfs come from primarycensored
  *   (doi:10.5281/zenodo.13632839) and are built in the lpmf in
  *   chronodist_lpmf.stan.
  * - chronodist_convolve() follows the dot-product convolution of EpiNow2
  *   (see that function).
  * - Building each delay quantity once per stratum of rows that share their
  *   parameters, and looking it up from every row, is the idea behind the
  *   aggregation of epidist's marginal model (R/marginal_model.R, epidist
  *   1.0.0, MIT licence). The closed-form tables here are written afresh.
  */

/**
  * Floor added to a probability before taking its log
  *
  * A message or likelihood that is 0, or rounds slightly below it, would
  * give -inf or NaN. Adding 1e-300 gives about -690 instead, so an
  * impossible row has a finite log-likelihood and gradient.
  *
  * @return 1e-300.
  * @ingroup chronodist
  */
real chronodist_floor() {
  return 1e-300;
}

/**
  * Daily delay distribution function
  *
  * @param cdf Cumulative delay pmf over 0 to D - 1 days.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay <= x).
  * @ingroup chronodist
  */
real chronodist_dcdf(vector cdf, int x, int D) {
  if (x < 0) {
    return 0;
  }
  if (x >= D - 1) {
    return 1;
  }
  return cdf[x + 1];
}

/**
  * Daily delay probability mass
  *
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay = x).
  * @ingroup chronodist
  */
real chronodist_dpmf(vector pmf, int x, int D) {
  if (x < 0 || x > D - 1) {
    return 0;
  }
  return pmf[x + 1];
}

/**
  * Daily pmf of a delay, truncated to 0 to D - 1 days
  *
  * The primary event censored pmf of primarycensored with a one day primary
  * and secondary window. The delay must have positive support.
  *
  * @param D Maximum delay.
  * @param dist_id primarycensored delay distribution identifier.
  * @param params Delay parameters.
  * @param primary_id primarycensored primary distribution identifier.
  * @param primary_params Primary distribution parameters.
  * @return The pmf over 0 to D - 1 days.
  * @ingroup chronodist
  */
vector chronodist_delay_pmf(data int D, data int dist_id,
                            array[] real params, data int primary_id,
                            array[] real primary_params) {
  return primarycensored_sone_pmf_vectorized(
    D - 1, 0, D, dist_id, params, 1, primary_id, primary_params
  );
}

/**
  * Log normalising constant of the exponential growth root prior
  *
  * @param r Daily growth rate.
  * @param win Number of days a root event can fall on.
  * @return log(sum_{k = 0}^{win - 1} exp(-r k)).
  * @ingroup chronodist
  */
real chronodist_root_lnorm(real r, int win) {
  if (win <= 1) {
    return 0;
  }
  // log1m_exp(-r) is -inf at r = 0, so exactly 0 needs its own branch. Its
  // zero gradient applies only there.
  if (r == 0) {
    return log(win);
  }
  // With decline the largest weight, exp(-r (win - 1)), is factored out so
  // the sum cannot overflow.
  if (r < 0) {
    return -r * (win - 1) + chronodist_root_lnorm(-r, win);
  }
  return log1m_exp(-r * win) - log1m_exp(-r);
}

/**
  * Log weight of the root prior on a run of days
  *
  * @param a First day, relative to the row's anchor.
  * @param n Number of days.
  * @param tref,win First day and number of days of the root window.
  * @param rho Growth rate of the root prior, 0 unless it grows.
  * @param root_prior The root prior, as in the group description.
  * @param lnorm chronodist_root_lnorm(rho, win), which normalises a flat or
  *   growing prior.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @return The log weight of each day, negative infinity outside the
  *   window.
  * @ingroup chronodist
  */
vector chronodist_root_lw(int a, int n, int tref, int win, real rho,
                          int root_prior, real lnorm, vector lq) {
  // Days `j0` to `j1` of the run are in the window.
  int j0 = max(1, tref - a + 1);
  int j1 = min(n, tref + win - a);
  if (j1 < j0) {
    return rep_vector(negative_infinity(), n);
  }
  vector[n] lw;
  if (j0 > 1) {
    lw[1:(j0 - 1)] = rep_vector(negative_infinity(), j0 - 1);
  }
  if (j1 < n) {
    lw[(j1 + 1):n] = rep_vector(negative_infinity(), n - j1);
  }
  if (root_prior == 2) {
    lw[j0:j1] = lq[(a + j0 - tref):(a + j1 - tref)];
  } else {
    // A growing prior is relative to the last day of the window.
    lw[j0:j1] = rho * linspaced_vector(
      j1 - j0 + 1, a + j0 - tref - win, a + j1 - tref - win
    ) - lnorm;
  }
  return lw;
}

/**
  * Log root prior weight on each day before the end of the root window
  *
  * @param win Number of days in the root window.
  * @param rho,root_prior,lq As in chronodist_root_lw().
  * @return The log weight of the root falling 0 to win - 1 days before
  *   the last day of the window.
  * @ingroup chronodist
  */
vector chronodist_root_lw_back(int win, real rho, int root_prior,
                               vector lq) {
  return reverse(chronodist_root_lw(
    0, win, 0, win, rho, root_prior, chronodist_root_lnorm(rho, win), lq
  ));
}

/**
  * Which events of a pathway have a recorded date
  *
  * @param dates Recorded dates, chronodist_missing_date() if missing.
  * @param active Whether each event is in the individual's pathway.
  * @return 1 for each recorded event in the pathway, 0 otherwise.
  * @ingroup chronodist
  */
array[] int chronodist_recorded(array[] int dates, array[] int active) {
  int E = size(dates);
  array[E] int obs;
  for (e in 1:E) {
    obs[e] = active[e] == 1 && dates[e] != chronodist_missing_date();
  }
  return obs;
}

/**
  * The daily grid an individual's true dates are summed over
  *
  * The root is summed day by day on the grid from `depth * D` days before
  * the earliest recorded date, or the window's start if later, to the
  * latest recorded date. Every true date below such a root lies within
  * `depth * D` days of it. The grid stops at the observation time. Roots outside the grid make every recorded date wrong, and are
  * summed in chronodist_ll() without the grid.
  *
  * @param dates Recorded dates.
  * @param obs Output of chronodist_recorded().
  * @param depth Depth of the pathway's tree.
  * @param D Maximum delay.
  * @param tobs Observation time.
  * @param wstart,wend First and last day of the root window.
  * @return {first grid day, last root day, last grid day}.
  * @ingroup chronodist
  */
array[] int chronodist_grid(array[] int dates, array[] int obs, int depth,
                            int D, int tobs, int wstart, int wend) {
  int min_obs = chronodist_inf_time();
  int max_obs = -chronodist_inf_time();
  for (e in 1:size(dates)) {
    if (obs[e]) {
      min_obs = min(min_obs, dates[e]);
      max_obs = max(max_obs, dates[e]);
    }
  }
  int rhi = min(wend, max_obs);
  int hi = rhi + depth * D;
  return {
    max(wstart, min_obs - depth * D), rhi, min(tobs, hi)
  };
}

/**
  * Which events have children and which have a recorded date below them
  *
  * @param obs Output of chronodist_recorded().
  * @param parent Parent event of each event, 0 for the root.
  * @param order Events in topological order, root first, padded with 0.
  * @return Two rows: whether each event has a child, and whether it or any
  *   event below it is recorded.
  * @ingroup chronodist
  */
array[,] int chronodist_subtrees(array[] int obs, array[] int parent,
                                 array[] int order) {
  int E = size(obs);
  array[2, E] int out;
  out[1] = rep_array(0, E);
  out[2] = obs;
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e > 0 && parent[e] > 0) {
      out[1, parent[e]] = 1;
      out[2, parent[e]] = out[2, parent[e]] || out[2, e];
    }
  }
  return out;
}

/**
  * Log evidence an event's record gives about its true date on the grid
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param date Recorded date.
  * @param obs Whether the date is recorded.
  * @param log_kept Log probability a happened event is recorded.
  * @param log_err Log probability of a given erroneous date.
  * @param log_ok Log probability of recording the true date.
  * @param log_miss Log probability a happened event is not recorded.
  * @return Log evidence for each grid day.
  * @ingroup chronodist
  */
vector chronodist_evidence(int n, int lo, int date, int obs, real log_kept,
                           real log_err, real log_ok, real log_miss) {
  if (!obs) {
    return rep_vector(log_miss, n);
  }
  vector[n] ev = rep_vector(log_kept + log_err, n);
  if (date - lo + 1 <= n) {
    ev[date - lo + 1] = log_kept + log_ok;
  }
  return ev;
}

/**
  * Log message from a recorded leaf on chosen grid days
  *
  * @param msg Message to fill in.
  * @param from,to Grid days to compute.
  * @param lo First grid day.
  * @param date Recorded date of the leaf.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param perror Error probability.
  * @param log_kept,log_err As in chronodist_evidence().
  * @return `msg` with days `from` to `to` filled in.
  * @ingroup chronodist
  */
vector chronodist_leaf_fill(vector msg, int from, int to, int lo, int date,
                            vector pmf, vector cdf, int D, int tlim,
                            real perror, real log_kept, real log_err) {
  vector[num_elements(msg)] out = msg;
  real p_err = exp(log_err);
  for (j in from:to) {
    int t = lo + j - 1;
    real fc = chronodist_dcdf(cdf, tlim - t, D);
    real fo = chronodist_dpmf(pmf, date - t, D);
    out[j] = log_kept
             + log((1 - perror) * fo + p_err * fc + chronodist_floor());
  }
  return out;
}

/**
  * Log message from a leaf event to its parent, in closed form
  *
  * The message is constant except within a delay of the leaf's recorded
  * date or of the observation time, so only those days are computed.
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param date Recorded date of the leaf.
  * @param obs Whether the leaf is recorded.
  * @param late Whether an unrecorded leaf may not have happened by the
  *   observation time. An individual is only in the line list if their
  *   entry event has happened by then, so an unrecorded entry event is
  *   missing rather than not yet happened, and takes 0.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param perror,pmiss Error and missingness probabilities.
  * @param log_kept,log_err As in chronodist_evidence().
  * @return Log message for each parent grid day.
  * @ingroup chronodist
  */
vector chronodist_leaf_msg(int n, int lo, int date, int obs, int late,
                           vector pmf, vector cdf, int D, int tlim,
                           real perror, real pmiss, real log_kept,
                           real log_err) {
  // Days whose children may fall after the observation time.
  int near_t = max(1, tlim - D + 3 - lo);
  if (!obs) {
    vector[n] msg = rep_vector(log(pmiss), n);
    for (j in near_t:n) {
      real fc = chronodist_dcdf(cdf, tlim - lo - j + 1, D);
      msg[j] = log(pmiss * fc + late * (1 - fc) + chronodist_floor());
    }
    return msg;
  }
  vector[n] msg = chronodist_leaf_fill(
    rep_vector(log_kept + log_err, n),
    max(1, date - D + 2 - lo), min(n, date - lo + 1), lo, date, pmf, cdf, D,
    tlim, perror, log_kept, log_err
  );
  if (near_t <= n) {
    msg = chronodist_leaf_fill(
      msg, near_t, n, lo, date, pmf, cdf, D, tlim, perror, log_kept, log_err
    );
  }
  return msg;
}

/**
  * Daily pmf of a sum of delays, truncated to its first days
  *
  * Each output day is a dot product of a slice of `a` with the reversed
  * pmf, as in convolve_with_rev_pmf() in EpiNow2 v1.9.0 (MIT licence,
  * inst/stan/functions/convolve.stan,
  * https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan).
  * The code is written afresh, not copied.
  *
  * @param a A function of the days from 0, such as the pmf of a delay.
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @param L Number of days to return.
  * @return For each day x from 0 to L - 1, sum_d pmf[d] * a[x - d], with
  *   `a` taken as 0 outside its days.
  * @ingroup chronodist
  */
vector chronodist_convolve_fwd(vector a, vector pmf, int L) {
  int na = num_elements(a);
  int D = num_elements(pmf);
  vector[D] rpmf = reverse(pmf);
  vector[L] out;
  for (x in 0:(L - 1)) {
    // Delays d0 to d1 reach day x from a day of `a`.
    int d0 = max(0, x - na + 1);
    int d1 = min(x, D - 1);
    if (d1 < d0) {
      out[x + 1] = 0;
    } else {
      out[x + 1] = dot_product(
        a[(x - d1 + 1):(x - d0 + 1)], rpmf[(D - d1):(D - d0)]
      );
    }
  }
  return out;
}

/**
  * Log probability the entry event happens by the observation time
  *
  * Averages, over the root prior, the probability that the delays on the
  * path from the root to the entry event sum to no more than the days from
  * the root to the observation time. The same for every individual sharing
  * delays and a pathway.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay The pathway's parent event and delay into each event.
  * @param entry Entry event, 0 for the root.
  * @param depth Depth of the pathway's tree.
  * @param win Number of days the root event can fall on, ending at the
  *   observation time.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param D Maximum delay.
  * @return The log probability. When the entry event is the root this is 0,
  *   or under a root curve the log mass of the window up to the observation
  *   time.
  * @ingroup chronodist
  */
real chronodist_entry_lnorm(array[] vector pmf, array[] int parent,
                            array[] int pdelay, int entry, int depth,
                            int win, real pgrowth, int root_prior, vector lq,
                            int D) {
  // Under a root curve the window can extend past this observation time,
  // so the days up to it may hold less than all of the mass.
  real lmass = root_prior == 2 ? log_sum_exp(lq[1:win]) : 0;
  if (entry == 0 || parent[entry] == 0) {
    return lmass;
  }
  int L = depth * (D - 1) + 1;
  vector[L] path = rep_vector(0, L);
  path[1] = 1;
  int len = 1;
  int e = entry;
  while (parent[e] > 0) {
    path = chronodist_convolve_fwd(path, pmf[pdelay[e]], L);
    len += D - 1;
    e = parent[e];
  }
  vector[L] cdf = cumulative_sum(path);
  vector[win] lw = chronodist_root_lw_back(win, pgrowth, root_prior, lq);
  real p_late = 0;
  for (u in 0:(min(win, len) - 1)) {
    p_late += exp(lw[u + 1]) * (1 - cdf[u + 1]);
  }
  if (root_prior != 2) {
    return log1m(p_late);
  }
  return log_diff_exp(lmass, log(p_late));
}

/**
  * Root message when every recorded date is wrong
  *
  * The upward pass of the likelihood on days before the observation time
  * rather than on calendar days, for a root after every recorded date or
  * with nothing recorded. h[e, x + 1] is the probability of what is
  * recorded at or below event e given that e falls x days before the
  * observation time. A happened event contributes `b`: pmiss if unrecorded,
  * or the probability of a wrong recorded date. After the observation time
  * nothing below e has happened, so h is 0 there if a recorded or entry
  * event is at or below e and 1 otherwise. Past depth * (D - 1) days every
  * event has happened and h at the root no longer changes.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param b Weight of each event that has happened.
  * @param late Whether each event may not have happened: 0 for a recorded
  *   or entry event, 1 otherwise.
  * @param L Number of days to compute.
  * @param D Maximum delay.
  * @return h at the root for 0 to L - 1 days before the observation time.
  * @ingroup chronodist
  */
vector chronodist_far_root(array[] vector pmf, array[] int parent,
                           array[] int pdelay, array[] int order, vector b,
                           vector late, int L, int D) {
  int E = size(parent);
  array[E] vector[L] h;
  vector[E] after = late;
  for (e in 1:E) {
    h[e] = rep_vector(b[e], L);
  }
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e == 0 || parent[e] == 0) {
      continue;
    }
    vector[D] pk = pmf[pdelay[e]];
    vector[D] ck = cumulative_sum(pk);
    vector[L] msg = chronodist_convolve_fwd(h[e], pk, L);
    for (x in 0:(L - 1)) {
      msg[x + 1] += after[e] * (1 - ck[min(x, D - 1) + 1]);
    }
    h[parent[e]] = h[parent[e]] .* msg;
    after[parent[e]] *= after[e];
  }
  return h[order[1]];
}

/**
  * Likelihood of the roots after a row's latest recorded date
  *
  * A root after every recorded date makes every recorded date wrong, so the
  * likelihood of such roots depends only on which events are recorded. It
  * is the same for every row of a stratum with that pathway and pattern.
  * A row far from its observation time `T`, with its latest recorded date
  * at least `depth * (D - 1)` days before it, takes the roots on those
  * last days from here. A row near `T` takes the roots after its latest
  * recorded date. Entry `u` is the likelihood of the roots on the last `u`
  * days before `T`, so a row reads the entry for its number of days.
  * The root window must end at `T`, as as_epidist_chronodist_model()
  * builds it.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param active Whether each event is in the pathway.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row. Above the number of events means recorded.
  * @param cf Output of chronodist_cf_kinds() for the stratum.
  * @param entry Entry event, 0 for the root.
  * @param depth Depth of the pathway's tree.
  * @param win Number of days the root can fall on, ending at `T`.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param D Maximum delay.
  * @return The prior-weighted likelihood of the roots on the last 1 to
  *   `depth * (D - 1)` days before `T`.
  * @ingroup chronodist
  */
vector chronodist_late_tail(array[] vector pmf, array[] int parent,
                            array[] int pdelay, array[] int order,
                            array[] int active, array[,] int cfcol, int ri,
                            matrix cf, int entry, int depth, int win,
                            real pgrowth, int root_prior, vector lq, int D) {
  int E = size(parent);
  int reach = depth * (D - 1);
  int n = min(reach, win);
  vector[reach] out = rep_vector(0, reach);
  if (n < 1) {
    return out;
  }
  vector[E] b = rep_vector(1, E);
  vector[E] late = rep_vector(0, E);
  for (e in 1:E) {
    if (active[e]) {
      // Every recorded date is wrong, so each event gives its B coefficient.
      b[e] = cf[2, cfcol[ri, e]];
      late[e] = cfcol[ri, e] <= E && e != entry;
    }
  }
  vector[n] hr = chronodist_far_root(
    pmf, parent, pdelay, order, b, late, n, D
  );
  vector[win] lw = chronodist_root_lw_back(win, pgrowth, root_prior, lq);
  out[1:n] = cumulative_sum(exp(lw[1:n]) .* hr);
  // The root cannot fall before the window.
  if (n < reach) {
    out[(n + 1):reach] = rep_vector(out[n], reach - n);
  }
  return out;
}

/**
  * Probability of entry with no date recorded
  *
  * The root message of chronodist_far_root() with every date unrecorded,
  * averaged over the root prior.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param entry Entry event, 0 for the root.
  * @param depth Depth of the pathway's tree.
  * @param win Number of days the root event can fall on, ending at the
  *   observation time.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param pmiss Missingness probability of each event.
  * @param D Maximum delay.
  * @return The probability, averaged over the root prior.
  * @ingroup chronodist
  */
real chronodist_none_recorded(array[] vector pmf, array[] int parent,
                              array[] int pdelay, array[] int order,
                              int entry, int depth, int win, real pgrowth,
                              int root_prior, vector lq, vector pmiss, int D) {
  int E = size(parent);
  int L = min(win, depth * (D - 1) + 1);
  vector[E] late;
  for (e in 1:E) {
    late[e] = e != entry;
  }
  vector[L] hr = chronodist_far_root(
    pmf, parent, pdelay, order, pmiss, late, L, D
  );
  vector[win] w = exp(chronodist_root_lw_back(win, pgrowth, root_prior, lq));
  real total = dot_product(w[1:L], hr);
  // The root's h is constant beyond the last day computed.
  if (win > L) {
    total += sum(w[(L + 1):win]) * hr[L];
  }
  return total;
}

/**
  * Log probability that an individual is in the line list
  *
  * An individual is in the line list only if their entry event has
  * happened by the observation time and at least one of their dates is
  * recorded. Its probability is that of entry, from
  * chronodist_entry_lnorm(), less that of entry with nothing recorded, from
  * chronodist_none_recorded(). The same for every individual sharing
  * parameters, a pathway and a root window.
  *
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param parent,pdelay,order The pathway's parent event, delay into each
  *   event and topological order.
  * @param entry Entry event, 0 for the root.
  * @param depth Depth of the pathway's tree.
  * @param win Number of days the root event can fall on, ending at the
  *   observation time.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param pmiss Missingness probability of each event.
  * @param D Maximum delay.
  * @return The log probability.
  * @ingroup chronodist
  */
real chronodist_cond_lnorm(array[] vector pmf, array[] int parent,
                           array[] int pdelay, array[] int order, int entry,
                           int depth, int win, real pgrowth, int root_prior,
                           vector lq, vector pmiss, int D) {
  real lentry = chronodist_entry_lnorm(
    pmf, parent, pdelay, entry, depth, win, pgrowth, root_prior, lq, D
  );
  return log_diff_exp(lentry, log(chronodist_none_recorded(
    pmf, parent, pdelay, order, entry, depth, win, pgrowth, root_prior, lq,
    pmiss, D
  )));
}

/**
  * Log probability that an individual is in a line list without truncation
  *
  * With an infinite observation time every event has happened, so an
  * individual is in the line list if at least one date is recorded.
  *
  * @param pmiss Missingness probability of each event.
  * @param active Whether each event is in the pathway.
  * @return The log probability.
  * @ingroup chronodist
  */
real chronodist_inf_lnorm(vector pmiss, array[] int active) {
  real none = 1;
  for (e in 1:num_elements(pmiss)) {
    if (active[e]) {
      none *= pmiss[e];
    }
  }
  return log1m(none);
}

/**
  * Convolve a belief over a child's date into its parent's date
  *
  * One dot product per day. This follows convolve_with_rev_pmf() in
  * EpiNow2 v1.9.0 (MIT licence, inst/stan/functions/convolve.stan,
  * https://github.com/epiforecasts/EpiNow2/blob/v1.9.0/inst/stan/functions/convolve.stan),
  * which computes each output day as a dot product of a slice of the
  * input with a reversed pmf. That function convolves forward in time
  * (infections to reports). Here the message runs backward, from a
  * child's date to its parent's, so each parent day takes the forward
  * pmf against the child belief from that day on and no reversal is
  * needed. The code is written afresh, not copied.
  *
  * @param b Belief over the child's date (natural scale).
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @return For each parent day p, sum_d pmf[d] * b[p + d].
  * @ingroup chronodist
  */
vector chronodist_convolve(vector b, vector pmf) {
  int n = num_elements(b);
  int D = num_elements(pmf);
  vector[n] conv;
  for (j in 1:n) {
    int len = min(D, n - j + 1);
    conv[j] = dot_product(b[j:(j + len - 1)], pmf[1:len]);
  }
  return conv;
}

/**
  * Log message from an inner event to its parent
  *
  * An inner event with nothing recorded below it may also fall after the
  * grid, where it and its subtree are unrecorded with probability one; that
  * mass is added in closed form.
  *
  * @param bel Log belief over the event's date: its evidence plus the
  *   messages from its children.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param sub_obs Whether anything at or below the event is recorded.
  * @return Log message for each parent grid day.
  * @ingroup chronodist
  */
vector chronodist_inner_msg(vector bel, vector pmf, vector cdf, int D,
                            int sub_obs) {
  int n = num_elements(bel);
  real m = max(bel);
  vector[n] conv = chronodist_convolve(exp(bel - m), pmf);
  if (!sub_obs) {
    for (j in 1:n) {
      conv[j] += exp(-m) * (1 - chronodist_dcdf(cdf, n - j, D));
    }
  }
  return log(conv + chronodist_floor()) + m;
}

/**
  * Log-likelihood of one individual's recorded dates
  *
  * @param dates Recorded dates relative to the earliest,
  *   chronodist_missing_date() if missing.
  * @param g Pathway index.
  * @param tobs Observation time relative to the same anchor.
  * @param tref,win First day and number of days of the root window.
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param perror Probability a recorded date is wrong.
  * @param pmiss Probability a happened event is unrecorded, for each event,
  *   or negative for missing at random.
  * @param pgrowth,root_prior Growth rate of the root prior, 0 unless it
  *   grows, and the root prior, as in the group description.
  * @param lq Log root curve over the root window, used when `root_prior`
  *   is 2.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param D Maximum delay.
  * @param entry Event that puts an individual in the line list, 0 for the
  *   root. An unrecorded entry event must have happened by `tobs`. The
  *   normalisation by the probability of entry is in
  *   chronodist_entry_lnorm().
  * @return The log-likelihood.
  * @ingroup chronodist
  */
real chronodist_ll(array[] int dates, int g, int tobs, int tref, int win,
                   array[] vector pmf, array[] vector cdf, real perror,
                   vector pmiss,
                   real pgrowth, int root_prior, vector lq,
                   array[,] int active, array[,] int parent,
                   array[,] int pdelay, array[,] int order,
                   array[] int depth, int D, int entry) {
  int E = size(dates);
  int wstart = tref;
  int wlast = wstart + win - 1;
  int wend = min(wlast, tobs);
  array[E] int obs = chronodist_recorded(dates, active[g]);
  array[3] int bounds = chronodist_grid(
    dates, obs, depth[g], D, tobs, wstart, wend
  );
  int lo = bounds[1];
  int rhi = bounds[2];
  int n = bounds[3] - lo + 1;
  array[2, E] int sub = chronodist_subtrees(obs, parent[g], order[g]);
  // The entry event and the events above it must have happened by tobs, so
  // they get no mass beyond the grid.
  if (entry > 0) {
    int a = entry;
    while (a > 0) {
      sub[2, a] = 1;
      a = parent[g, a];
    }
  }
  // A wrong date is uniform over the root window.
  real log_err = log(perror) - log(win);
  real log_ok = log_sum_exp(log1m(perror), log_err);
  vector[E] log_kept = log1m(pmiss);
  vector[E] log_miss = log(pmiss);
  int r = order[g, 1];
  real grid_ll = negative_infinity();
  if (rhi >= lo) {
    array[E] vector[n] incoming;
    for (e in 1:E) {
      incoming[e] = rep_vector(0, n);
    }
    for (i in 1:E) {
      int e = order[g, E - i + 1];
      if (e == 0 || parent[g, e] == 0) {
        continue;
      }
      int k = pdelay[g, e];
      if (sub[1, e]) {
        vector[n] bel = incoming[e] + chronodist_evidence(
          n, lo, dates[e], obs[e], log_kept[e], log_err, log_ok, log_miss[e]
        );
        incoming[parent[g, e]] += chronodist_inner_msg(
          bel, pmf[k], cdf[k], D, sub[2, e]
        );
      } else {
        incoming[parent[g, e]] += chronodist_leaf_msg(
          n, lo, dates[e], obs[e], e != entry, pmf[k], cdf[k], D, tobs,
          perror, pmiss[e], log_kept[e], log_err
        );
      }
    }
    vector[n] lp = chronodist_root_lw(
      lo, n, tref, win, pgrowth, root_prior,
      chronodist_root_lnorm(pgrowth, win), lq
    );
    for (j in (rhi - lo + 2):n) {
      lp[j] = negative_infinity();
    }
    grid_ll = log_sum_exp(
      incoming[r]
      + chronodist_evidence(
        n, lo, dates[r], obs[r], log_kept[r], log_err, log_ok, log_miss[r]
      )
      + lp
    );
  }
  // Roots off the grid make every recorded date wrong. Before it every
  // event has happened, so each contributes a constant.
  vector[win] w = exp(chronodist_root_lw_back(win, pgrowth, root_prior, lq));
  vector[E] b = rep_vector(1, E);
  vector[E] late = rep_vector(0, E);
  for (e in 1:E) {
    if (active[g, e]) {
      b[e] = exp(obs[e] ? log_kept[e] + log_err : log_miss[e]);
      late[e] = !obs[e] && e != entry;
    }
  }
  real c_all = prod(b);
  real off = 0;
  int early = min(lo - 1, wend);
  if (early >= wstart) {
    off += c_all * sum(w[(wlast - early + 1):win]);
  }
  // After it, events near the observation time may not have happened yet.
  int after = max(rhi, wstart - 1);
  if (wend > after) {
    int u0 = wlast - wend + 1;
    int u1 = wlast - after;
    int L = depth[g] * (D - 1) + 1;
    // Far enough before the observation time every event has happened.
    if (tobs - wend >= L - 1) {
      off += c_all * sum(w[u0:u1]);
    } else {
      vector[L] hr = chronodist_far_root(
        pmf, parent[g], pdelay[g], order[g], b, late, L, D
      );
      for (u in u0:u1) {
        off += w[u] * hr[min(tobs - (wlast - u + 1), L - 1) + 1];
      }
    }
  }
  return log_sum_exp(grid_ll, log(off));
}

/**
  * Coefficients of the evidence each kind of record gives
  *
  * The evidence about an event's true date `t` is
  * `A 1(t = date) + B 1(t <= T) + C 1(t > T)`, with `T` the observation
  * time. Expanding it pins each true date to its record or leaves it free
  * before or after `T`, which is what makes the closed form possible. The
  * coefficients depend only on the parameters and on the kind of record,
  * so they are built once per stratum.
  *
  * @param perror Error probability.
  * @param pmiss Missingness probability of each event.
  * @param win Number of days in the root window, over which a wrong date
  *   is uniform.
  * @param entry Entry event, 0 for the root.
  * @return Rows `A`, `B` and `C`. Column `kind * E + e` is for event `e`
  *   with a record of kind 0 (unrecorded), 1 (recorded by `T`) or 2
  *   (recorded after `T`). The row indices built in R give each event's
  *   column, so a column above `E` means a recorded date.
  * @ingroup chronodist
  */
matrix chronodist_cf_kinds(real perror, vector pmiss, int win, int entry) {
  int E = num_elements(pmiss);
  matrix[3, 3 * E] cf = rep_matrix(0, 3, 3 * E);
  real err = perror / win;
  for (e in 1:E) {
    real kept = 1 - pmiss[e];
    cf[2, e] = pmiss[e];
    cf[3, e] = e != entry;
    cf[1, E + e] = kept * (1 - perror);
    cf[2, E + e] = kept * err;
    cf[2, 2 * E + e] = kept * err;
  }
  return cf;
}

/**
  * Message from a leaf to its parent on one day, in closed form
  *
  * `A f(d - u) + B F(T - u) + C (1 - F(T - u))` for a leaf recorded on day
  * `d`, where `f` and `F` are the delay pmf and CDF.
  *
  * @param u Parent date.
  * @param x Leaf event.
  * @param dates Recorded dates.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of chronodist_cf_kinds().
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @return The message.
  * @ingroup chronodist
  */
real chronodist_leaf_at(int u, int x, array[] int dates, array[,] int cfcol,
                        int ri, matrix cf, vector pmf, vector cdf, int D,
                        int tlim) {
  // The bounds checks of chronodist_dcdf() and chronodist_dpmf() are
  // inline so a constant or zero term adds no autodiff node. This is on the
  // hot path of every row, and the shared functions made the Ebola gradient
  // about 2% slower.
  int y = tlim - u;
  real b = cf[2, cfcol[ri, x]];
  real c = cf[3, cfcol[ri, x]];
  real out;
  if (y >= D - 1) {
    out = b;
  } else if (y < 0) {
    out = c;
  } else {
    out = b * cdf[y + 1] + c * (1 - cdf[y + 1]);
  }
  if (cfcol[ri, x] > size(dates)) {
    int z = dates[x] - u;
    if (z >= 0 && z < D) {
      out += cf[1, cfcol[ri, x]] * pmf[z + 1];
    }
  }
  // A CDF that rounds above 1 can make the message slightly negative. Not
  // fmax(), which would turn a NaN into 0 and hide it.
  return out < 0 ? 0 : out;
}

/**
  * Message from an event with one leaf below it to its parent, on one day
  *
  * The event `h` is pinned to its record or free. Free, the sum over its
  * date is the pmf or CDF of the two delays in sequence:
  * `A_h f_h(d_h - s) m_x(d_h) + B_h [A_x f_hx(d_x - s) + B_x F_hx(T - s) +
  * C_x (F_h(T - s) - F_hx(T - s))] + C_h C_x (1 - F_h(T - s))`.
  *
  * @param s Parent date.
  * @param h The event.
  * @param x Its leaf.
  * @param dates Recorded dates.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of chronodist_cf_kinds().
  * @param pmf_h,cdf_h Pmf and CDF of the delay into `h`.
  * @param conv,cconv Pmf and CDF of the two delays in sequence, over 0 to
  *   2 D - 2 days.
  * @param m_pin Message from the leaf to `h` on its recorded date.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @return The message.
  * @ingroup chronodist
  */
real chronodist_path_at(int s, int h, int x, array[] int dates,
                        array[,] int cfcol, int ri, matrix cf, vector pmf_h,
                        vector cdf_h, vector conv, vector cconv, real m_pin,
                        int D, int tlim) {
  // Bounds checks inline, as in chronodist_leaf_at().
  int L = 2 * D - 1;
  int y = tlim - s;
  real f_h = chronodist_dcdf(cdf_h, y, D);
  real f_hx = chronodist_dcdf(cconv, y, L);
  real c_x = cf[3, cfcol[ri, x]];
  real free = cf[2, cfcol[ri, x]] * f_hx + c_x * (f_h - f_hx);
  if (cfcol[ri, x] > size(dates)) {
    int z = dates[x] - s;
    if (z >= 0 && z < L) {
      free += cf[1, cfcol[ri, x]] * conv[z + 1];
    }
  }
  real out = cf[2, cfcol[ri, h]] * free
             + cf[3, cfcol[ri, h]] * c_x * (1 - f_h);
  if (cfcol[ri, h] > size(dates)) {
    int z = dates[h] - s;
    if (z >= 0 && z < D) {
      out += cf[1, cfcol[ri, h]] * pmf_h[z + 1] * m_pin;
    }
  }
  // CDFs that round above 1 or out of order can make it slightly negative.
  return out < 0 ? 0 : out;
}

/**
  * Message from the leaf below a child of the root on the child's record
  *
  * @param e The child of the root.
  * @param g Pathway.
  * @param below,pdelay Leaf below each child of the root, and delay into
  *   each event, by pathway.
  * @param dates Recorded dates.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of chronodist_cf_kinds().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @return The message, 0 if `e` has no leaf below it or no recorded date.
  * @ingroup chronodist
  */
real chronodist_m_pin(int e, int g, array[,] int below, array[,] int pdelay,
                      array[] int dates, array[,] int cfcol, int ri,
                      matrix cf, array[] vector pmf, array[] vector cdf,
                      int D, int tlim) {
  int x = below[g, e];
  if (x == 0 || cfcol[ri, e] <= size(dates)) {
    return 0;
  }
  int k = pdelay[g, x];
  return chronodist_leaf_at(
    dates[e], x, dates, cfcol, ri, cf, pmf[k], cdf[k], D, tlim
  );
}

/**
  * Product of the closed-form messages to the root on one day
  *
  * @param s Root date.
  * @param g Pathway.
  * @param kids Children of the root by pathway, padded with 0.
  * @param below Leaf below each child of the root by pathway, 0 for none.
  * @param pair Index into `conv` of each event with a leaf below it, by
  *   pathway.
  * @param pdelay Delay into each event by pathway.
  * @param dates Recorded dates.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of chronodist_cf_kinds().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @return The product of the messages.
  * @ingroup chronodist
  */
real chronodist_root_msg(int s, int g, array[,] int kids,
                         array[,] int below, array[,] int pair,
                         array[,] int pdelay, array[] int dates,
                         array[,] int cfcol, int ri, matrix cf,
                         array[] vector pmf, array[] vector cdf,
                         array[] vector conv, array[] vector cconv, int D,
                         int tlim) {
  real out = 1;
  for (j in 1:size(dates)) {
    int e = kids[g, j];
    if (e == 0) {
      break;
    }
    int k = pdelay[g, e];
    int x = below[g, e];
    if (x == 0) {
      out *= chronodist_leaf_at(
        s, e, dates, cfcol, ri, cf, pmf[k], cdf[k], D, tlim
      );
    } else {
      out *= chronodist_path_at(
        s, e, x, dates, cfcol, ri, cf, pmf[k], cdf[k], conv[pair[g, e]],
        cconv[pair[g, e]],
        chronodist_m_pin(
          e, g, below, pdelay, dates, cfcol, ri, cf, pmf, cdf, D, tlim
        ),
        D, tlim
      );
    }
  }
  return out;
}

/**
  * A tabulated function on a run of days, read backwards
  *
  * Entry `j` is `f` at `i0 - j + 1`, counted from 0. Below 0 it is `lo`,
  * and from `len` on it is `hi`. Slices rather than a loop, so a run of
  * days costs one node of the autodiff tree rather than one per day.
  *
  * @param f The function, from 0.
  * @param i0 Index of the first entry.
  * @param n Number of entries.
  * @param lo,hi Values below 0 and from `len` on.
  * @param len First index at which the value is `hi`.
  * @return The `n` values.
  * @ingroup chronodist
  */
vector chronodist_rev_seg(vector f, int i0, int n, real lo, real hi,
                          int len) {
  int top = min(i0, len - 1);
  int bottom = max(i0 - n + 1, 0);
  int n_hi = min(n, max(0, i0 - len + 1));
  int n_mid = max(0, top - bottom + 1);
  vector[n] out;
  if (n_hi > 0) {
    out[1:n_hi] = rep_vector(hi, n_hi);
  }
  if (n_mid > 0) {
    out[(n_hi + 1):(n_hi + n_mid)] = reverse(f[(bottom + 1):(top + 1)]);
  }
  if (n_hi + n_mid < n) {
    out[(n_hi + n_mid + 1):n] = rep_vector(lo, n - n_hi - n_mid);
  }
  return out;
}

/**
  * Whether a tabulated function read backwards is constant on a run of days
  *
  * @param i0,n,len As in chronodist_rev_seg().
  * @return 0 if every entry is below 0, 1 if every entry is from `len` on,
  *   and -1 otherwise.
  * @ingroup chronodist
  */
int chronodist_seg_kind(int i0, int n, int len) {
  if (i0 - n + 1 >= len) {
    return 1;
  }
  if (i0 < 0) {
    return 0;
  }
  return -1;
}

/**
  * Message from a child of the root without its recorded-date terms
  *
  * The terms of a child's message to the root that do not pin a recorded
  * date (see chronodist_kid_coef()), by the number of days `u` the root
  * falls before the observation time. They depend only on which events are
  * recorded, so they are the same for every row of a stratum with that
  * pathway and pattern.
  *
  * @param e The child of the root.
  * @param x The leaf below it, 0 if it is a leaf.
  * @param g,pair,pdelay,cfcol,ri,cf,cdf,cconv,D As in chronodist_root_msg().
  * @return Entry `u + 1` for `u` from 0 to `2 D - 3`. From `D - 1` days for
  *   a leaf, and from `2 D - 2` days otherwise, the terms are constant: `B`
  *   of the child, times `B` of its leaf if it has one.
  * @ingroup chronodist
  */
vector chronodist_kid_free(int e, int x, int g, array[,] int pair,
                           array[,] int pdelay, array[,] int cfcol, int ri,
                           matrix cf, array[] vector cdf,
                           array[] vector cconv, int D) {
  int L = 2 * D - 1;
  int k = pdelay[g, e];
  real b_e = cf[2, cfcol[ri, e]];
  real c_e = cf[3, cfcol[ri, e]];
  if (x == 0) {
    vector[L - 1] out = rep_vector(b_e, L - 1);
    if (D > 1) {
      out[1:(D - 1)] = c_e + (b_e - c_e) * cdf[k][1:(D - 1)];
    }
    return out;
  }
  int p = pair[g, e];
  real b_x = cf[2, cfcol[ri, x]];
  real c_x = cf[3, cfcol[ri, x]];
  vector[L - 1] f_e = rep_vector(1, L - 1);
  if (D > 1) {
    f_e[1:(D - 1)] = cdf[k][1:(D - 1)];
  }
  vector[L - 1] f_ex = cconv[p][1:(L - 1)];
  return c_e * c_x + (b_e - c_e) * c_x * f_e + b_e * (b_x - c_x) * f_ex;
}

/**
  * chronodist_root_msg_vec() with the unpinned terms looked up
  *
  * @param a,n,g,kids,below,pair,pdelay,dates,cfcol,ri,cf,pmf,cdf,conv,cconv,D,tlim
  *   As in chronodist_root_msg_vec().
  * @param kfree chronodist_kid_free() of each child of the root, or empty
  *   to compute the terms here.
  * @return The product of the messages on each day.
  * @ingroup chronodist
  */
vector chronodist_root_msg_cached(int a, int n, int g, array[,] int kids,
                                  array[,] int below, array[,] int pair,
                                  array[,] int pdelay, array[] int dates,
                                  array[,] int cfcol, int ri, matrix cf,
                                  array[] vector pmf, array[] vector cdf,
                                  array[] vector conv, array[] vector cconv,
                                  int D, int tlim, array[] vector kfree) {
  int E = size(dates);
  int cached = size(kfree) > 0;
  int L = 2 * D - 1;
  // The product is `scale` times `out`, with `out` used only once a message
  // varies over the run.
  real scale = 1;
  int has_scale = 0;
  int has_out = 0;
  vector[n] out;
  for (j in 1:E) {
    int e = kids[g, j];
    if (e == 0) {
      break;
    }
    int k = pdelay[g, e];
    int x = below[g, e];
    int fk = chronodist_seg_kind(tlim - a, n, D - 1);
    int pin_e = cfcol[ri, e] > E
                && chronodist_seg_kind(dates[e] - a, n, D) < 0;
    // The message is `m0` plus `mv` where `has_mv`.
    real m0;
    // Whether `m0` is added to `mv`, so a zero costs no vector.
    int add_m0 = 1;
    int has_mv = 0;
    vector[n] mv;
    if (x == 0) {
      real b = cf[2, cfcol[ri, e]];
      real c = cf[3, cfcol[ri, e]];
      if (fk >= 0) {
        m0 = c + (b - c) * fk;
      } else if (cached) {
        m0 = 0;
        add_m0 = 0;
        mv = chronodist_rev_seg(kfree[j], tlim - a, n, c, b, D - 1);
        has_mv = 1;
      } else {
        m0 = c;
        mv = (b - c) * chronodist_rev_seg(cdf[k], tlim - a, n, 0, 1, D - 1);
        has_mv = 1;
      }
      if (pin_e) {
        vector[n] t = cf[1, cfcol[ri, e]]
                      * chronodist_rev_seg(pmf[k], dates[e] - a, n, 0, 0, D);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
    } else {
      int p = pair[g, e];
      int fxk = chronodist_seg_kind(tlim - a, n, L - 1);
      int pin_x = cfcol[ri, x] > E
                  && chronodist_seg_kind(dates[x] - a, n, L) < 0;
      real b_e = cf[2, cfcol[ri, e]];
      real c_e = cf[3, cfcol[ri, e]];
      real b_x = cf[2, cfcol[ri, x]];
      real c_x = cf[3, cfcol[ri, x]];
      if (fk >= 0 && fxk >= 0) {
        m0 = b_e * (b_x * fxk + c_x * (fk - fxk)) + c_e * c_x * (1 - fk);
      } else if (cached) {
        m0 = 0;
        add_m0 = 0;
        mv = chronodist_rev_seg(
          kfree[j], tlim - a, n, c_e * c_x, b_e * b_x, L - 1
        );
        has_mv = 1;
      } else {
        vector[n] f_e = chronodist_rev_seg(cdf[k], tlim - a, n, 0, 1, D - 1);
        vector[n] f_ex = chronodist_rev_seg(
          cconv[p], tlim - a, n, 0, 1, L - 1
        );
        m0 = 0;
        add_m0 = 0;
        mv = b_e * (b_x * f_ex + c_x * (f_e - f_ex))
             + c_e * c_x * (1 - f_e);
        has_mv = 1;
      }
      if (pin_x) {
        vector[n] t = b_e * cf[1, cfcol[ri, x]]
                      * chronodist_rev_seg(conv[p], dates[x] - a, n, 0, 0, L);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
      if (pin_e) {
        vector[n] t = cf[1, cfcol[ri, e]] * chronodist_m_pin(
          e, g, below, pdelay, dates, cfcol, ri, cf, pmf, cdf, D, tlim
        ) * chronodist_rev_seg(pmf[k], dates[e] - a, n, 0, 0, D);
        mv = has_mv ? mv + t : t;
        has_mv = 1;
      }
    }
    if (!has_mv) {
      scale *= m0;
      has_scale = 1;
    } else if (has_out) {
      if (add_m0) {
        mv += m0;
      }
      out = out .* mv;
    } else {
      out = add_m0 ? mv + m0 : mv;
      has_out = 1;
    }
  }
  if (!has_out) {
    return rep_vector(scale, n);
  }
  return has_scale ? scale * out : out;
}

/**
  * Product of the closed-form messages to the root on a run of days
  *
  * chronodist_root_msg() on each of `n` days from `a`, as vectors. Unlike
  * it, a message is not floored at 0, so the caller floors the sum. A CDF
  * that is 0 or 1 on every day of the run, as every CDF is outside real
  * time, and a pmf that is 0 on every day, are folded into constants, so
  * the run costs a vector only for the terms that vary on it.
  *
  * @param a First root date.
  * @param n Number of days.
  * @param g,kids,below,pair,pdelay,dates,cfcol,ri,cf,pmf,cdf,conv,cconv,D,tlim
  *   As in chronodist_root_msg().
  * @return The product of the messages on each day.
  * @ingroup chronodist
  */
vector chronodist_root_msg_vec(int a, int n, int g, array[,] int kids,
                               array[,] int below, array[,] int pair,
                               array[,] int pdelay, array[] int dates,
                               array[,] int cfcol, int ri, matrix cf,
                               array[] vector pmf, array[] vector cdf,
                               array[] vector conv, array[] vector cconv,
                               int D, int tlim) {
  array[0] vector[1] none;
  return chronodist_root_msg_cached(
    a, n, g, kids, below, pair, pdelay, dates, cfcol, ri, cf, pmf, cdf, conv,
    cconv, D, tlim, none
  );
}

/**
  * chronodist_late_tail() for a pathway the closed form applies to
  *
  * A root after every recorded date pins no date, so its message is the
  * product of the unpinned terms of each child (chronodist_kid_free()).
  * This needs no convolution of the delays, unlike chronodist_far_root().
  *
  * @param kfree chronodist_kid_free() of each child of the root.
  * @param b_root `B` coefficient of the root.
  * @param depth Depth of the pathway's tree.
  * @param win Number of days the root can fall on, ending at `T`.
  * @param pgrowth,root_prior,lq As in chronodist_late_tail().
  * @param D Maximum delay.
  * @return As chronodist_late_tail().
  * @ingroup chronodist
  */
vector chronodist_late_tail_closed(array[] vector kfree, real b_root,
                                   int depth, int win, real pgrowth,
                                   int root_prior, vector lq, int D) {
  int reach = depth * (D - 1);
  int n = min(reach, win);
  vector[reach] out = rep_vector(0, reach);
  if (n < 1) {
    return out;
  }
  vector[n] hr = rep_vector(b_root, n);
  for (j in 1:size(kfree)) {
    hr = hr .* kfree[j][1:n];
  }
  vector[win] lw = chronodist_root_lw_back(win, pgrowth, root_prior, lq);
  out[1:n] = cumulative_sum(exp(lw[1:n]) .* hr);
  // The root cannot fall before the window.
  if (n < reach) {
    out[(n + 1):reach] = rep_vector(out[n], reach - n);
  }
  return out;
}

/**
  * Root days on which the closed-form messages vary
  *
  * Further below every recorded date than the longest path, and further
  * before the observation time than that, every message to the root is
  * constant. Those days are summed in closed form.
  *
  * @param lo,tc First and last day the root can take.
  * @param min_obs,max_obs Earliest and latest recorded dates.
  * @param tlim Observation time.
  * @param reach Longest path in days, depth * (D - 1).
  * @param near Whether the row is near enough its observation time to be
  *   truncated.
  * @return Up to two sorted, disjoint runs of days {first, last}, an empty
  *   one with first > last.
  * @ingroup chronodist
  */
array[,] int chronodist_closed_days(int lo, int tc, int min_obs,
                                   int max_obs, int tlim, int reach,
                                   int near) {
  array[2, 2] int iv;
  iv[1] = {max(lo, min_obs - reach), min(tc, max_obs)};
  iv[2] = {1, 0};
  if (near) {
    iv[2] = {max(lo, tlim - reach + 1), min(tc, tlim)};
  }
  if (iv[1, 1] > iv[1, 2]) {
    iv[1] = iv[2];
    iv[2] = {1, 0};
  }
  if (iv[2, 1] <= iv[2, 2]) {
    if (iv[2, 1] < iv[1, 1]) {
      array[2] int tmp = iv[1];
      iv[1] = iv[2];
      iv[2] = tmp;
    }
    if (iv[2, 1] <= iv[1, 2] + 1) {
      iv[1, 2] = max(iv[1, 2], iv[2, 2]);
      iv[2] = {1, 0};
    }
  }
  return iv;
}

/**
  * Total weight of the root prior over a run of days
  *
  * The sum of exp(chronodist_root_lw()) from `a` to `b`, without a vector
  * of daily weights.
  *
  * @param a,b First and last day, within the root window.
  * @param tref,win,root_prior,lnorm As in chronodist_root_lw().
  * @param pgrowth Growth rate of the root prior, 0 unless it grows.
  * @param cw Running sums of the root curve's weights from the window's
  *   first day, starting at 0. Used when `root_prior` is 2.
  * @return The sum of the prior weights from `a` to `b`.
  * @ingroup chronodist
  */
real chronodist_root_wsum(int a, int b, int tref, int win, real pgrowth,
                          int root_prior, real lnorm, vector cw) {
  if (root_prior == 2) {
    // The curve's window starts on `tref` and has no weight outside it.
    int W = num_elements(cw) - 1;
    int a1 = max(a, tref) - tref + 1;
    int b1 = min(b - tref + 1, W);
    return b1 < a1 ? 0 : cw[b1 + 1] - cw[a1];
  }
  if (b < a) {
    return 0;
  }
  if (root_prior == 0) {
    return (b - a + 1.0) / win;
  }
  return exp(
    pgrowth * (a - tref - win + 1) - lnorm
    + chronodist_root_lnorm(-pgrowth, b - a + 1)
  );
}

/**
  * Whether a closed-form basis function is a pmf rather than a CDF
  *
  * Basis functions are numbered delay pmfs `1:K`, delay CDFs `K + 1:K`,
  * pair pmfs `2K + 1:P` and pair CDFs `2K + P + 1:P`.
  *
  * @param b Basis function.
  * @param K Number of delays.
  * @param P Number of pairs of delays in sequence.
  * @return 1 for a pmf, 0 for a CDF.
  * @ingroup chronodist
  */
int chronodist_is_pmf(int b, int K, int P) {
  return b <= K || (b > 2 * K && b <= 2 * K + P);
}

/**
  * Number of days a closed-form basis function is tabulated over
  *
  * @param b Basis function, numbered as in chronodist_is_pmf().
  * @param K Number of delays.
  * @param D Maximum delay.
  * @return D for a single delay, 2 D - 1 for a pair.
  * @ingroup chronodist
  */
int chronodist_basis_len(int b, int K, int D) {
  return b <= 2 * K ? D : 2 * D - 1;
}

/**
  * A closed-form basis function
  *
  * @param b Basis function, numbered as in chronodist_is_pmf().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @return The tabulated function.
  * @ingroup chronodist
  */
vector chronodist_basis(int b, array[] vector pmf, array[] vector cdf,
                        array[] vector conv, array[] vector cconv) {
  int K = size(pmf);
  int P = size(conv);
  if (b <= K) {
    return pmf[b];
  }
  if (b <= 2 * K) {
    return cdf[b - K];
  }
  if (b <= 2 * K + P) {
    return conv[b - 2 * K];
  }
  return cconv[b - 2 * K - P];
}

/**
  * Growth-weighted lag table of a pmf against another basis function
  *
  * `out[delta + a] = sum_u exp(-rho u) phi(u) psi(u + delta)` for lags
  * `delta` from `1 - a` to `b - 1`, where `a` and `b` are the lengths of
  * `phi` and `psi`. A CDF `psi` is 0 below 0 and 1 from its last day on.
  * The sum over the root's date of the product of a pmf term and another
  * term is one entry.
  *
  * @param phi A pmf.
  * @param psi A pmf or CDF.
  * @param psi_cdf Whether `psi` is a CDF.
  * @param rho Growth rate of the root prior, 0 for a flat prior.
  * @param n_out Length of the padded output.
  * @return The table, padded with zeros.
  * @ingroup chronodist
  */
vector chronodist_lag_table(vector phi, vector psi, int psi_cdf, real rho,
                            int n_out) {
  int a = num_elements(phi);
  int b = num_elements(psi);
  vector[a] wphi = phi .* exp(-rho * linspaced_vector(a, 0, a - 1));
  vector[a] above = reverse(cumulative_sum(reverse(wphi)));
  int top = psi_cdf ? b - 2 : b - 1;
  vector[n_out] out = rep_vector(0, n_out);
  for (j in 1:(a + b - 1)) {
    int delta = j - a;
    int u0 = max(0, -delta);
    int u1 = min(a - 1, top - delta);
    if (u0 <= u1) {
      out[j] = dot_product(
        wphi[(u0 + 1):(u1 + 1)], psi[(u0 + delta + 1):(u1 + delta + 1)]
      );
    }
    if (psi_cdf) {
      int c0 = max(0, b - 1 - delta);
      if (c0 <= a - 1) {
        out[j] += above[c0 + 1];
      }
    }
  }
  return out;
}

/**
  * Growth-weighted upper tail sums of a CDF or a product of two CDFs
  *
  * `out[u0 + 1] = sum_{u = u0}^{L - 1} exp(-rho u) g(u)` for `u0` from 0 to
  * `L`, where `g` is the CDF or product and equals 1 from day `L` on.
  *
  * @param g1,g2 CDFs.
  * @param has2 Whether to multiply by `g2`.
  * @param rho Growth rate of the root prior, 0 for a flat prior.
  * @param n_out Length of the padded output.
  * @return The table, padded with zeros.
  * @ingroup chronodist
  */
vector chronodist_tail_table(vector g1, vector g2, int has2, real rho,
                             int n_out) {
  int n1 = num_elements(g1);
  int n2 = has2 ? num_elements(g2) : 0;
  int lg = max(n1, n2) - 1;
  vector[n_out] out = rep_vector(0, n_out);
  for (i in 1:lg) {
    int u = lg - i;
    real g = u >= n1 - 1 ? 1 : g1[u + 1];
    if (has2 && u < n2 - 1) {
      g *= g2[u + 1];
    }
    out[u + 1] = out[u + 2] + exp(-rho * u) * g;
  }
  return out;
}

/**
  * Sum over the root's date of the product of two message terms
  *
  * Each term is a basis function of the root date `t`, a pmf at
  * `offset - t` or a CDF at `tobs - t`, or a constant (basis 0). The root
  * prior weights each day by `exp(rho (t - tend) - lnorm)`. With growth
  * that weight is applied on the log scale, as `exp(rho (t - tend))` and
  * `exp(lnorm)` can each overflow when their ratio does not. A pmf term
  * is zero outside the root's range, so its sum is a lag table entry or
  * its mass. Two CDF terms, or one and a constant, sum to a tail table
  * entry over the root's range. Two constants sum to the prior's weight on
  * that range. Without growth every weight is `1 / win`, so a pmf term is
  * a table entry over `win`.
  *
  * @param b1,o1 Basis function and offset of the first term.
  * @param b2,o2 Basis function and offset of the second term.
  * @param lo,tc First and last day the root can take.
  * @param tend Last day of the root window, which a growing prior is
  *   relative to.
  * @param rho Growth rate.
  * @param root_prior 1 if the root prior grows at rate `rho`, 0 if it is
  *   flat.
  * @param lnorm Log normalising constant of the root prior.
  * @param tab Output of chronodist_tables() for the stratum.
  * @param lagid,tailid Index of each combination in the lag and tail
  *   tables.
  * @param K,P Numbers of delays and of pairs of delays.
  * @param D Maximum delay.
  * @return The prior-weighted sum.
  * @ingroup chronodist
  */
real chronodist_term_sum(int b1, int o1, int b2, int o2, int lo, int tc,
                         int tend, real rho, int root_prior, real lnorm,
                         array[] vector tab, array[,] int lagid,
                         array[,] int tailid, int K, int P, int D) {
  if (b1 == 0 && b2 == 0) {
    if (root_prior == 0) {
      return (tc - lo + 1) * exp(-lnorm);
    }
    return exp(
      rho * (lo - tend) - lnorm + chronodist_root_lnorm(-rho, tc - lo + 1)
    );
  }
  int p1 = b1 > 0 && chronodist_is_pmf(b1, K, P);
  int p2 = b2 > 0 && chronodist_is_pmf(b2, K, P);
  int n_tab = size(tab);
  if (p1 || p2) {
    int phi = b1;
    int psi = b2;
    int o_phi = o1;
    int o_psi = o2;
    if (!p1 || (p2 && b2 < b1)) {
      phi = b2;
      psi = b1;
      o_phi = o2;
      o_psi = o1;
    }
    real value;
    if (psi == 0) {
      value = tab[n_tab, phi];
    } else {
      int a = chronodist_basis_len(phi, K, D);
      int delta = o_psi - o_phi;
      if (delta < 1 - a) {
        return 0;
      }
      if (delta > chronodist_basis_len(psi, K, D) - 1) {
        if (chronodist_is_pmf(psi, K, P)) {
          return 0;
        }
        value = tab[n_tab, phi];
      } else {
        value = tab[lagid[phi, psi], delta + a];
      }
    }
    if (root_prior == 0) {
      return value * exp(-lnorm);
    }
    return exp(rho * (o_phi - tend) - lnorm) * value;
  }
  int g1 = b1 == 0 ? b2 : (b2 == 0 ? b1 : min(b1, b2));
  int g2 = b1 == 0 || b2 == 0 ? 0 : max(b1, b2);
  int tobs = b1 == 0 ? o2 : o1;
  int lg = max(
    chronodist_basis_len(g1, K, D),
    g2 > 0 ? chronodist_basis_len(g2, K, D) : 0
  ) - 1;
  int u0 = tobs - tc;
  int u1 = tobs - lo;
  int id = tailid[g1, g2 + 1];
  real s = 0;
  if (u0 < lg) {
    s = tab[id, u0 + 1] - tab[id, min(u1 + 1, lg) + 1];
  }
  // Days from `a` on, where the CDFs are one, sum in closed form.
  int a = max(u0, lg);
  if (root_prior == 0) {
    return (s + max(u1 - a + 1, 0)) * exp(-lnorm);
  }
  real lw = rho * (tobs - tend) - lnorm;
  real out = exp(lw) * s;
  if (a <= u1) {
    out += exp(lw - rho * a + chronodist_root_lnorm(rho, u1 - a + 1));
  }
  return out;
}

/**
  * Coefficient of one term of a message to the root
  *
  * A leaf `e` gives `A f(d_e - t) + (B - C) F(T - t) + C`. An event `e`
  * with leaf `x` below it gives
  * `A_e m_x(d_e) f_e(d_e - t) + B_e A_x f_ex(d_x - t) +
  * B_e (B_x - C_x) F_ex(T - t) + (B_e - C_e) C_x F_e(T - t) + C_e C_x`.
  * Far from the observation time every CDF is one and folds into the
  * constant. The
  * basis function and offset of each term are in the row indices built in
  * R.
  *
  * @param j Term, 1 to 5 in the order above.
  * @param e The child of the root.
  * @param x The leaf below it, 0 if it is a leaf.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of chronodist_cf_kinds().
  * @param m_pin Message from `x` to `e` on `e`'s recorded date.
  * @param near Whether the row is near enough its observation time to be
  *   truncated.
  * @return The coefficient.
  * @ingroup chronodist
  */
real chronodist_kid_coef(int j, int e, int x, array[,] int cfcol, int ri,
                         matrix cf, real m_pin, int near) {
  real b_e = cf[2, cfcol[ri, e]];
  real c_e = cf[3, cfcol[ri, e]];
  if (x == 0) {
    if (j == 1) {
      return cf[1, cfcol[ri, e]];
    }
    if (j == 2) {
      return b_e - c_e;
    }
    return near ? c_e : b_e;
  }
  if (j == 1) {
    return cf[1, cfcol[ri, e]] * m_pin;
  }
  real b_x = cf[2, cfcol[ri, x]];
  real c_x = cf[3, cfcol[ri, x]];
  if (j == 2) {
    return b_e * cf[1, cfcol[ri, x]];
  }
  if (j == 3) {
    return b_e * (b_x - c_x);
  }
  if (j == 4) {
    return (b_e - c_e) * c_x;
  }
  return near ? c_e * c_x : b_e * b_x;
}

/**
  * Sum over a free root's date with at most two children, from tables
  *
  * Expands the product of the children's messages into pairs of terms and
  * sums each with chronodist_term_sum(), so the cost does not grow with the
  * maximum delay. The basis function and offset of each term come from the
  * row indices built in R.
  *
  * @param g Pathway.
  * @param n_kids Number of children of the root, at most 2.
  * @param kids,below Children of the root and the leaf below each, by
  *   pathway.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param basis,term_offset Basis function and offset of each term of each
  *   child's message, by row, built in R.
  * @param cf Output of chronodist_cf_kinds().
  * @param m1,m2 chronodist_m_pin() of each child.
  * @param near Whether the row is near enough its observation time to be
  *   truncated.
  * @param lo,tc First and last day the root can take.
  * @param tend Last day of the root window, which a growing prior is
  *   relative to.
  * @param rho,root_prior As in chronodist_term_sum().
  * @param lnorm Log normalising constant of the root prior.
  * @param tab,lagid,tailid As in chronodist_term_sum().
  * @param K,P Numbers of delays and of pairs of delays.
  * @param D Maximum delay.
  * @return The prior-weighted sum of the product of the messages.
  * @ingroup chronodist
  */
real chronodist_free_table(int g, int n_kids, array[,] int kids,
                           array[,] int below, array[,] int cfcol,
                           array[,,] int basis, array[,,] int term_offset,
                           int ri,
                           matrix cf, real m1, real m2, int near,
                           int lo, int tc, int tend, real rho, int root_prior,
                           real lnorm, array[] vector tab,
                           array[,] int lagid, array[,] int tailid, int K,
                           int P, int D) {
  if (n_kids == 0) {
    return chronodist_term_sum(
      0, 0, 0, 0, lo, tc, tend, rho, root_prior, lnorm, tab, lagid, tailid, K,
      P, D
    );
  }
  int e1 = kids[g, 1];
  int x1 = below[g, e1];
  real s = 0;
  if (n_kids == 1) {
    for (j in 1:5) {
      int b = basis[ri, 1, j];
      if (b >= 0) {
        s += chronodist_kid_coef(j, e1, x1, cfcol, ri, cf, m1, near)
             * chronodist_term_sum(
               b, term_offset[ri, 1, j], 0, 0, lo, tc, tend, rho, root_prior,
               lnorm, tab, lagid, tailid, K, P, D
             );
      }
    }
    return s < 0 ? 0 : s;
  }
  int e2 = kids[g, 2];
  int x2 = below[g, e2];
  for (j in 1:5) {
    int b1 = basis[ri, 1, j];
    if (b1 < 0) {
      continue;
    }
    real inner = 0;
    for (i in 1:5) {
      int b2 = basis[ri, 2, i];
      if (b2 >= 0) {
        inner += chronodist_kid_coef(i, e2, x2, cfcol, ri, cf, m2, near)
                 * chronodist_term_sum(
                   b1, term_offset[ri, 1, j], b2, term_offset[ri, 2, i], lo,
                   tc, tend, rho, root_prior, lnorm, tab, lagid, tailid, K, P,
                   D
                 );
      }
    }
    s += chronodist_kid_coef(j, e1, x1, cfcol, ri, cf, m1, near) * inner;
  }
  // Signed coefficients such as B - C can cancel to slightly below zero.
  return s < 0 ? 0 : s;
}

/**
  * Sum over a free root's date, day by day where the messages vary
  *
  * For roots with more than two children. Runs of days on which every
  * message is constant are summed in closed form.
  *
  * @param g Pathway.
  * @param kids,below,pair,pdelay As in chronodist_root_msg().
  * @param dates Recorded dates.
  * @param cfcol,ri Evidence coefficient column of each event by row, built
  *   in R, and the row.
  * @param cf Output of chronodist_cf_kinds().
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @param lo,tc First and last day the root can take.
  * @param min_obs,max_obs Earliest and latest recorded dates.
  * @param tlim Observation time.
  * @param reach Longest path in days.
  * @param near Whether the row is near enough its observation time to be
  *   truncated.
  * @param tref,win First day and number of days of the root window.
  * @param pgrowth,root_prior,lnorm,lq As in chronodist_root_lw().
  * @param wq,cw The root curve's weights over its window and their running
  *   sums, starting at 0. Used when `root_prior` is 2.
  * @param kfree As in chronodist_root_msg_cached().
  * @param D Maximum delay.
  * @return The prior-weighted sum of the product of the messages.
  * @ingroup chronodist
  */
real chronodist_free_window(int g, array[,] int kids, array[,] int below,
                            array[,] int pair, array[,] int pdelay,
                            array[] int dates, array[,] int cfcol, int ri,
                            matrix cf, array[] vector pmf,
                            array[] vector cdf, array[] vector conv,
                            array[] vector cconv, int lo, int tc,
                            int min_obs, int max_obs, int tlim, int reach,
                            int near, int tref, int win, real pgrowth,
                            int root_prior, real lnorm, vector lq, vector wq,
                            vector cw, array[] vector kfree, int D) {
  array[2, 2] int iv = chronodist_closed_days(
    lo, tc, min_obs, max_obs, tlim, reach, near
  );
  real free = 0;
  int next = lo;
  for (j in 1:2) {
    if (iv[j, 1] > iv[j, 2]) {
      continue;
    }
    if (iv[j, 1] > next) {
      free += chronodist_root_wsum(
        next, iv[j, 1] - 1, tref, win, pgrowth, root_prior, lnorm, cw
      ) * chronodist_root_msg(
        next, g, kids, below, pair, pdelay, dates, cfcol, ri, cf, pmf, cdf,
        conv, cconv, D, tlim
      );
    }
    int n = iv[j, 2] - iv[j, 1] + 1;
    vector[n] w;
    if (root_prior == 2) {
      // The curve's weights are built once, and the caller keeps the root's
      // days within its window.
      w = wq[(iv[j, 1] - tref + 1):(iv[j, 2] - tref + 1)];
    } else {
      w = exp(chronodist_root_lw(
        iv[j, 1], n, tref, win, pgrowth, root_prior, lnorm, lq
      ));
    }
    free += dot_product(w, chronodist_root_msg_cached(
      iv[j, 1], n, g, kids, below, pair, pdelay, dates, cfcol, ri, cf, pmf,
      cdf, conv, cconv, D, tlim, kfree
    ));
    next = iv[j, 2] + 1;
  }
  if (next <= tc) {
    free += chronodist_root_wsum(
      next, tc, tref, win, pgrowth, root_prior, lnorm, cw
    ) * chronodist_root_msg(
      next, g, kids, below, pair, pdelay, dates, cfcol, ri, cf, pmf, cdf, conv,
      cconv, D, tlim
    );
  }
  // Messages that round slightly below zero can make the sum negative.
  return free < 0 ? 0 : free;
}

/**
  * Log-likelihood of one individual's recorded dates, in closed form
  *
  * The same likelihood as chronodist_ll() for trees of depth one or two in
  * which every event below the root has at most one child. Each event's
  * evidence is expanded into a pinned date and a free date before or after
  * the observation time (chronodist_cf_kinds()), so the sum over every
  * date below the root takes a few lookups in delay pmfs and CDFs and in
  * those of pairs of delays in sequence, built once per stratum. A pinned
  * root takes one more lookup per child. For a free root with at most two
  * children, each pair of message terms sums over the root's date to one
  * entry of a table built once per stratum (chronodist_free_table()). With
  * more children the root's date is summed day by day where the messages
  * vary (chronodist_free_window()). The root falls anywhere in its window,
  * up to `tcut`, as a wrong date lets it fall far from every record. Where the window starts less than `depth * D`
  * days before the earliest recorded date, the root's date is summed day by
  * day. Everything that depends only on the row's
  * dates (which dates are recorded, the root's days and the terms of each
  * message) is in row indices built once in R.
  *
  * @param dates Recorded dates relative to the earliest,
  *   chronodist_missing_date() if missing.
  * @param g Pathway index.
  * @param tobs Observation time relative to the same anchor,
  *   chronodist_inf_time() for none.
  * @param tcut Last day of the root's window summed here. A row far from
  *   its observation time sums its roots up to `depth * (D - 1)` days before
  *   it here, with no observation time, and the later roots in `tail`.
  * @param tref,win First day and number of days of the root window.
  * @param cfcol Evidence coefficient column of each event by row, built
  *   in R. Above the number of events means a recorded date.
  * @param root The earliest and the latest recorded date by row, built in
  *   R.
  * @param basis,term_offset As in chronodist_free_table().
  * @param ri The row.
  * @param cf Output of chronodist_cf_kinds() for the stratum.
  * @param pmf,cdf Daily pmf of each delay over 0 to D - 1 days and its
  *   cumulative sum.
  * @param conv,cconv Pmf and CDF of each pair of delays in sequence.
  * @param tab Output of chronodist_tables() for the stratum.
  * @param rho,root_prior,lnorm,lq As in chronodist_root_lw().
  * @param wq,cw As in chronodist_free_window().
  * @param near Whether the row is near enough its observation time to be
  *   truncated.
  * @param order,depth Pathway tree structure.
  * @param kids,below Children of the root and the leaf below each, by
  *   pathway.
  * @param pair,pdelay As in chronodist_root_msg().
  * @param lagid,tailid Index of each combination of basis functions in the
  *   lag and tail tables of `tab`.
  * @param tail Likelihood of the roots after `tcut`, added to the sum.
  * @param kfree As in chronodist_root_msg_cached().
  * @param D Maximum delay.
  * @return The log-likelihood, before normalising by the probability of
  *   entry. It is floored at chronodist_floor(), so an impossible row
  *   gives about -690 rather than -inf.
  * @ingroup chronodist
  */
real chronodist_closed_ll(array[] int dates, int g, int tobs, int tcut,
                          int tref, int win, array[,] int cfcol, array[,] int root,
                          array[,,] int basis, array[,,] int term_offset,
                          int ri, matrix cf, array[] vector pmf,
                          array[] vector cdf, array[] vector conv, array[] vector cconv,
                          array[] vector tab, real rho, int root_prior,
                          real lnorm, vector lq, vector wq, vector cw,
                          int near, array[,] int order,
                          array[] int depth, array[,] int kids,
                          array[,] int below, array[,] int pair,
                          array[,] int pdelay, array[,] int lagid,
                          array[,] int tailid, real tail,
                          array[] vector kfree, int D) {
  int E = size(dates);
  int K = size(pmf);
  int P = size(conv);
  // The root can fall on any day of its window, up to `tcut`. A wrong date
  // lets it fall far from every record.
  int wstart = tref;
  int tc = min(wstart + win - 1, tcut);
  int min_obs = root[ri, 1];
  // The first day a delay reaches the root from a recorded date.
  int reach_lo = min_obs - depth[g] * D;
  int r = order[g, 1];
  int n_kids = 0;
  while (n_kids < E && kids[g, n_kids + 1] > 0) {
    n_kids += 1;
  }
  real lik = 0;
  if (cfcol[ri, r] > E && dates[r] <= tc && dates[r] >= wstart) {
    // A root curve's weights are cached in `wq`.
    real w = root_prior == 2
               ? wq[dates[r] - tref + 1]
               : exp(chronodist_root_lw(
                   dates[r], 1, tref, win, rho, root_prior, lnorm, lq
                 )[1]);
    lik = cf[1, cfcol[ri, r]] * w
          * chronodist_root_msg(
            dates[r], g, kids, below, pair, pdelay, dates, cfcol, ri, cf, pmf,
            cdf, conv, cconv, D, tobs
          );
  }
  real free;
  // The tables sum over every day the root can reach, so a window that
  // starts after the first of them, or ends before the latest record, is
  // summed day by day. A curve's weights
  // depend on the calendar day, so a curve is always summed day by day.
  if (root_prior != 2 && n_kids <= 2 && wstart <= reach_lo
      && tc >= root[ri, 2]) {
    real m1 = 0;
    real m2 = 0;
    if (n_kids > 0) {
      m1 = chronodist_m_pin(
        kids[g, 1], g, below, pdelay, dates, cfcol, ri, cf, pmf, cdf, D, tobs
      );
    }
    if (n_kids > 1) {
      m2 = chronodist_m_pin(
        kids[g, 2], g, below, pdelay, dates, cfcol, ri, cf, pmf, cdf, D, tobs
      );
    }
    free = chronodist_free_table(
      g, n_kids, kids, below, cfcol, basis, term_offset, ri, cf, m1, m2,
      near, wstart, tc, tref + win - 1, rho, root_prior, lnorm, tab, lagid,
      tailid, K,
      P, D
    );
  } else {
    free = chronodist_free_window(
      g, kids, below, pair, pdelay, dates, cfcol, ri, cf, pmf, cdf, conv,
      cconv, wstart, tc, min_obs, root[ri, 2], tobs,
      depth[g] * (D - 1), near, tref, win, rho, root_prior, lnorm, lq, wq,
      cw,
      kfree, D
    );
  }
  // Floored as the grid floors its messages.
  return log(
    lik + cf[2, cfcol[ri, r]] * free + tail + chronodist_floor()
  );
}

/**
  * Whether every delay of a closed-form basis function is used
  *
  * @param b Basis function, numbered as in chronodist_is_pmf(), or 0 for a
  *   constant.
  * @param used Whether each delay is used.
  * @param pairs The two delays of each pair.
  * @return 1 if every delay the basis function is built from is used.
  * @ingroup chronodist
  */
int chronodist_basis_used(int b, array[] int used, array[,] int pairs) {
  int K = size(used);
  int P = size(pairs);
  if (b == 0) {
    return 1;
  }
  if (b <= 2 * K) {
    return used[b <= K ? b : b - K];
  }
  int p = b <= 2 * K + P ? b - 2 * K : b - 2 * K - P;
  return used[pairs[p, 1]] && used[pairs[p, 2]];
}

/**
  * Delays used by a set of pathways
  *
  * @param gused Whether each pathway is used.
  * @param active,pdelay Pathway tree structure.
  * @param K Number of delays.
  * @return 1 for each delay into an event of a used pathway, 0 otherwise.
  * @ingroup chronodist
  */
array[] int chronodist_paths_delays(array[] int gused, array[,] int active,
                                    array[,] int pdelay, int K) {
  array[K] int out = rep_array(0, K);
  for (h in 1:size(gused)) {
    if (gused[h]) {
      for (e in 1:size(active[h])) {
        if (active[h, e] && pdelay[h, e] > 0) {
          out[pdelay[h, e]] = 1;
        }
      }
    }
  }
  return out;
}

/**
  * Last step at which a closed-form basis function changed
  *
  * @param b Basis function, numbered as in chronodist_is_pmf(), or 0 for a
  *   constant.
  * @param kstep Step at which each delay's pmf was last built.
  * @param pairs The two delays of each pair.
  * @return The latest step of the delays it is built from, 0 for a
  *   constant.
  * @ingroup chronodist
  */
int chronodist_basis_step(int b, array[] int kstep, array[,] int pairs) {
  int K = size(kstep);
  int P = size(pairs);
  if (b == 0) {
    return 0;
  }
  if (b <= 2 * K) {
    return kstep[b <= K ? b : b - K];
  }
  int p = b <= 2 * K + P ? b - 2 * K : b - 2 * K - P;
  return max(kstep[pairs[p, 1]], kstep[pairs[p, 2]]);
}

/**
  * Closed-form tables to build again
  *
  * A table is built again when every delay it uses is used by the stratum
  * and one of them changed since the table was last built.
  *
  * @param lags,tails Basis function pairs of the lag and tail tables.
  * @param used Whether each delay is used by the stratum.
  * @param pairs The two delays of each pair.
  * @param kstep Step at which each delay's pmf was last built.
  * @param tstep Step at which each table was last built.
  * @return 1 for each table to build again, lag tables first.
  * @ingroup chronodist
  */
array[] int chronodist_tables_todo(array[,] int lags, array[,] int tails,
                                   array[] int used, array[,] int pairs,
                                   array[] int kstep, array[] int tstep) {
  int NL = size(lags);
  int NR = size(tails);
  array[NL + NR] int out;
  for (l in 1:(NL + NR)) {
    array[2] int b = l <= NL ? lags[l] : tails[l - NL];
    out[l] = chronodist_basis_used(b[1], used, pairs)
             && chronodist_basis_used(b[2], used, pairs)
             && tstep[l] < max(
               chronodist_basis_step(b[1], kstep, pairs),
               chronodist_basis_step(b[2], kstep, pairs)
             );
  }
  return out;
}

/**
  * Closed-form tables for one stratum
  *
  * @param tab The tables as last built.
  * @param todo Which lag and tail tables to build again (see
  *   chronodist_tables_todo()). The others are kept.
  * @param pmf,cdf Delay pmfs and CDFs.
  * @param conv,cconv Pmfs and CDFs of pairs of delays in sequence.
  * @param lags Basis function pairs to build lag tables for.
  * @param tails Basis function pairs (second 0 for one) to build tail
  *   tables for.
  * @param rho Growth rate of the root prior, 0 for a flat prior.
  * @param D Maximum delay.
  * @param used Whether each delay is used by the stratum.
  * @param pairs The two delays of each pair.
  * @return The lag tables, then the tail tables, each padded to 4 D - 3
  *   days, then a vector whose first entries are the growth-weighted mass
  *   of each pmf basis function (0 for CDFs).
  * @ingroup chronodist
  */
array[] vector chronodist_tables(array[] vector tab, array[] int todo,
                                 array[] vector pmf, array[] vector cdf,
                                 array[] vector conv, array[] vector cconv,
                                 array[,] int lags, array[,] int tails,
                                 real rho, int D, array[] int used,
                                 array[,] int pairs) {
  int K = size(pmf);
  int P = size(conv);
  int NL = size(lags);
  int NR = size(tails);
  int n_out = max(4 * D - 3, 2 * K + 2 * P);
  array[NL + NR + 1] vector[n_out] out = tab;
  for (l in 1:NL) {
    if (!todo[l]) {
      continue;
    }
    out[l] = chronodist_lag_table(
      chronodist_basis(lags[l, 1], pmf, cdf, conv, cconv),
      chronodist_basis(lags[l, 2], pmf, cdf, conv, cconv),
      !chronodist_is_pmf(lags[l, 2], K, P), rho, n_out
    );
  }
  for (q in 1:NR) {
    if (!todo[NL + q]) {
      continue;
    }
    vector[chronodist_basis_len(tails[q, 1], K, D)] g1 = chronodist_basis(
      tails[q, 1], pmf, cdf, conv, cconv
    );
    if (tails[q, 2] > 0) {
      out[NL + q] = chronodist_tail_table(
        g1, chronodist_basis(tails[q, 2], pmf, cdf, conv, cconv), 1, rho,
        n_out
      );
    } else {
      out[NL + q] = chronodist_tail_table(g1, g1, 0, rho, n_out);
    }
  }
  out[NL + NR + 1] = rep_vector(0, n_out);
  for (b in 1:(2 * K + 2 * P)) {
    if (chronodist_is_pmf(b, K, P) && chronodist_basis_used(b, used, pairs)) {
      vector[chronodist_basis_len(b, K, D)] f = chronodist_basis(
        b, pmf, cdf, conv, cconv
      );
      int n = num_elements(f);
      out[NL + NR + 1, b] = dot_product(
        f, exp(-rho * linspaced_vector(n, 0, n - 1))
      );
    }
  }
  return out;
}

/**
  * Daily pmf and CDF of two delays in sequence
  *
  * @param p1,p2 Delay pmfs over 0 to D - 1 days.
  * @return Two vectors over 0 to 2 D - 2 days: the pmf of the sum and its
  *   cumulative sum.
  * @ingroup chronodist
  */
array[] vector chronodist_pair_pmf(vector p1, vector p2) {
  int D = num_elements(p1);
  array[2] vector[2 * D - 1] out;
  out[1] = chronodist_convolve_fwd(p1, p2, 2 * D - 1);
  out[2] = cumulative_sum(out[1]);
  return out;
}
