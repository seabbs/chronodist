/**
  * Daily pmf of one delay on one row
  *
  * This file is read into R by .cd_stan_lpmf(), which fills in its
  * placeholders for the model's delays, events and root prior, as epidist
  * does for its model chunks. Here they give one case per delay, calling
  * chronodist_delay_pmf() with the delay's primarycensored parameters. The
  * distributional parameters, one vector over rows each, are passed as
  * brms passes them, so they are not copied.
  *
  * @param k Delay.
  * @param i Row.
  * @param D Maximum delay.
  * @param primary_params Parameters of the primary distribution that are
  *   not distributional parameters.
  * @return The pmf over 0 to D - 1 days.
  * @ingroup chronodist
  */
vector chronodist_delay_pmf_k(int k, int i, cd_dpars_decl, data int D,
                              array[] real primary_params) {
cd_delay_pmf_cases
}

/**
  * One distributional parameter on one row
  *
  * Filled in by .cd_stan_lpmf() with one case per distributional parameter,
  * in the order brms passes them.
  *
  * @param j Distributional parameter.
  * @param i Row.
  * @return Its value on the row.
  * @ingroup chronodist
  */
real chronodist_dpar(int j, int i, cd_dpars_decl) {
cd_dpar_cases
}

/**
  * Log-likelihood of a slice of rows
  *
  * The body of chronodist_lpmf(). Rows are sorted by stratum, and every
  * parameter is shared within a stratum, so each delay pmf, pair of delays,
  * table and normaliser is built once per stratum, and again only when it
  * changes. Pathways the closed form covers use chronodist_closed_ll() and
  * the others chronodist_ll().
  *
  * The distributional parameters, one vector over rows each, come first,
  * as brms passes them. They are read with chronodist_dpar() and
  * chronodist_delay_pmf_k() rather than packed into one array, which would
  * copy every one of them on each call.
  *
  * @param dates Recorded date of each event by row, relative to the row's
  *   earliest.
  * @param g,tobs,tref,win Pathway, observation time, and first day and
  *   number of days of the root window, by row.
  * @param stratum,w Stratum and number of individuals of each row.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param srange,spaths,spmf First and last row, pathways used and pmf of
  *   each delay, by stratum.
  * @param D Maximum delay.
  * @param NF Number of pathway and recorded pattern combinations.
  * @param entry Entry event, 0 for the root.
  * @param pairs,pair,closed Pairs of delays in sequence, the pair of each
  *   event with a leaf below it, and whether the closed form covers each
  *   pathway.
  * @param lags,tails,lagid,tailid Closed-form tables and their indices.
  * @param cfcol,root,basis,term_offset,far,late Row indices built in R.
  * @param kids,below Children of the root and the leaf below each.
  * @param start First row of the slice.
  * @param primary_params As in chronodist_delay_pmf_k().
  * @param lq Log root curve over the root window, or a vector of one 0.
  * @param root_prior The root prior, as in the group description.
  * @param perror_dp,pmiss_dp,pgrowth_dp Index of `perror`, of each event's
  *   `pmiss` and of `pgrowth` among the distributional parameters, 0
  *   without growth.
  * @return The log-likelihood of the slice.
  * @ingroup chronodist
  */
real chronodist_lpmf_impl(cd_dpars_decl, array[,] int dates,
                          array[] int g, array[] int tobs,
                          array[] int tref, array[] int win,
                          array[] int stratum, data array[] real w,
                          array[,] int active, array[,] int parent,
                          array[,] int pdelay, array[,] int order,
                          array[] int depth, data array[,] int srange,
                          data array[,] int spaths, data array[,] int spmf,
                          data int D, data int NF, data int entry,
                          data array[,] int pairs, data array[,] int pair,
                          data array[] int closed, data array[,] int lags,
                          data array[,] int tails, data array[,] int lagid,
                          data array[,] int tailid, data array[,] int cfcol,
                          data array[,] int root, data array[,,] int basis,
                          data array[,,] int term_offset,
                          data array[] int far, data array[] int late,
                          data array[,] int kids, data array[,] int below,
                          int start, array[] real primary_params, vector lq,
                          data int root_prior, data int perror_dp,
                          data array[] int pmiss_dp, data int pgrowth_dp) {
  int N = size(g);
  int last = start + N - 1;
  int G = size(depth);
  int E = dims(active)[2];
  int K = dims(spmf)[2];
  int P = size(pairs);
  int NT = size(lags) + size(tails) + 1;
  // Delays a slice never uses stay at zero.
  array[K] vector[D] pmf = rep_array(rep_vector(0, D), K);
  array[K] vector[D] cdf = pmf;
  array[P] vector[2 * D - 1] conv = rep_array(rep_vector(0, 2 * D - 1), P);
  array[P] vector[2 * D - 1] cconv = conv;
  array[NT] vector[max(4 * D - 3, 2 * K + 2 * P)] tab;
  // The pmf each delay holds, and the step at which each delay, pair and
  // table was last built, so each is built again only when it changes.
  array[K] int held = rep_array(0, K);
  array[K] int kstep = rep_array(0, K);
  array[P] int pstep = rep_array(0, P);
  array[NT - 1] int tstep = rep_array(0, NT - 1);
  int step = 0;
  array[G] real lnorm;
  array[E] int di;
  vector[E] pm;
  matrix[3, 3 * E] cf;
  real rho;
  real lwin;
  real tgt = 0;
  // The likelihood of roots after every recorded date, by pathway and
  // recorded pattern and by the number of days before the observation
  // time, and the step it was built at.
  array[NF] vector[max(depth) * (D - 1)] ftail;
  array[NF] int fstep = rep_array(0, NF);
  // The terms of each child's message that pin no recorded date, by
  // pathway and recorded pattern, which near rows look up and the
  // likelihood of roots after every recorded date is built from.
  array[NF, E] vector[2 * D - 2] kfree;
  array[NF] int kfstep = rep_array(0, NF);
  array[0] vector[2 * D - 2] none;
  // The root curve's weights and their running sums, for the closed form.
  vector[num_elements(lq)] wq = exp(lq);
  vector[num_elements(lq) + 1] cw = append_row(0, cumulative_sum(wq));
  // Rows are sorted by stratum, so each stratum's rows in this slice are a
  // block, and the slice holds only strata from its first row's to its
  // largest.
  for (s in stratum[1]:max(stratum)) {
    // Ternaries rather than max() and min(), which do not compile for the
    // slice bounds `reduce_sum` passes.
    int r = (srange[s, 1] > start ? srange[s, 1] : start) - start + 1;
    int r_hi = (srange[s, 2] < last ? srange[s, 2] : last) - start + 1;
    if (r > r_hi) {
      continue;
    }
    step += 1;
    array[G] int gused = spaths[s];
    array[K] int used = chronodist_paths_delays(gused, active, pdelay, K);
    // Every parameter is shared within a stratum, so so is everything built
    // from them.
    for (e in 1:E) {
      pm[e] = chronodist_dpar(pmiss_dp[e], r, cd_dpars_pack);
    }
    if (root_prior == 1) {
      rho = chronodist_dpar(pgrowth_dp, r, cd_dpars_pack);
      lwin = chronodist_root_lnorm(rho, win[r]);
    } else {
      rho = 0;
      lwin = log(win[r]);
    }
    // A wrong date is uniform over the row's root window.
    cf = chronodist_cf_kinds(
      chronodist_dpar(perror_dp, r, cd_dpars_pack), pm, win[r], entry
    );
    profile("cd_pmf") {
      for (k in 1:K) {
        if (used[k] && spmf[s, k] != held[k]) {
          pmf[k] = chronodist_delay_pmf_k(
            k, r, cd_dpars_pack, D, primary_params
          );
          cdf[k] = cumulative_sum(pmf[k]);
          held[k] = spmf[s, k];
          kstep[k] = step;
        }
      }
    }
    profile("cd_pairs") {
      for (p in 1:P) {
        int k1 = pairs[p, 1];
        int k2 = pairs[p, 2];
        if (used[k1] && used[k2]
            && pstep[p] < max(kstep[k1], kstep[k2])) {
          array[2] vector[2 * D - 1] pc = chronodist_pair_pmf(
            pmf[k1], pmf[k2]
          );
          conv[p] = pc[1];
          cconv[p] = pc[2];
          pstep[p] = step;
        }
      }
    }
    // A root curve sums over the root's days without the tables.
    if (root_prior != 2) {
      profile("cd_tables") {
        array[NT - 1] int todo = chronodist_tables_todo(
          lags, tails, used, pairs, kstep, tstep
        );
        tab = chronodist_tables(
          tab, todo, pmf, cdf, conv, cconv, lags, tails, rho, D, used, pairs
        );
        for (l in 1:(NT - 1)) {
          if (todo[l]) {
            tstep[l] = step;
          }
        }
      }
    }
    lnorm = rep_array(0, G);
    profile("cd_lnorm") {
      for (h in 1:G) {
        if (!gused[h]) {
          continue;
        }
        if (tobs[r] >= chronodist_inf_time()) {
          lnorm[h] = chronodist_inf_lnorm(pm, active[h]);
        } else {
          lnorm[h] = chronodist_cond_lnorm(
            pmf, parent[h], pdelay[h], order[h], entry, depth[h], win[r],
            rho, root_prior, lq, pm, D
          );
        }
      }
    }
    profile("cd_rows") {
      for (i in r:r_hi) {
        // Rows that hold no individuals, such as the days of the root
        // window a smooth curve is built on, add nothing.
        if (w[i] == 0) {
          continue;
        }
        // Filled element by element: whole-array assignments allocate and
        // check sizes once per row.
        for (e in 1:E) {
          di[e] = dates[e, i];
        }
        real lp;
        int ri = start + i - 1;
        if (closed[g[i]]) {
          // A far row sums its early roots with no observation time. A near
          // row sums its roots up to its latest record. Both look up the
          // later roots, which make every record wrong.
          int fk = far[ri];
          int lk = late[ri];
          int t_ev = fk > 0 ? chronodist_inf_time() : tobs[i];
          int tcut = tobs[i];
          if (fk > 0) {
            tcut -= depth[g[i]] * (D - 1);
          } else if (lk > 0) {
            tcut = root[ri, 2];
          }
          int nk = 0;
          while (nk < E && kids[g[i], nk + 1] > 0) {
            nk += 1;
          }
          if (lk > 0 && kfstep[lk] != step) {
            for (j in 1:nk) {
              int e = kids[g[i], j];
              kfree[lk, j] = chronodist_kid_free(
                e, below[g[i], e], g[i], pair, pdelay, cfcol, ri, cf, cdf,
                cconv, D
              );
            }
            kfstep[lk] = step;
          }
          real tail = 0;
          if (lk > 0 && tobs[i] > tcut) {
            if (fstep[lk] != step) {
              int reach = depth[g[i]] * (D - 1);
              ftail[lk][1:reach] = chronodist_late_tail_closed(
                kfree[lk, 1:nk], cf[2, cfcol[ri, order[g[i], 1]]],
                depth[g[i]], win[i], rho, root_prior, lq, D
              );
              fstep[lk] = step;
            }
            tail = ftail[lk][tobs[i] - tcut];
          }
          int cached = fk == 0 && lk > 0;
          lp = chronodist_closed_ll(
            di, g[i], t_ev, tcut, tref[i], win[i], cfcol, root, basis,
            term_offset, ri, cf, pmf, cdf, conv, cconv, tab, rho, root_prior,
            lwin, lq, wq, cw, fk == 0, order, depth, kids, below, pair,
            pdelay, lagid, tailid, tail, cached ? kfree[lk] : none, D
          );
        } else {
          lp = chronodist_ll(
            di, g[i], tobs[i], tref[i], win[i], pmf, cdf,
            chronodist_dpar(perror_dp, i, cd_dpars_pack), pm, rho,
            root_prior, lq, active, parent, pdelay, order, depth, D, entry
          );
        }
        tgt += w[i] * (lp - lnorm[g[i]]);
      }
    }
  }
  return tgt;
}

/**
  * Log-likelihood of a slice of rows, as brms calls it
  *
  * Packs the recorded dates brms passes, one argument per event, and calls
  * chronodist_lpmf_impl().
  *
  * @param y Number of recorded dates of each row.
  * @return The log-likelihood of the slice.
  * @ingroup chronodist
  */
real chronodist_lpmf(array[] int y, cd_dpars_decl,
                     array[] int g, array[] int tobs, array[] int tref,
                     array[] int win, cd_dates_decl,
                     array[] int stratum, data array[] real w,
                     array[,] int active, array[,] int parent,
                     array[,] int pdelay, array[,] int order,
                     array[] int depth, data array[,] int srange,
                     data array[,] int spaths, data array[,] int spmf,
                     data int D, data int NF, data int entry,
                     data array[,] int pairs, data array[,] int pair,
                     data array[] int closed, data array[,] int lags,
                     data array[,] int tails, data array[,] int lagid,
                     data array[,] int tailid, data array[,] int cfcol,
                     data array[,] int root, data array[,,] int basis,
                     data array[,,] int term_offset, data array[] int far,
                     data array[] int late, data array[,] int kids,
                     data array[,] int below, int start,
                     array[] real primary_paramscd_lq_decl) {
  return chronodist_lpmf_impl(
    cd_dpars_pack, {cd_dates_pack}, g, tobs, tref, win, stratum, w,
    active, parent, pdelay, order, depth, srange, spaths, spmf, D, NF,
    entry, pairs, pair, closed, lags, tails, lagid, tailid, cfcol, root,
    basis, term_offset, far, late, kids, below, start, primary_params,
    cd_lq_pass, cd_root_prior_id, cd_perror_dp, {cd_pmiss_dp},
    cd_pgrowth_dp
  );
}
