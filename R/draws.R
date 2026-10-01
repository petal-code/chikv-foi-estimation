# Posterior draws of the model parameters, and correct draw-level aggregation.
#
# The fits save the parameter draws themselves rather than derived quantities,
# because every quantity the analysis reports is a deterministic function of
# lambda, rho, rho_hosp and rho_death. Anything summed over age groups,
# municipalities, states or regions must be summed inside each draw before
# quantiles are taken: a sum of quantiles is not the quantile of a sum.
#
# Draws are stored per municipality as a plain numeric matrix, n_draws rows by
# (T lambda + T rho + rho_hosp + rho_death) columns, with the Stan variable
# names as column names. No posterior/cmdstanr class survives the save, so
# downstream scripts need neither package to read them.

DRAW_PARAMS <- c("lambda", "rho", "rho_hosp", "rho_death")

# Called inside the fit helpers, on a worker.
extract_param_draws <- function(fit) {
  m <- fit$draws(DRAW_PARAMS, format = "matrix")
  matrix(as.numeric(m), nrow = nrow(m),
         dimnames = list(NULL, colnames(m)))
}

# Split a fitted results list into summaries and draws, so that the summary
# file stays the size every existing script expects.
split_draws <- function(results_list) {
  draws <- lapply(results_list, function(res) res$draws)
  summaries <- lapply(results_list, function(res) { res$draws <- NULL; res })
  draws <- draws[!vapply(draws, is.null, logical(1))]
  list(summaries = summaries, draws = draws)
}

draws_counts <- function(draws_list) vapply(draws_list, nrow, integer(1))

# Municipalities do not all end with the same number of draws: across several
# thousand independent fits some lose a chain, and cmdstanr returns the chains
# that finished. Report the spread rather than assuming it away.
draws_count_summary <- function(draws_list) {
  tab <- table(draws_counts(draws_list))
  paste(sprintf("%s draws x %d municipalities", names(tab), as.integer(tab)),
        collapse = ", ")
}

draws_n <- function(draws_list) {
  n <- unique(draws_counts(draws_list))
  if (length(n) != 1)
    stop("municipalities have differing draw counts (",
         draws_count_summary(draws_list),
         "). Call harmonise_draws() before aggregating.")
  n
}

# Resample every municipality to a common number of draws. The municipalities
# are fitted independently, so their posteriors are independent and any pairing
# of one municipality's draw with another's is a valid sample from the joint
# posterior; drawing row indices independently per municipality is therefore
# exactly right, not an approximation. Municipalities short of the target are
# resampled with replacement, which is a bootstrap from their own posterior and
# adds Monte Carlo noise without biasing the result.
harmonise_draws <- function(draws_list, n_target = NULL, seed = 42) {
  n <- draws_counts(draws_list)
  if (is.null(n_target)) n_target <- max(n)
  if (length(unique(n)) == 1 && n[1] == n_target) return(draws_list)
  set.seed(seed)
  lapply(draws_list, function(m) {
    if (nrow(m) == n_target) return(m)
    idx <- sample.int(nrow(m), n_target, replace = nrow(m) < n_target)
    m[idx, , drop = FALSE]
  })
}

# ── Derived quantities, one column per municipality ─────────────────

param_cols <- function(m, param) {
  grep(paste0("^", param, "(\\[|$)"), colnames(m), value = TRUE)
}

# Cumulative force of infection over the whole study period.
cum_foi_draws <- function(draws_list, muni_codes = names(draws_list)) {
  n <- draws_n(draws_list)
  out <- vapply(muni_codes, function(mc) {
    m <- draws_list[[mc]]
    rowSums(m[, param_cols(m, "lambda"), drop = FALSE])
  }, numeric(n))
  colnames(out) <- muni_codes
  out
}

# Mean annual force of infection.
mean_foi_draws <- function(draws_list, muni_codes = names(draws_list)) {
  n <- draws_n(draws_list)
  out <- vapply(muni_codes, function(mc) {
    m <- draws_list[[mc]]
    rowMeans(m[, param_cols(m, "lambda"), drop = FALSE])
  }, numeric(n))
  colnames(out) <- muni_codes
  out
}

# Mean case underreporting factor over years.
mean_rho_draws <- function(draws_list, muni_codes = names(draws_list)) {
  n <- draws_n(draws_list)
  out <- vapply(muni_codes, function(mc) {
    m <- draws_list[[mc]]
    rowMeans(m[, param_cols(m, "rho"), drop = FALSE])
  }, numeric(n))
  colnames(out) <- muni_codes
  out
}

sero_draws <- function(cum_foi) 1 - exp(-cum_foi)

# pop must be aligned to colnames(cum_foi).
susceptible_draws <- function(cum_foi, pop) {
  stopifnot(length(pop) == ncol(cum_foi))
  sweep(exp(-cum_foi), 2, pop, "*")
}

# ── Aggregation ─────────────────────────────────────────────────────

# Sum columns within each group, inside every draw. `offset` adds a fixed
# per-group constant — used for municipalities that were never fitted, whose
# susceptible population is their whole population with no uncertainty.
aggregate_draws <- function(mat, group, offset = NULL) {
  stopifnot(ncol(mat) == length(group))
  g   <- factor(group)
  out <- vapply(levels(g),
                function(lv) rowSums(mat[, g == lv, drop = FALSE]),
                numeric(nrow(mat)))
  out <- matrix(out, nrow = nrow(mat), dimnames = list(NULL, levels(g)))
  if (!is.null(offset)) {
    missing_lv <- setdiff(names(offset), colnames(out))
    if (length(missing_lv)) {
      pad <- matrix(0, nrow(out), length(missing_lv),
                    dimnames = list(NULL, missing_lv))
      out <- cbind(out, pad)
    }
    # a group with no offset entry contributes nothing, not NA
    off <- offset[colnames(out)]
    off[is.na(off)] <- 0
    out <- sweep(out, 2, off, "+")
  }
  out
}

total_draws <- function(mat, offset = 0) rowSums(mat) + offset

# ── Summarising ─────────────────────────────────────────────────────

summarise_draw_vector <- function(x) {
  tibble::tibble(
    mean   = mean(x),
    median = stats::median(x),
    q2.5   = unname(stats::quantile(x, 0.025)),
    q5     = unname(stats::quantile(x, 0.05)),
    q95    = unname(stats::quantile(x, 0.95)),
    q97.5  = unname(stats::quantile(x, 0.975))
  )
}

summarise_draw_matrix <- function(mat, name = "group") {
  res <- lapply(colnames(mat), function(cn) summarise_draw_vector(mat[, cn]))
  out <- dplyr::bind_rows(res)
  out[[name]] <- colnames(mat)
  dplyr::relocate(out, dplyr::all_of(name))
}

# Posterior probability that each column exceeds a threshold. This is what a
# categorical map should use instead of thresholding a point estimate.
prob_exceeds <- function(mat, threshold) colMeans(mat > threshold)

# ── Per-municipality export summaries ───────────────────────────────

# Point estimates and bounds for one municipality, taken from its draws.
#
# The obvious shortcut — transforming the summarised force of infection with
# `1 - exp(-sum(mean))` and `1 - exp(-sum(q5))` — is wrong twice over. The
# point estimate is a transform of a mean rather than a mean of a transform,
# and exp() is convex, so summing those across municipalities lands below the
# national total that 41_aggregate_susceptible.R computes from the draws. The
# bounds sum yearly quantiles, which is not the quantile of the yearly sum.
# Both are fixed by summarising inside the draws, and the susceptible column
# then adds up to the national mean exactly, because expectation is linear.
#
# Two interval widths, because the outputs disagree on which they need. The
# municipality strips and maps use 90%, and the _lo/_hi columns keep that name
# and that width so existing code against the export is unaffected. State,
# regional and national totals are reported at 95%, so _lo95/_hi95 carry the
# width that reproduces them when summed within a group.
municipality_summary_draws <- function(draws_list, pop) {
  stopifnot(length(pop) == length(draws_list))
  cum_foi <- cum_foi_draws(draws_list)
  sero    <- sero_draws(cum_foi)
  susc    <- susceptible_draws(cum_foi, pop)
  q <- function(m, p) apply(m, 2, quantile, probs = p, names = FALSE)
  tibble::tibble(
    co_municipio                = as.integer(colnames(cum_foi)),
    seroprevalence_final        = colMeans(sero),
    seroprevalence_final_lo     = q(sero, 0.05),
    seroprevalence_final_hi     = q(sero, 0.95),
    seroprevalence_final_lo95   = q(sero, 0.025),
    seroprevalence_final_hi95   = q(sero, 0.975),
    susceptible_population      = colMeans(susc),
    susceptible_population_lo   = q(susc, 0.05),
    susceptible_population_hi   = q(susc, 0.95),
    susceptible_population_lo95 = q(susc, 0.025),
    susceptible_population_hi95 = q(susc, 0.975)
  )
}

# ── Per-municipality summaries for the figures ──────────────────────

# The figures need the same draw-level treatment as the exports. Rebuilding a
# running total from summarised lambda fails twice: 1 - exp(-sum(mean)) is a
# transform of a mean, and a sum of yearly quantiles is not the quantile of
# the yearly sum, which inflates the interval with every year added.

# Every interval the paper reports is 95%, so the figure summaries here and
# the fit summaries in scripts/10_fit_anchor.R use the same two probabilities.
FIG_PROBS <- c(0.025, 0.975)

# Seroprevalence in every year, cumulated inside each draw.
sero_by_year_draws <- function(draws_list, years,
                               muni_codes = names(draws_list)) {
  dplyr::bind_rows(lapply(muni_codes, function(mc) {
    m   <- draws_list[[mc]]
    lam <- m[, param_cols(m, "lambda"), drop = FALSE]
    stopifnot(ncol(lam) == length(years))
    sero <- 1 - exp(-t(apply(lam, 1, cumsum)))
    tibble::tibble(
      co_municipio  = as.integer(mc),
      year          = years,
      seroprev_mean = colMeans(sero),
      seroprev_lo   = apply(sero, 2, stats::quantile, probs = FIG_PROBS[1], names = FALSE),
      seroprev_hi   = apply(sero, 2, stats::quantile, probs = FIG_PROBS[2], names = FALSE)
    )
  }))
}

# cmdstanr's default summary carries q5 and q95 only. This adds the pair the
# figures need while keeping the default columns, so nothing downstream of a
# fit object has to change.
summarise_fit <- function(fit, var)
  fit$summary(var, "mean", "median", "sd", "mad",
              ~ posterior::quantile2(.x, probs = c(0.025, 0.05, 0.95, 0.975)),
              "rhat", "ess_bulk", "ess_tail")

# Posterior predictive counts summed over age groups, summarised by year.
# The sum has to happen inside each draw: adding the age-specific quantiles
# gives neither the quantile nor a bound of the total.
agg_pred_summary <- function(fit, varname, n_age, n_time, years) {
  arr <- fit$draws(varname, format = "array")
  n   <- dim(arr)[1] * dim(arr)[2]
  d3  <- array(matrix(as.numeric(arr), nrow = n), dim = c(n, n_age, n_time))
  by_t <- apply(d3, c(1, 3), sum)
  q <- function(p) apply(by_t, 2, stats::quantile, probs = p, names = FALSE)
  tibble::tibble(
    year         = years,
    pred_mean    = apply(by_t, 2, mean),
    pred_median  = q(0.5),
    pred_q5      = q(0.05),
    pred_q95     = q(0.95),
    `pred_q2.5`  = q(0.025),
    `pred_q97.5` = q(0.975)
  )
}

# Point estimate and bounds of a per-draw vector, named for a figure column.
summarise_for_figure <- function(x, prefix) {
  q <- unname(stats::quantile(x, FIG_PROBS))
  out <- tibble::tibble(mean(x), q[1], q[2])
  names(out) <- c(prefix, paste0(prefix, c("_lo", "_hi")))
  out
}

# Seroprevalence at the end of the study period. Summarised one municipality
# at a time, so municipalities that lost a chain need no resampling: every
# quantile here is within a single municipality.
sero_final_summary <- function(draws_list, muni_codes = names(draws_list)) {
  dplyr::bind_rows(lapply(muni_codes, function(mc) {
    m    <- draws_list[[mc]]
    sero <- 1 - exp(-rowSums(m[, param_cols(m, "lambda"), drop = FALSE]))
    dplyr::bind_cols(tibble::tibble(co_municipio = as.integer(mc)),
                     summarise_for_figure(sero, "sero_final"))
  }))
}

# Force of infection averaged over years.
mean_foi_summary <- function(draws_list, muni_codes = names(draws_list)) {
  dplyr::bind_rows(lapply(muni_codes, function(mc) {
    m   <- draws_list[[mc]]
    foi <- rowMeans(m[, param_cols(m, "lambda"), drop = FALSE])
    dplyr::bind_cols(tibble::tibble(co_municipio = as.integer(mc)),
                     summarise_for_figure(foi, "foi"))
  }))
}

# Underreporting factors: the case factor averaged over years, and the two
# time-invariant severe-outcome factors.
uf_summary <- function(draws_list, muni_codes = names(draws_list)) {
  dplyr::bind_rows(lapply(muni_codes, function(mc) {
    m <- draws_list[[mc]]
    dplyr::bind_cols(
      tibble::tibble(co_municipio = as.integer(mc)),
      summarise_for_figure(rowMeans(m[, param_cols(m, "rho"), drop = FALSE]), "case"),
      summarise_for_figure(as.vector(m[, param_cols(m, "rho_hosp")]),  "hosp"),
      summarise_for_figure(as.vector(m[, param_cols(m, "rho_death")]), "death"))
  }))
}

# Ratios of underreporting factor between outcomes, paired within a draw.
uf_ratio_summary <- function(draws_list, muni_codes = names(draws_list)) {
  dplyr::bind_rows(lapply(muni_codes, function(mc) {
    m     <- draws_list[[mc]]
    case  <- rowMeans(m[, param_cols(m, "rho"), drop = FALSE])
    hosp  <- as.vector(m[, param_cols(m, "rho_hosp")])
    death <- as.vector(m[, param_cols(m, "rho_death")])
    dplyr::bind_cols(
      tibble::tibble(co_municipio = as.integer(mc)),
      summarise_for_figure(case / hosp,  "ratio_case_hosp"),
      summarise_for_figure(case / death, "ratio_case_death"),
      summarise_for_figure(hosp / death, "ratio_hosp_death"))
  }))
}

# Fraction of infections reported as confirmed cases over the whole period.
#
# The national model has no floor on the susceptible pool, so the age groups
# share one depletion factor and the total infections in year t collapse to
# N * lambda[t] * exp(-sum of lambda before t). That is recomputed here rather
# than read from the fitted summaries, which carry only the default quantiles.
# pop_total must be aligned to muni_codes.
reported_fraction_summary <- function(draws_list, pop_total, obs_cases,
                                      muni_codes = names(draws_list)) {
  stopifnot(length(pop_total) == length(muni_codes),
            length(obs_cases) == length(muni_codes))
  dplyr::bind_rows(lapply(seq_along(muni_codes), function(i) {
    m   <- draws_list[[muni_codes[i]]]
    lam <- m[, param_cols(m, "lambda"), drop = FALSE]
    before <- cbind(0, t(apply(lam, 1, cumsum))[, -ncol(lam), drop = FALSE])
    total_true <- pop_total[i] * rowSums(lam * exp(-before))
    dplyr::bind_cols(
      tibble::tibble(co_municipio = as.integer(muni_codes[i])),
      summarise_for_figure(obs_cases[i] / total_true, "rep_frac"))
  }))
}

# ── Calibration: the posterior predictive averaged over years ────────

# The per-year summaries a fit carries are quantiles of one year at a time, and
# the average of those quantiles is not a quantile of the average. The draws of
# cases_pred are not retained, but they are not needed: in national.stan the
# predictive mean is a deterministic function of lambda and rho.
#
#   S[a,t]        = N_init[a] * exp(-sum_{s<t} lambda[s])
#   mu_cases[a,t] = rho[t] * q[a] * lambda[t] * S[a,t]
#
# and the sum of independent Poisson draws is Poisson in the summed mean, so
# the age dimension collapses before the predictive is drawn.
#
# national.stan carries no floor on S, unlike anchor.stan, so every age group
# shares one depletion factor and the whole age sum collapses to a scalar.

# Profile-weighted susceptible population by year, one row per draw.
depleted_weight <- function(dep, n_init, profile) {
  dep * sum(profile * n_init)
}

# exp(-cumulative lambda before each year); the first year is undepleted.
depletion_draws <- function(lam) {
  cum <- t(apply(lam, 1, cumsum))
  cbind(rep(1, nrow(lam)), exp(-cum[, -ncol(lam), drop = FALSE]))
}

# Observed-versus-predicted incidence for one municipality, with the interval
# taken on the across-year average rather than averaged across the per-year
# intervals. Returns the three outcomes together with the deviation of the
# reconstructed per-year mean from the mean the fit recorded, which is Monte
# Carlo noise when the reconstruction is right and a systematic offset when it
# is not.
calibration_draws <- function(res, m, n_init, am, years, hosp_from = 2017) {
  lam <- m[, param_cols(m, "lambda"), drop = FALSE]
  # the years must stand in index order, or lambda, rho and the depletion
  # factor are paired across different years
  stopifnot(identical(colnames(lam), paste0("lambda[", seq_along(years), "]")))
  dep <- depletion_draws(lam)

  rho <- m[, param_cols(m, "rho"), drop = FALSE]
  stopifnot(identical(colnames(rho), paste0("rho[", seq_along(years), "]")))
  rho_hosp  <- as.vector(m[, param_cols(m, "rho_hosp"),  drop = FALSE])
  rho_death <- as.vector(m[, param_cols(m, "rho_death"), drop = FALSE])

  per100k <- 1e5 / sum(n_init)
  mask    <- list(case  = rep(TRUE, length(years)),
                  hosp  = years >= hosp_from,
                  death = rep(TRUE, length(years)))

  mu <- list(
    case  = rho       * lam * depleted_weight(dep, n_init, am$q),
    hosp  = rho_hosp  * lam * depleted_weight(dep, n_init, am$h),
    death = rho_death * lam * depleted_weight(dep, n_init, am$d)
  )

  # Poisson noise on the summed mean, so the interval is on the posterior
  # predictive rather than on the expected incidence.
  draw_pred <- function(x, keep)
    rowMeans(matrix(stats::rpois(length(x), x),
                    nrow = nrow(x))[, keep, drop = FALSE]) * per100k

  # The fit's own per-year means, on the same per-100k scale it stored them in.
  recorded <- list(case  = res$cases_pred$pred_mean,
                   hosp  = res$hosp_pred$pred_mean,
                   death = res$death_pred$pred_mean)

  n_draws <- nrow(lam)
  out <- tibble::tibble(co_municipio = res$cases_obs$co_municipio[1])
  for (nm in names(mu)) {
    pred   <- draw_pred(mu[[nm]], mask[[nm]])
    prefix <- if (nm == "case") "pred" else paste0(nm, "_pred")
    out[[paste0(prefix, "_mean")]] <- mean(pred)
    out[[paste0(prefix, "_lo")]]   <- unname(stats::quantile(pred, FIG_PROBS[1]))
    out[[paste0(prefix, "_hi")]]   <- unname(stats::quantile(pred, FIG_PROBS[2]))

    # The fit averaged Poisson draws of this same mean over the same parameter
    # draws, so the two differ only by that Poisson layer. Its variance is
    # known, which makes the comparison a standard normal rather than a
    # percentage: a relative difference says nothing on its own, because it
    # grows without bound as the expected count falls.
    yr_a  <- colMeans(mu[[nm]]) * per100k
    tot_a <- sum(yr_a)
    tot_r <- sum(recorded[[nm]])
    se    <- sqrt(per100k * tot_a / n_draws)
    out[[paste0(nm, "_recon_z")]] <-
      if (se > 0) (tot_a - tot_r) / se else NA_real_

    # the same comparison year by year, so an offset confined to particular
    # years is visible rather than averaged away
    if (nm == "case") {
      se_t <- sqrt(per100k * yr_a / n_draws)
      z_t  <- ifelse(se_t > 0, (yr_a - recorded[[nm]]) / se_t, NA_real_)
      out$case_recon_z_year <- list(z_t)
    }
  }
  out
}

# Summarise the reconstruction over municipalities. If the closed form matches
# the Stan model, the only difference left is the Poisson layer, whose variance
# is known, so the standardised difference has SD one and |z| passes 3 about as
# often as a normal implies. A wrong formula inflates the SD and the tail.
#
# The mean is not expected to be zero. Every municipality was fitted under the
# same seed, so their generated quantities come off the same random stream and
# their Poisson realisations share a sign instead of averaging out over
# municipalities. A displacement of a tenth of a standard error, reproduced to
# two decimals across independent analyses, is that shared stream rather than a
# fault in the formula; it is a small fraction of one percent of the predicted
# incidence.
report_reconstruction <- function(tbl) {
  cat("  standardised difference, expected to have SD 1\n")
  ok <- TRUE
  for (nm in c("case", "hosp", "death")) {
    z <- tbl[[paste0(nm, "_recon_z")]]
    z <- z[is.finite(z)]
    if (length(z) == 0) next
    cat(sprintf("  %-5s n = %5d | mean %+.3f | SD %.3f | max |z| %.2f | |z|>3: %d (%.2f%%)\n",
                nm, length(z), mean(z), stats::sd(z), max(abs(z)),
                sum(abs(z) > 3), 100 * mean(abs(z) > 3)))
    if (stats::sd(z) > 1.3 || mean(abs(z) > 3) > 0.02 || abs(mean(z)) > 1) ok <- FALSE
  }
  if (!is.null(tbl$case_recon_z_year)) {
    zy <- do.call(rbind, tbl$case_recon_z_year)
    cat("  cases, mean z by year:",
        paste(sprintf("%+.2f", colMeans(zy, na.rm = TRUE)), collapse = " "), "\n")
  }
  if (!ok) {
    cat("  the spread, not just the centre, is wrong: the closed form no longer\n")
    cat("  matches the Stan model and the calibration panels cannot be trusted\n")
  }
}
