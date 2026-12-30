# 2-4. Bayesian T-Tests from Summary Statistics:
#   - SummaryStatsTTestBayesianIndependentSamples
#   - SummaryStatsTTestBayesianPairedSamples
#   - SummaryStatsTTestBayesianOneSample
#
# Uses `BayesFactor::ttest.tstat` for default Cauchy JZS priors and exact pure-R
# Gronau et al. (2017/2020) integrals for informed Cauchy / Student-t / Normal priors.

.ss_subjective_priors_fields <- function() {
  list(
    alternative                           = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
    bayes_factor_type                     = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
    prior_posterior_plot                  = jaspNg::opt_bool(default = FALSE),
    prior_posterior_plot_additional_info  = jaspNg::opt_bool(default = TRUE),
    bf_robustness_plot                    = jaspNg::opt_bool(default = FALSE),
    bf_robustness_plot_additional_info    = jaspNg::opt_bool(default = TRUE),
    effect_size                           = jaspNg::opt_string(default = "standardized"),
    effect_size_standardized              = jaspNg::opt_enum(c("default", "informative"), default = "default"),
    default_standardized_effect_size      = jaspNg::opt_string(default = "cauchy"),
    prior_width                           = jaspNg::opt_number(default = 0.707, min = 1e-6, max = 2.0),
    informative_standardized_effect_size  = jaspNg::opt_enum(c("cauchy", "normal", "t"), default = "cauchy"),
    informative_cauchy_location           = jaspNg::opt_number(default = 0.0),
    informative_cauchy_scale              = jaspNg::opt_number(default = 0.707, min = 1e-6, max = 2.0),
    informative_normal_mean               = jaspNg::opt_number(default = 0.0),
    informative_normal_std                = jaspNg::opt_number(default = 0.707, min = 1e-6, max = 2.0),
    informative_t_location                = jaspNg::opt_number(default = 0.0),
    informative_t_scale                   = jaspNg::opt_number(default = 0.707, min = 1e-6, max = 2.0),
    informative_t_df                      = jaspNg::opt_number(default = 1.0, min = 1.0, max = 100.0),
    dienes_effect_size                    = jaspNg::opt_string(default = "uniform"),
    uniform_dienes_lower_bound            = jaspNg::opt_number(default = 0.707),
    uniform_dienes_upper_bound            = jaspNg::opt_number(default = 0.707),
    half_normal_dienes_std                = jaspNg::opt_number(default = 0.707),
    normal_dienes_mean                    = jaspNg::opt_number(default = 0.707),
    normal_dienes_std                     = jaspNg::opt_number(default = 0.707)
  )
}

SummaryStatsTTestBayesianIndependentSamplesOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      input_type            = jaspNg::opt_enum(c("tAndN", "cohensD", "meansAndSDs"), default = "tAndN"),
      t_statistic           = jaspNg::opt_number(default = 0.0),
      cohens_d              = jaspNg::opt_number(default = 0.0),
      mean1                 = jaspNg::opt_number(default = 0.0),
      sd1                   = jaspNg::opt_number(default = 1.0, min = 0.0),
      mean2                 = jaspNg::opt_number(default = 0.0),
      sd2                   = jaspNg::opt_number(default = 1.0, min = 0.0),
      sample_size_group_one = jaspNg::opt_int(default = 0L, min = 0L),
      sample_size_group_two = jaspNg::opt_int(default = 0L, min = 0L)
    ),
    .ss_subjective_priors_fields()
  )
)

SummaryStatsTTestBayesianPairedSamplesOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      input_type      = jaspNg::opt_enum(c("tAndN", "cohensD", "meanDiffAndSD"), default = "tAndN"),
      t_statistic     = jaspNg::opt_number(default = 0.0),
      cohens_d        = jaspNg::opt_number(default = 0.0),
      mean_difference = jaspNg::opt_number(default = 0.0),
      sd_difference   = jaspNg::opt_number(default = 1.0, min = 0.0),
      sample_size     = jaspNg::opt_int(default = 0L, min = 0L)
    ),
    .ss_subjective_priors_fields()
  )
)

SummaryStatsTTestBayesianOneSampleOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      input_type  = jaspNg::opt_enum(c("tAndN", "cohensD", "meanAndSD"), default = "tAndN"),
      t_statistic = jaspNg::opt_number(default = 0.0),
      cohens_d    = jaspNg::opt_number(default = 0.0),
      mean        = jaspNg::opt_number(default = 0.0),
      sd          = jaspNg::opt_number(default = 1.0, min = 0.0),
      test_value  = jaspNg::opt_number(default = 0.0),
      sample_size = jaspNg::opt_int(default = 0L, min = 0L)
    ),
    .ss_subjective_priors_fields()
  )
)

# ── Pure-R Informed T-Test Engine (Gronau et al., 2017/2020) ──────────────────

.ss_one_sided_code <- function(alternative) {
  if (identical(alternative, "greater")) "right"
  else if (identical(alternative, "less")) "left"
  else FALSE
}

.ss_dtss <- function(delta, mu_delta, r, kappa, log = FALSE) {
  out <- -log(r) + lgamma((kappa + 1.0) / 2.0) - 0.5 * (log(pi) + log(kappa)) -
    lgamma(kappa / 2.0) - ((kappa + 1.0) / 2.0) * log(1.0 + ((delta - mu_delta) / r)^2 / kappa)
  if (!isTRUE(log)) out <- exp(out)
  out
}

.ss_integrand_t <- function(delta, t, n, nu, mu_delta, gamma, kappa) {
  suppressWarnings(
    stats::dt(x = t, df = nu, ncp = sqrt(n) * delta) *
      (1.0 / gamma) * stats::dt((delta - mu_delta) / gamma, df = kappa)
  )
}

.ss_posterior_t_dens <- function(delta, t, neff, nu, mu_delta, gamma, kappa, denom) {
  num <- .ss_integrand_t(delta, t = t, n = neff, nu = nu,
                         mu_delta = mu_delta, gamma = gamma, kappa = kappa)
  out <- num / denom
  out[!is.finite(out) | out < 0.0] <- 0.0
  out
}

.ss_bf10_t_exact <- function(t, n1, n2 = 0, one_sided = FALSE, independent = FALSE,
                             prior_location = 0, prior_scale = sqrt(0.5), prior_df = 1) {
  neff <- if (isTRUE(independent)) (n1 * n2) / (n1 + n2) else n1
  nu   <- if (isTRUE(independent)) n1 + n2 - 2 else n1 - 1
  int <- stats::integrate(
    .ss_integrand_t, lower = -Inf, upper = Inf,
    t = t, n = neff, nu = nu,
    mu_delta = prior_location, gamma = prior_scale, kappa = prior_df
  )
  num  <- int$value
  den  <- stats::dt(x = t, df = nu)
  bf10 <- num / den
  err  <- if (is.finite(bf10) && bf10 > 0.0 && int$abs.error > 0.0) {
    exp(log(int$abs.error) - log(bf10))
  } else {
    0.0
  }
  if (isFALSE(one_sided)) {
    return(list(bf = as.numeric(bf10), error = as.numeric(err)))
  }
  prior_smaller0 <- stats::pt(-prior_location / prior_scale, df = prior_df)
  post_smaller0  <- max(0.0, min(1.0, stats::integrate(
    .ss_posterior_t_dens, lower = -Inf, upper = 0.0,
    t = t, neff = neff, nu = nu,
    mu_delta = prior_location, gamma = prior_scale, kappa = prior_df, denom = num
  )$value))
  bf <- if (identical(one_sided, "left")) {
    (post_smaller0 / prior_smaller0) * bf10
  } else {
    ((1.0 - post_smaller0) / (1.0 - prior_smaller0)) * bf10
  }
  list(bf = as.numeric(bf), error = as.numeric(err))
}

.ss_posterior_normal_dens <- function(delta, t, neff, nu, prior_mean, prior_var) {
  num <- suppressWarnings(
    stats::dt(x = t, df = nu, ncp = sqrt(neff) * delta) *
      stats::dnorm(delta, mean = prior_mean, sd = sqrt(prior_var))
  )
  den <- (1.0 / sqrt(1.0 + neff * prior_var)) *
    suppressWarnings(stats::dt(
      x   = t / sqrt(1.0 + neff * prior_var),
      df  = nu,
      ncp = sqrt(neff / (1.0 + neff * prior_var)) * prior_mean
    ))
  out <- num / den
  out[!is.finite(out) | out < 0.0] <- 0.0
  out
}

.ss_bf10_normal_exact <- function(t, n1, n2 = 0, one_sided = FALSE, independent = FALSE,
                                  prior_mean = 0, prior_sd = sqrt(0.5)) {
  neff <- if (isTRUE(independent)) (n1 * n2) / (n1 + n2) else n1
  nu   <- if (isTRUE(independent)) n1 + n2 - 2 else n1 - 1
  g    <- prior_sd^2
  num  <- (1.0 / sqrt(1.0 + neff * g)) *
    suppressWarnings(stats::dt(
      x   = t / sqrt(1.0 + neff * g),
      df  = nu,
      ncp = sqrt(neff / (1.0 + neff * g)) * prior_mean
    ))
  den  <- stats::dt(x = t, df = nu)
  bf10 <- num / den
  if (isFALSE(one_sided)) {
    return(list(bf = as.numeric(bf10), error = NA_real_))
  }
  prior_smaller0 <- stats::pnorm(0.0, mean = prior_mean, sd = prior_sd)
  post_smaller0  <- max(0.0, min(1.0, stats::integrate(
    .ss_posterior_normal_dens, lower = -Inf, upper = 0.0,
    t = t, neff = neff, nu = nu, prior_mean = prior_mean, prior_var = g
  )$value))
  bf <- if (identical(one_sided, "left")) {
    (post_smaller0 / prior_smaller0) * bf10
  } else {
    ((1.0 - post_smaller0) / (1.0 - prior_smaller0)) * bf10
  }
  list(bf = as.numeric(bf), error = NA_real_)
}

.ss_ttest_prior_dens_vec <- function(delta, alternative, prior_type, location, scale, df_prior) {
  one_sided <- .ss_one_sided_code(alternative)
  if (identical(prior_type, "default") || identical(prior_type, "cauchy")) {
    loc <- if (identical(prior_type, "default")) 0.0 else location
    d   <- .ss_dtss(delta, mu_delta = loc, r = scale, kappa = 1.0)
    area_left <- stats::pt(-loc / scale, df = 1.0)
  } else if (identical(prior_type, "t")) {
    d <- .ss_dtss(delta, mu_delta = location, r = scale, kappa = df_prior)
    area_left <- stats::pt(-location / scale, df = df_prior)
  } else {
    d <- stats::dnorm(delta, mean = location, sd = scale)
    area_left <- stats::pnorm(0.0, mean = location, sd = scale)
  }
  if (identical(one_sided, "right")) {
    d <- ifelse(delta < 0.0, 0.0, d / max(1e-15, 1.0 - area_left))
  } else if (identical(one_sided, "left")) {
    d <- ifelse(delta > 0.0, 0.0, d / max(1e-15, area_left))
  }
  d[!is.finite(d) | d < 0.0] <- 0.0
  d
}

# ── Cached Steps ──────────────────────────────────────────────────────────────

.ss_ttest_bf_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, alternative, prior_type, location, scale, df_prior) {
    t_num <- as.numeric(t_val)[1L]
    n1_i  <- as.integer(n1)[1L]
    n2_i  <- if (isTRUE(independent)) as.integer(n2)[1L] else 0L
    df_t  <- if (isTRUE(independent)) n1_i + n2_i - 2.0 else n1_i - 1.0
    pvals <- .ss_p_value_from_t(t_num, df_t)
    one_sided <- .ss_one_sided_code(alternative)

    if (identical(prior_type, "default")) {
      null_iv <- if (isFALSE(one_sided)) c(-Inf, Inf)
                 else if (identical(one_sided, "right")) c(0.0, Inf)
                 else c(-Inf, 0.0)
      bf_obj <- BayesFactor::ttest.tstat(
        t            = t_num,
        n1           = as.numeric(n1_i),
        n2           = if (isTRUE(independent)) as.numeric(n2_i) else 0.0,
        rscale       = as.numeric(scale),
        nullInterval = null_iv
      )
      lbf <- as.numeric(bf_obj$bf)
      bf10 <- jaspBayesNg::jb_safe_exp(lbf)
      err_pct <- as.numeric(100.0 * bf_obj$properror)
    } else if (identical(prior_type, "cauchy")) {
      r <- .ss_bf10_t_exact(
        t = t_num, n1 = n1_i, n2 = n2_i,
        one_sided = one_sided, independent = independent,
        prior_location = location, prior_scale = scale, prior_df = 1.0
      )
      bf10 <- r$bf
      lbf  <- if (is.finite(bf10) && bf10 > 0.0) log(bf10) else if (bf10 == 0.0) -Inf else Inf
      err_pct <- 100.0 * r$error
    } else if (identical(prior_type, "t")) {
      r <- .ss_bf10_t_exact(
        t = t_num, n1 = n1_i, n2 = n2_i,
        one_sided = one_sided, independent = independent,
        prior_location = location, prior_scale = scale, prior_df = df_prior
      )
      bf10 <- r$bf
      lbf  <- if (is.finite(bf10) && bf10 > 0.0) log(bf10) else if (bf10 == 0.0) -Inf else Inf
      err_pct <- 100.0 * r$error
    } else {
      r <- .ss_bf10_normal_exact(
        t = t_num, n1 = n1_i, n2 = n2_i,
        one_sided = one_sided, independent = independent,
        prior_mean = location, prior_sd = scale
      )
      bf10 <- r$bf
      lbf  <- if (is.finite(bf10) && bf10 > 0.0) log(bf10) else if (bf10 == 0.0) -Inf else Inf
      err_pct <- NaN
    }

    if (is.na(err_pct) || !is.finite(err_pct)) err_pct <- NaN
    list(
      t         = t_num,
      n1        = n1_i,
      n2        = if (isTRUE(independent)) n2_i else NULL,
      bf10      = as.numeric(bf10),
      log_bf10  = as.numeric(lbf),
      error_pct = as.numeric(err_pct),
      p_value   = as.numeric(pvals[[alternative]])
    )
  }

.ss_ttest_post_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, alternative, prior_type, location, scale, df_prior, ci_level = 0.95) {
    t_num <- as.numeric(t_val)[1L]
    n1_i  <- as.numeric(n1)[1L]
    n2_i  <- if (isTRUE(independent)) as.numeric(n2)[1L] else 0.0
    neff  <- if (isTRUE(independent)) (n1_i * n2_i) / (n1_i + n2_i) else n1_i
    nu    <- if (isTRUE(independent)) n1_i + n2_i - 2.0 else n1_i - 1.0
    d_hat <- t_num / sqrt(neff)
    se_hat <- max(0.35, 1.0 / sqrt(neff) * sqrt(1.0 + d_hat^2 / 2.0))
    int_lo <- min(-6.0, d_hat - 8.0 * se_hat)
    int_hi <- max(6.0, d_hat + 8.0 * se_hat)
    one_sided <- .ss_one_sided_code(alternative)
    if (identical(one_sided, "right")) int_lo <- 0.0
    if (identical(one_sided, "left"))  int_hi <- 0.0

    near_lo <- max(int_lo, d_hat - 3.0 * se_hat)
    near_hi <- min(int_hi, d_hat + 3.0 * se_hat)
    int_grid <- sort(unique(c(
      0.0,
      seq(int_lo, int_hi, length.out = 400L),
      if (near_hi > near_lo) seq(near_lo, near_hi, length.out = 160L) else numeric(0),
      if (identical(one_sided, "right")) seq(0.0, min(int_hi, 0.5), length.out = 80L) else numeric(0),
      if (identical(one_sided, "left"))  seq(max(int_lo, -0.5), 0.0, length.out = 80L) else numeric(0)
    )))
    int_grid <- int_grid[int_grid >= int_lo & int_grid <= int_hi]

    prior_int <- .ss_ttest_prior_dens_vec(int_grid, alternative, prior_type, location, scale, df_prior)
    log_lik_int <- suppressWarnings(stats::dt(x = t_num, df = nu, ncp = sqrt(neff) * int_grid, log = TRUE))
    log_unnorm_int <- ifelse(prior_int > 0.0 & is.finite(log_lik_int), log_lik_int + log(prior_int), -Inf)
    m_log <- max(log_unnorm_int)
    unnorm_int <- if (is.finite(m_log)) exp(log_unnorm_int - m_log) else rep(0.0, length(int_grid))

    dx <- diff(int_grid)
    trap <- 0.5 * (unnorm_int[-length(unnorm_int)] + unnorm_int[-1L]) * dx
    area <- sum(trap)
    cdf  <- c(0.0, cumsum(trap) / max(area, 1e-300))

    q_fn <- function(p) {
      idx <- which(cdf >= p)[1L]
      if (is.na(idx)) return(int_grid[length(int_grid)])
      if (idx <= 1L) return(int_grid[1L])
      c0 <- cdf[idx - 1L]; c1 <- cdf[idx]
      if (c1 <= c0) return(int_grid[idx])
      int_grid[idx - 1L] + (p - c0) / (c1 - c0) * (int_grid[idx] - int_grid[idx - 1L])
    }
    alpha <- (1.0 - ci_level) / 2.0
    med   <- q_fn(0.5)
    ci_lo <- q_fn(alpha)
    ci_hi <- q_fn(1.0 - alpha)

    ci_span <- if (is.finite(ci_lo) && is.finite(ci_hi)) max(ci_hi - ci_lo, 0.1) else 0.5
    if (identical(prior_type, "default")) {
      pr_lo <- -2.5
      pr_hi <- 2.5
    } else {
      pr_lo <- min(-2.5, location - 2.0 * scale)
      pr_hi <- max(2.5, location + 2.0 * scale)
    }
    lo_x <- if (is.finite(ci_lo)) min(pr_lo, ci_lo - 1.5 * ci_span) else pr_lo
    hi_x <- if (is.finite(ci_hi)) max(pr_hi, ci_hi + 1.5 * ci_span) else pr_hi
    if (identical(one_sided, "right")) lo_x <- 0.0
    if (identical(one_sided, "left"))  hi_x <- 0.0

    ci_seg <- if (is.finite(ci_lo) && is.finite(ci_hi) && min(hi_x, ci_hi) > max(lo_x, ci_lo)) {
      seq(max(lo_x, ci_lo), min(hi_x, ci_hi), length.out = 60L)
    } else {
      numeric(0)
    }
    x_grid <- sort(unique(c(
      if (lo_x <= 0.0 && hi_x >= 0.0) 0.0 else numeric(0),
      seq(lo_x, hi_x, length.out = 260L),
      ci_seg
    )))
    prior_y <- .ss_ttest_prior_dens_vec(x_grid, alternative, prior_type, location, scale, df_prior)
    log_lik <- suppressWarnings(stats::dt(x = t_num, df = nu, ncp = sqrt(neff) * x_grid, log = TRUE))
    log_unnorm <- ifelse(prior_y > 0.0 & is.finite(log_lik), log_lik + log(prior_y), -Inf)
    unnorm <- if (is.finite(m_log)) exp(log_unnorm - m_log) else rep(0.0, length(x_grid))
    post_y <- if (area > 0.0) unnorm / area else rep(0.0, length(x_grid))

    i0 <- which.min(abs(x_grid))
    list(
      x                 = x_grid,
      prior_density     = prior_y,
      posterior_density = post_y,
      median            = med,
      ci_lower          = ci_lo,
      ci_upper          = ci_hi,
      ci_level          = ci_level,
      prior_at_zero     = prior_y[i0],
      posterior_at_zero = post_y[i0]
    )
  }

.ss_ttest_rob_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, alternative, user_rscale) {
    t_num <- as.numeric(t_val)[1L]
    n1_i  <- as.numeric(n1)[1L]
    n2_i  <- if (isTRUE(independent)) as.numeric(n2)[1L] else 0.0
    one_sided <- .ss_one_sided_code(alternative)
    null_iv <- if (isFALSE(one_sided)) c(-Inf, Inf)
               else if (identical(one_sided, "right")) c(0.0, Inf)
               else c(-Inf, 0.0)

    hi    <- if (user_rscale > 1.5) 2.0 else 1.5
    n_pts <- if (user_rscale > 1.5) 200L else 150L
    r_grid <- jaspBayesNg::jb_make_prior_width_grid(
      low            = 0.0005,
      high           = hi,
      n_points       = n_pts,
      include_points = c(as.numeric(user_rscale), sqrt(0.5), 1.0, sqrt(2.0))
    )
    lbf <- numeric(length(r_grid))
    for (i in seq_along(r_grid)) {
      if ((i %% 16L) == 0L) jaspNg::jasp_check_cancelled()
      lbf[i] <- tryCatch(
        as.numeric(BayesFactor::ttest.tstat(
          t            = t_num,
          n1           = n1_i,
          n2           = n2_i,
          rscale       = r_grid[i],
          nullInterval = null_iv
        )$bf),
        error = function(e) NA_real_
      )
    }
    list(
      rscale   = r_grid,
      bf10     = jaspBayesNg::jb_safe_exp(lbf),
      log_bf10 = lbf
    )
  }

.ss_ttest_prior_spec <- function(opts) {
  if (identical(opts$effect_size_standardized, "default")) {
    return(list(type = "default", location = 0.0, scale = as.numeric(opts$prior_width), df = 1.0))
  }
  kind <- opts$informative_standardized_effect_size
  if (identical(kind, "cauchy")) {
    return(list(type = "cauchy", location = as.numeric(opts$informative_cauchy_location),
                scale = as.numeric(opts$informative_cauchy_scale), df = 1.0))
  }
  if (identical(kind, "normal")) {
    return(list(type = "normal", location = as.numeric(opts$informative_normal_mean),
                scale = as.numeric(opts$informative_normal_std), df = 1.0))
  }
  list(type = "t", location = as.numeric(opts$informative_t_location),
       scale = as.numeric(opts$informative_t_scale), df = as.numeric(opts$informative_t_df))
}

.ss_emit_ttest_report <- function(kind, t_stat, n1, n2, opts, validation_error = NULL) {
  report <- jaspNg::jasp_report()

  table_title <- switch(kind,
    independent = "Bayesian Independent Samples T-Test",
    paired      = "Bayesian Paired Samples T-Test",
    oneSample   = "Bayesian One Sample T-Test"
  )
  bf_title <- .ss_bf_header(opts$bayes_factor_type, alternative = opts$alternative)

  cols <- if (identical(kind, "independent")) {
    list(
      jaspNg::jasp_col("t", "t", "number"),
      jaspNg::jasp_col("n1", "n\u2081", "int"),
      jaspNg::jasp_col("n2", "n\u2082", "int"),
      jaspNg::jasp_col("BF", bf_title, "number"),
      jaspNg::jasp_col("error", "error %", "number"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
  } else {
    list(
      jaspNg::jasp_col("t", "t", "number"),
      jaspNg::jasp_col("n1", "n", "int"),
      jaspNg::jasp_col("BF", bf_title, "number"),
      jaspNg::jasp_col("error", "error %", "number"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
  }

  if (!is.null(validation_error)) {
    report$callout("inputError", validation_error, level = "warning")
    report$table("ttestTable", table_title, columns = cols, rows = list())
    return(report)
  }

  is_indep <- identical(kind, "independent")
  ready <- if (is_indep) {
    !is.null(t_stat) && is.finite(t_stat) && n1 >= 2L && !is.null(n2) && n2 >= 2L
  } else {
    !is.null(t_stat) && is.finite(t_stat) && n1 >= 2L
  }

  if (!ready) {
    if (n1 == 1L || (is_indep && !is.null(n2) && n2 == 1L)) {
      report$callout("notEnoughObs", "Not enough observations.", level = "warning")
    }
    report$table("ttestTable", table_title, columns = cols, rows = list())
    return(report)
  }

  pspec <- .ss_ttest_prior_spec(opts)
  res <- .ss_ttest_bf_step(
    t_val       = t_stat,
    n1          = n1,
    n2          = if (is_indep) n2 else 0L,
    independent = is_indep,
    alternative = opts$alternative,
    prior_type  = pspec$type,
    location    = pspec$location,
    scale       = pspec$scale,
    df_prior    = pspec$df
  )

  bf_disp <- .ss_recode_bf(res$bf10, opts$bayes_factor_type, log_bf10 = res$log_bf10)
  row <- list(
    t      = res$t,
    n1     = res$n1,
    BF     = bf_disp,
    error  = res$error_pct,
    pValue = res$p_value
  )
  if (is_indep) row$n2 <- res$n2

  alt_note <- NULL
  if (identical(opts$alternative, "greater")) {
    alt_note <- switch(kind,
      independent = "For all tests, the alternative hypothesis specifies that group 1 is greater than group 2.",
      paired      = "For all tests, the alternative hypothesis specifies that measure 1 is greater than measure 2.",
      oneSample   = "For all tests, the alternative hypothesis specifies that the mean is greater than 0."
    )
  } else if (identical(opts$alternative, "less")) {
    alt_note <- switch(kind,
      independent = "For all tests, the alternative hypothesis specifies that group 1 is less than group 2.",
      paired      = "For all tests, the alternative hypothesis specifies that measure 1 is less than measure 2.",
      oneSample   = "For all tests, the alternative hypothesis specifies that the mean is less than 0."
    )
  }
  err_note <- if (!is.finite(res$error_pct)) "Proportional error estimate could not be computed." else NULL
  cit_note <- if (identical(pspec$type, "default")) {
    paste(.SS_CITATIONS[["MoreyRouder2015"]], .SS_CITATIONS[["RouderEtAl2009"]])
  } else {
    .SS_CITATIONS[["GronauEtAl2017"]]
  }

  report$table(
    id        = "ttestTable",
    title     = table_title,
    columns   = cols,
    rows      = list(row),
    footnotes = .ss_make_footnotes(c(alt_note, err_note, cit_note))
  )

  hyp <- .ss_norm_alt(opts$alternative)
  if (isTRUE(opts$prior_posterior_plot)) {
    post <- .ss_ttest_post_step(
      t_val       = t_stat,
      n1          = n1,
      n2          = if (is_indep) n2 else 0L,
      independent = is_indep,
      alternative = opts$alternative,
      prior_type  = pspec$type,
      location    = pspec$location,
      scale       = pspec$scale,
      df_prior    = pspec$df,
      ci_level    = 0.95
    )
    spec_pp <- .ss_plot_prior_posterior(
      x                 = post$x,
      prior_density     = post$prior_density,
      posterior_density = post$posterior_density,
      bf10              = res$bf10,
      log_bf10          = res$log_bf10,
      null_x            = 0.0,
      prior_at_null     = post$prior_at_zero,
      posterior_at_null = post$posterior_at_zero,
      median            = post$median,
      ci_lower          = post$ci_lower,
      ci_upper          = post$ci_upper,
      ci_level          = post$ci_level,
      parameter_label   = "Effect size \u03b4",
      hypothesis        = hyp,
      bf_type           = opts$bayes_factor_type,
      show_info         = opts$prior_posterior_plot_additional_info,
      width             = 480L,
      height            = 300L
    )
    report$plot("priorPosteriorPlot", "Prior and Posterior", spec_pp, width = 480L, height = 300L)
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    if (!identical(pspec$type, "default")) {
      report$callout(
        "robustnessPlotError",
        "Plotting not possible: Bayes factor robustness check plot currently not supported for informed prior.",
        level = "warning"
      )
    } else {
      rob <- .ss_ttest_rob_step(
        t_val       = t_stat,
        n1          = n1,
        n2          = if (is_indep) n2 else 0L,
        independent = is_indep,
        alternative = opts$alternative,
        user_rscale = pspec$scale
      )
      spec_rob <- .ss_plot_bf_robustness(
        rscale        = rob$rscale,
        bf10          = rob$bf10,
        log_bf10      = rob$log_bf10,
        user_rscale   = pspec$scale,
        user_bf10     = res$bf10,
        user_log_bf10 = res$log_bf10,
        hypothesis    = hyp,
        bf_type       = opts$bayes_factor_type,
        show_info     = opts$bf_robustness_plot_additional_info,
        x_title       = "Cauchy prior width r",
        width         = 480L,
        height        = 320L
      )
      report$plot("bfRobustnessPlot", "Bayes Factor Robustness Check", spec_rob, width = 480L, height = 320L)
    }
  }

  report
}

#' Bayesian Independent Samples T-Test from sufficient statistics.
#' @export
SummaryStatsTTestBayesianIndependentSamples <- jaspNg::jasp_analysis(
  "SummaryStatsTTestBayesianIndependentSamples",
  options    = SummaryStatsTTestBayesianIndependentSamplesOptions,
  input_mode = "none"
) %jasp% function(opts) {
  n1 <- opts$sample_size_group_one
  n2 <- opts$sample_size_group_two
  t_stat <- NULL
  err <- NULL

  if (identical(opts$input_type, "tAndN")) {
    t_stat <- as.numeric(opts$t_statistic)
  } else if (identical(opts$input_type, "cohensD")) {
    if (n1 > 0L && n2 > 0L) {
      t_stat <- as.numeric(opts$cohens_d) * sqrt((n1 * n2) / (n1 + n2))
    }
  } else if (identical(opts$input_type, "meansAndSDs")) {
    if (n1 >= 2L && n2 >= 2L) {
      if (opts$sd1 <= 0.0 || opts$sd2 <= 0.0) {
        err <- "Standard deviations must be positive."
      } else {
        sp2 <- ((opts$sd1^2) * (n1 - 1.0) + (opts$sd2^2) * (n2 - 1.0)) / (n1 + n2 - 2.0)
        t_stat <- (opts$mean1 - opts$mean2) / (sqrt(sp2) * sqrt(1.0 / n1 + 1.0 / n2))
      }
    }
  }

  .ss_emit_ttest_report("independent", t_stat, n1, n2, opts, validation_error = err)
}

#' Bayesian Paired Samples T-Test from sufficient statistics.
#' @export
SummaryStatsTTestBayesianPairedSamples <- jaspNg::jasp_analysis(
  "SummaryStatsTTestBayesianPairedSamples",
  options    = SummaryStatsTTestBayesianPairedSamplesOptions,
  input_mode = "none"
) %jasp% function(opts) {
  n <- opts$sample_size
  t_stat <- NULL
  err <- NULL

  if (identical(opts$input_type, "tAndN")) {
    t_stat <- as.numeric(opts$t_statistic)
  } else if (identical(opts$input_type, "cohensD")) {
    if (n > 0L) {
      t_stat <- as.numeric(opts$cohens_d) * sqrt(as.numeric(n))
    }
  } else if (identical(opts$input_type, "meanDiffAndSD")) {
    if (n >= 2L) {
      if (opts$sd_difference <= 0.0) {
        err <- "Standard deviation of differences must be positive."
      } else {
        t_stat <- opts$mean_difference / (opts$sd_difference / sqrt(as.numeric(n)))
      }
    }
  }

  .ss_emit_ttest_report("paired", t_stat, n, NULL, opts, validation_error = err)
}

#' Bayesian One Sample T-Test from sufficient statistics.
#' @export
SummaryStatsTTestBayesianOneSample <- jaspNg::jasp_analysis(
  "SummaryStatsTTestBayesianOneSample",
  options    = SummaryStatsTTestBayesianOneSampleOptions,
  input_mode = "none"
) %jasp% function(opts) {
  n <- opts$sample_size
  t_stat <- NULL
  err <- NULL

  if (identical(opts$input_type, "tAndN")) {
    t_stat <- as.numeric(opts$t_statistic)
  } else if (identical(opts$input_type, "cohensD")) {
    if (n > 0L) {
      t_stat <- as.numeric(opts$cohens_d) * sqrt(as.numeric(n))
    }
  } else if (identical(opts$input_type, "meanAndSD")) {
    if (n >= 2L) {
      if (opts$sd <= 0.0) {
        err <- "Standard deviation must be positive."
      } else {
        t_stat <- (opts$mean - opts$test_value) / (opts$sd / sqrt(as.numeric(n)))
      }
    }
  }

  .ss_emit_ttest_report("oneSample", t_stat, n, NULL, opts, validation_error = err)
}
