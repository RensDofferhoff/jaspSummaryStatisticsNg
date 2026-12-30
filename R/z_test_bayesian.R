# 9. Bayesian Z-Test from Summary Statistics (`SummaryStatsBayesianZTest`)

SummaryStatsBayesianZTestOptions <- jaspNg::jasp_options(
  data_type                              = jaspNg::opt_enum(c("esAndSe", "esAndCi", "esAndCiLog", "esAndN"), default = "esAndSe"),
  data_es                                = jaspNg::opt_any(default = "0"),
  data_se                                = jaspNg::opt_any(default = "1"),
  data_sd                                = jaspNg::opt_any(default = "1"),
  data_n                                 = jaspNg::opt_any(default = "1"),
  data_l_ci                              = jaspNg::opt_any(default = "-1.96", alias = "dataLCi"),
  data_u_ci                              = jaspNg::opt_any(default = "1.96", alias = "dataUCi"),
  alternative                            = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  prior_mean                             = jaspNg::opt_any(default = "0"),
  prior_sd                               = jaspNg::opt_any(default = "1"),
  bayes_factor_type                      = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  default_bf                             = jaspNg::opt_bool(default = FALSE),
  default_bf_type                        = jaspNg::opt_enum(c("select", "cohensD", "logOr", "logHr", "custom"), default = "select"),
  default_bf_sd                          = jaspNg::opt_number(default = 1.0, min = 0.0),
  prior_posterior_plot                   = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_info   = jaspNg::opt_bool(default = TRUE),
  bf_robustness_plot                     = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_prior_mean_min      = jaspNg::opt_number(default = -1.0),
  bf_robustness_plot_prior_mean_max      = jaspNg::opt_number(default = 1.0),
  bf_robustness_plot_prior_sd_min        = jaspNg::opt_number(default = 0.0, min = 0.0),
  bf_robustness_plot_prior_sd_max        = jaspNg::opt_number(default = 1.0, min = 0.0),
  bf_robustness_plot_prior_contour       = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_prior_contour_values = jaspNg::opt_string(default = "1/100, 1/30, 1/10, 1/3, 1, 3, 10, 30, 100")
)

.ss_ztest_log_bf10 <- function(x, se, mu, sigma, alternative = "twoSided") {
  if (!is.finite(se) || se <= 0.0) return(NaN)
  if (!is.finite(sigma) || sigma < 0.0) return(NaN)
  if (sigma == 0.0) {
    z_m <- (x - mu) / se
    z_0 <- x / se
    return(0.5 * (z_0^2 - z_m^2))
  }
  var_tot <- se^2 + sigma^2
  log_bf_unc <- stats::dnorm(x, mean = mu, sd = sqrt(var_tot), log = TRUE) -
                stats::dnorm(x, mean = 0.0, sd = se, log = TRUE)
  if (identical(alternative, "twoSided")) {
    return(as.numeric(log_bf_unc))
  }
  post_sd   <- sqrt((se^2 * sigma^2) / var_tot)
  post_mean <- (mu * se^2 + x * sigma^2) / var_tot
  if (identical(alternative, "greater")) {
    num <- stats::pnorm(post_mean / post_sd, log.p = TRUE)
    den <- stats::pnorm(mu / sigma, log.p = TRUE)
    return(as.numeric(log_bf_unc + num - den))
  }
  if (identical(alternative, "less")) {
    num <- stats::pnorm(-post_mean / post_sd, log.p = TRUE)
    den <- stats::pnorm(-mu / sigma, log.p = TRUE)
    return(as.numeric(log_bf_unc + num - den))
  }
  NaN
}

.ss_ztest_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(es, se, mu, sigma, alternative, default_sd) {
    lbf <- .ss_ztest_log_bf10(es, se, mu, sigma, alternative)
    z0  <- es / se
    lmax <- 0.5 * z0^2
    ldef <- if (!is.null(default_sd) && is.finite(default_sd)) {
      .ss_ztest_log_bf10(es, se, 0.0, as.numeric(default_sd), "twoSided")
    } else {
      NA_real_
    }
    list(
      es         = as.numeric(es),
      se         = as.numeric(se),
      log_bf10   = as.numeric(lbf),
      bf10       = jaspBayesNg::jb_safe_exp(lbf),
      log_max_bf = as.numeric(lmax),
      max_bf     = jaspBayesNg::jb_safe_exp(lmax),
      log_def_bf = as.numeric(ldef),
      def_bf     = if (is.finite(ldef)) jaspBayesNg::jb_safe_exp(ldef) else NA_real_
    )
  }

.ss_ztest_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(es, se, mu, sigma, alternative, is_log, n_points = 241L) {
    var_tot   <- se^2 + sigma^2
    post_sd   <- sqrt((se^2 * sigma^2) / var_tot)
    post_mean <- (mu * se^2 + es * sigma^2) / var_tot

    if (identical(alternative, "greater")) {
      lo   <- 0.0
      hi   <- max(mu + 3.0 * sigma, post_mean + 3.5 * post_sd, 0.5)
      grid <- seq(lo, hi, length.out = as.integer(n_points))
      z_pr <- stats::pnorm(0.0, mean = mu, sd = sigma, lower.tail = FALSE)
      z_po <- stats::pnorm(0.0, mean = post_mean, sd = post_sd, lower.tail = FALSE)
      c0   <- stats::pnorm(0.0, mean = post_mean, sd = post_sd)
      med  <- stats::qnorm(c0 + 0.5 * z_po, mean = post_mean, sd = post_sd)
      cilo <- stats::qnorm(c0 + 0.025 * z_po, mean = post_mean, sd = post_sd)
      cihi <- stats::qnorm(c0 + 0.975 * z_po, mean = post_mean, sd = post_sd)
    } else if (identical(alternative, "less")) {
      lo   <- min(mu - 3.0 * sigma, post_mean - 3.5 * post_sd, -0.5)
      hi   <- 0.0
      grid <- seq(lo, hi, length.out = as.integer(n_points))
      z_pr <- stats::pnorm(0.0, mean = mu, sd = sigma, lower.tail = TRUE)
      z_po <- stats::pnorm(0.0, mean = post_mean, sd = post_sd, lower.tail = TRUE)
      med  <- stats::qnorm(0.5 * z_po, mean = post_mean, sd = post_sd)
      cilo <- stats::qnorm(0.025 * z_po, mean = post_mean, sd = post_sd)
      cihi <- stats::qnorm(0.975 * z_po, mean = post_mean, sd = post_sd)
    } else {
      lo   <- min(mu - 3.0 * sigma, post_mean - 3.5 * post_sd)
      hi   <- max(mu + 3.0 * sigma, post_mean + 3.5 * post_sd)
      grid <- seq(lo, hi, length.out = as.integer(n_points))
      z_pr <- 1.0
      z_po <- 1.0
      med  <- post_mean
      cilo <- stats::qnorm(0.025, mean = post_mean, sd = post_sd)
      cihi <- stats::qnorm(0.975, mean = post_mean, sd = post_sd)
    }

    y_pr <- if (z_pr > 0.0) stats::dnorm(grid, mean = mu, sd = sigma) / z_pr else rep(0.0, length(grid))
    y_po <- if (z_po > 0.0) stats::dnorm(grid, mean = post_mean, sd = post_sd) / z_po else rep(0.0, length(grid))
    p0   <- if (z_pr > 0.0) stats::dnorm(0.0, mean = mu, sd = sigma) / z_pr else NaN
    q0   <- if (z_po > 0.0) stats::dnorm(0.0, mean = post_mean, sd = post_sd) / z_po else NaN

    if (isTRUE(is_log)) {
      eg <- exp(pmin(pmax(grid, -20.0), 20.0))
      return(list(
        x                 = eg,
        prior_density     = y_pr / eg,
        posterior_density = y_po / eg,
        null_x            = 1.0,
        prior_at_null     = p0,
        posterior_at_null = q0,
        median            = jaspBayesNg::jb_safe_exp(med),
        ci_lower          = jaspBayesNg::jb_safe_exp(cilo),
        ci_upper          = jaspBayesNg::jb_safe_exp(cihi)
      ))
    }

    list(
      x                 = grid,
      prior_density     = y_pr,
      posterior_density = y_po,
      null_x            = 0.0,
      prior_at_null     = p0,
      posterior_at_null = q0,
      median            = med,
      ci_lower          = cilo,
      ci_upper          = cihi
    )
  }

.ss_ztest_rob_grid_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(es, se, alternative, mu_min, mu_max, sd_min, sd_max, bf_min, bf_max, n_grid = 40L) {
    mu_vals <- seq(as.numeric(mu_min), as.numeric(mu_max), length.out = as.integer(n_grid))
    sd_raw  <- seq(as.numeric(sd_min), as.numeric(sd_max), length.out = as.integer(n_grid))
    sd_vals <- sd_raw[sd_raw > 0.001]
    if (length(sd_vals) == 0L) sd_vals <- max(as.numeric(sd_max), 0.01)

    lo_log  <- log(max(as.numeric(bf_min), 1e-12))
    hi_log  <- log(max(as.numeric(bf_max), 1e-12))
    mu_step <- if (length(mu_vals) > 1L) mu_vals[2L] - mu_vals[1L] else 0.1
    sd_step <- if (length(sd_vals) > 1L) sd_vals[2L] - sd_vals[1L] else 0.1

    n_tot <- length(sd_vals) * length(mu_vals)
    m1 <- numeric(n_tot); m2 <- numeric(n_tot)
    s1 <- numeric(n_tot); s2 <- numeric(n_tot)
    l10 <- numeric(n_tot); bfv <- numeric(n_tot)

    idx <- 0L
    for (sv in sd_vals) {
      jaspNg::jasp_check_cancelled()
      for (mv in mu_vals) {
        idx <- idx + 1L
        lbf <- .ss_ztest_log_bf10(es, se, mv, sv, alternative)
        lbf_c <- if (is.finite(lbf)) min(max(lbf, lo_log), hi_log) else 0.0
        m1[idx]  <- mv - 0.5 * mu_step
        m2[idx]  <- mv + 0.5 * mu_step
        s1[idx]  <- sv - 0.5 * sd_step
        s2[idx]  <- sv + 0.5 * sd_step
        l10[idx] <- lbf_c / log(10.0)
        bfv[idx] <- jaspBayesNg::jb_safe_exp(lbf_c)
      }
    }
    list(m1 = m1, m2 = m2, s1 = s1, s2 = s2, log10_bf10 = l10, bf10 = bfv)
  }

.ss_plot_ztest_robustness <- function(grid, is_log, bf_min, bf_max, width = 480L, height = 340L) {
  df <- data.frame(
    m1         = grid$m1,
    m2         = grid$m2,
    s1         = grid$s1,
    s2         = grid$s2,
    log10_bf10 = grid$log10_bf10,
    bf10       = grid$bf10
  )
  dom_abs <- max(abs(log10(max(bf_min, 1e-12))), abs(log10(max(bf_max, 1e-12))), 0.5)
  y_title <- if (isTRUE(is_log)) "exp(Prior mean)" else "Prior mean"
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_rect(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("s1", title = "Prior standard deviation"),
      x2    = jaspGraphsNg::vl_field("s2"),
      y     = jaspGraphsNg::vl_q("m1", title = y_title),
      y2    = jaspGraphsNg::vl_field("m2"),
      color = jaspGraphsNg::vl_q(
        "log10_bf10",
        title  = "log\u2081\u2080(BF\u2081\u2080)",
        scale  = jaspGraphsNg::vl_scale(scheme = "redblue", domain = c(-dom_abs, dom_abs), domainMid = 0.0),
        legend = jaspGraphsNg::vl_legend(title = "log\u2081\u2080(BF\u2081\u2080)")
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("s1:Q", format = ".3f", title = "Prior SD"),
        jaspGraphsNg::vl_tooltip("m1:Q", format = ".3f", title = y_title),
        jaspGraphsNg::vl_tooltip("bf10:Q", format = ".3g", title = "BF\u2081\u2080")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Bayesian Z-Test from effect size and SE / CI / (SD, N).
#' @export
SummaryStatsBayesianZTest <- jaspNg::jasp_analysis(
  "SummaryStatsBayesianZTest",
  options    = SummaryStatsBayesianZTestOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  parsed <- tryCatch(
    {
      mu     <- .ss_parse_formula(opts$prior_mean, 0.0, "priorMean", allow_inf = TRUE)
      sigma  <- .ss_parse_formula(opts$prior_sd, 1.0, "priorSd", allow_inf = TRUE)
      raw_es <- .ss_parse_formula(opts$data_es, 0.0, "dataEs", allow_inf = TRUE)
      dt     <- opts$data_type
      if (identical(dt, "esAndSe")) {
        es <- raw_es
        se <- .ss_parse_formula(opts$data_se, 1.0, "dataSe", allow_inf = TRUE)
      } else if (identical(dt, "esAndCi")) {
        lci <- .ss_parse_formula(opts$data_l_ci, -1.96, "dataLCi", allow_inf = TRUE)
        uci <- .ss_parse_formula(opts$data_u_ci, 1.96, "dataUCi", allow_inf = TRUE)
        es  <- raw_es
        se  <- (uci - lci) / (2.0 * stats::qnorm(0.975))
      } else if (identical(dt, "esAndCiLog")) {
        lci <- .ss_parse_formula(opts$data_l_ci, exp(-1.96), "dataLCi", allow_inf = TRUE)
        uci <- .ss_parse_formula(opts$data_u_ci, exp(1.96), "dataUCi", allow_inf = TRUE)
        if (raw_es <= 0.0 || lci <= 0.0 || uci <= 0.0) {
          stop("Effect size and CI bounds must be positive for log scale.", call. = FALSE)
        }
        es <- log(raw_es)
        se <- (log(uci) - log(lci)) / (2.0 * stats::qnorm(0.975))
      } else {
        sd_v <- .ss_parse_formula(opts$data_sd, 1.0, "dataSd", allow_inf = TRUE)
        n_v  <- .ss_parse_formula(opts$data_n, 1.0, "dataN", allow_inf = TRUE)
        if (n_v <= 0.0) stop("Sample size N must be positive.", call. = FALSE)
        es <- raw_es
        se <- sd_v / sqrt(n_v)
      }
      list(es = es, se = se, mu = mu, sigma = sigma)
    },
    error = function(e) {
      report$callout("formulaError", conditionMessage(e), level = "warning")
      NULL
    }
  )
  if (is.null(parsed)) return(report)

  es    <- parsed$es
  se    <- parsed$se
  mu    <- parsed$mu
  sigma <- parsed$sigma

  if (!is.finite(es) || !is.finite(se) || se <= 0.0) {
    report$callout("invalidSE", "Standard error must be finite and positive.", level = "warning")
    return(report)
  }
  if (!is.finite(mu) || !is.finite(sigma) || sigma < 0.0) {
    report$callout("invalidPrior", "Prior mean must be finite and prior SD must be non-negative.", level = "warning")
    return(report)
  }

  show_default <- isTRUE(opts$default_bf) && !identical(opts$default_bf_type, "select")
  default_sd   <- if (show_default) {
    if (identical(opts$default_bf_type, "custom")) as.numeric(opts$default_bf_sd) else 2.0
  } else {
    NULL
  }

  fit <- .ss_ztest_fit_step(es, se, mu, sigma, opts$alternative, default_sd)
  bf_title <- .ss_bf_header(opts$bayes_factor_type, alternative = "twoSided")

  cols <- list(
    jaspNg::jasp_col("es", "Effect size", "number"),
    jaspNg::jasp_col("se", "Standard error", "number"),
    jaspNg::jasp_col("bf", bf_title, "number"),
    jaspNg::jasp_col("maxBf", sprintf("Max %s", bf_title), "number")
  )
  row <- list(
    es    = fit$es,
    se    = fit$se,
    bf    = .ss_recode_bf(fit$bf10, opts$bayes_factor_type, log_bf10 = fit$log_bf10),
    maxBf = .ss_recode_bf(fit$max_bf, opts$bayes_factor_type, log_bf10 = fit$log_max_bf)
  )

  notes <- character(0)
  if (show_default && !is.null(default_sd)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("defBf", sprintf("Default %s", bf_title), "number")
    row$defBf <- .ss_recode_bf(fit$def_bf, opts$bayes_factor_type, log_bf10 = fit$log_def_bf)
    lbl <- switch(opts$default_bf_type,
      cohensD = "Cohen's d",
      logOr   = "log(OR)",
      logHr   = "log(HR)",
      custom  = "custom"
    )
    notes <- c(notes, sprintf(
      "The default Bayes factor is based on unit information prior corresponding to a %s effect size, a normal distribution with mean = 0 and sd = %s.",
      lbl, .ss_fmt_num(default_sd)
    ))
  }
  notes <- c(notes, paste(
    .SS_CITATIONS[["BartosEtAl2022"]],
    .SS_CITATIONS[["Dienes2014"]],
    .SS_CITATIONS[["SpiegelhalterEtAl2004"]]
  ))

  report$table(
    id        = "summaryTable",
    title     = "Model Summary",
    columns   = cols,
    rows      = list(row),
    footnotes = .ss_make_footnotes(notes)
  )

  is_log <- identical(opts$data_type, "esAndCiLog")
  if (isTRUE(opts$prior_posterior_plot)) {
    if (sigma <= 0.0) {
      report$callout(
        "priorPosteriorPlotError",
        "Prior standard deviation must be positive for the prior and posterior plot.",
        level = "warning"
      )
    } else {
      curve <- .ss_ztest_curve_step(es, se, mu, sigma, opts$alternative, is_log)
      spec_pp <- .ss_plot_prior_posterior(
        x                 = curve$x,
        prior_density     = curve$prior_density,
        posterior_density = curve$posterior_density,
        bf10              = fit$bf10,
        log_bf10          = fit$log_bf10,
        null_x            = curve$null_x,
        prior_at_null     = curve$prior_at_null,
        posterior_at_null = curve$posterior_at_null,
        median            = curve$median,
        ci_lower          = curve$ci_lower,
        ci_upper          = curve$ci_upper,
        ci_level          = 0.95,
        parameter_label   = if (is_log) "exp(Effect size)" else "Effect size",
        hypothesis        = .ss_norm_alt(opts$alternative),
        bf_type           = opts$bayes_factor_type,
        show_info         = opts$prior_posterior_plot_additional_info,
        width             = 480L,
        height            = 300L
      )
      report$plot("priorPosteriorPlot", "Prior and Posterior", spec_pp, width = 480L, height = 300L)
    }
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    breaks <- if (isTRUE(opts$bf_robustness_plot_prior_contour)) {
      tryCatch(
        .ss_parse_formula_list(opts$bf_robustness_plot_prior_contour_values),
        error = function(e) {
          report$callout("contourParseError", conditionMessage(e), level = "warning")
          NULL
        }
      )
    } else {
      c(1 / 100, 1 / 30, 1 / 10, 1 / 3, 1, 3, 10, 30, 100)
    }
    if (is.null(breaks)) return(report)
    if (any(breaks <= 0.0)) {
      report$callout("contourPositive", "Bayes factor contours breaks must be positive.", level = "warning")
      return(report)
    }
    if (is.unsorted(breaks, strictly = TRUE)) {
      report$callout("contourIncreasing", "Bayes factor contours breaks must be increasing.", level = "warning")
      return(report)
    }

    bf_lo  <- breaks[1L] * 0.95
    bf_hi  <- breaks[length(breaks)] * 1.05
    mu_min <- min(opts$bf_robustness_plot_prior_mean_min, opts$bf_robustness_plot_prior_mean_max)
    mu_max <- max(opts$bf_robustness_plot_prior_mean_min, opts$bf_robustness_plot_prior_mean_max)
    sd_min <- min(opts$bf_robustness_plot_prior_sd_min, opts$bf_robustness_plot_prior_sd_max)
    sd_max <- max(opts$bf_robustness_plot_prior_sd_min, opts$bf_robustness_plot_prior_sd_max)
    grid <- .ss_ztest_rob_grid_step(es, se, opts$alternative, mu_min, mu_max, sd_min, sd_max, bf_lo, bf_hi)
    spec_rob <- .ss_plot_ztest_robustness(grid, is_log = is_log, bf_min = bf_lo, bf_max = bf_hi)
    report$plot("robustnessPlot", "Bayes Factor Robustness Plot", spec_rob, width = 480L, height = 340L)
  }

  report
}
