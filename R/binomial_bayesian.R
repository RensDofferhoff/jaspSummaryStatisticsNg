# 7. Bayesian Binomial Test from Summary Statistics (`SummaryStatsBinomialTestBayesian`)

SummaryStatsBinomialTestBayesianOptions <- jaspNg::jasp_options(
  successes                            = jaspNg::opt_int(default = 0L, min = 0L),
  failures                             = jaspNg::opt_int(default = 0L, min = 0L),
  test_value                           = jaspNg::opt_any(default = "0.5"),
  alternative                          = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  prior_posterior_plot                 = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_info = jaspNg::opt_bool(default = TRUE),
  bayes_factor_type                    = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  beta_prior_a                         = jaspNg::opt_number(default = 1.0, min = 1e-6, max = 10000.0),
  beta_prior_b                         = jaspNg::opt_number(default = 1.0, min = 1e-6, max = 10000.0)
)

.ss_binom_bf_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(successes, failures, theta0, a, b, alternative) {
    k <- as.integer(successes)[1L]
    f <- as.integer(failures)[1L]
    n <- k + f
    th <- as.numeric(theta0)[1L]
    pa <- as.numeric(a)[1L]
    pb <- as.numeric(b)[1L]

    alt_r <- switch(alternative, greater = "greater", less = "less", "two.sided")
    p_val <- tryCatch(
      as.numeric(stats::binom.test(x = k, n = n, p = th, alternative = alt_r)$p.value),
      error = function(e) NaN
    )
    if (!is.numeric(p_val) || length(p_val) != 1L) p_val <- NaN

    log_h0 <- (if (th == 0.0 && k == 0L) 0.0 else if (th == 0.0) -Inf else k * log(th)) +
              (if (th == 1.0 && k == n)  0.0 else if (th == 1.0) -Inf else f * log(1.0 - th))
    if (!is.finite(log_h0)) {
      log_bf10 <- Inf
    } else if (identical(alternative, "twoSided")) {
      log_bf10 <- lbeta(k + pa, f + pb) - lbeta(pa, pb) - log_h0
    } else {
      lower_tail <- identical(alternative, "less")
      t1 <- stats::pbeta(th, pa + k, pb + f, lower.tail = lower_tail, log.p = TRUE) + lbeta(pa + k, pb + f)
      t2 <- lbeta(pa, pb) + stats::pbeta(th, pa, pb, lower.tail = lower_tail, log.p = TRUE)
      log_bf10 <- (t1 - t2) - log_h0
    }

    list(
      successes  = k,
      failures   = f,
      trials     = n,
      proportion = as.numeric(k) / as.numeric(n),
      theta0     = th,
      bf10       = jaspBayesNg::jb_safe_exp(log_bf10),
      log_bf10   = as.numeric(log_bf10),
      p_value    = p_val
    )
  }

.ss_binom_curves_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(successes, failures, theta0, a, b, alternative, ci_level = 0.95) {
    k  <- as.numeric(successes)[1L]
    f  <- as.numeric(failures)[1L]
    th <- as.numeric(theta0)[1L]
    pa <- as.numeric(a)[1L]
    pb <- as.numeric(b)[1L]
    post_a <- pa + k
    post_b <- pb + f
    alpha  <- (1.0 - ci_level) / 2.0

    if (identical(alternative, "twoSided")) {
      grid  <- seq(0.0, 1.0, length.out = 401L)
      eval_g <- pmin(pmax(grid, 1e-6), 1.0 - 1e-6)
      prior_y <- stats::dbeta(eval_g, pa, pb)
      post_y  <- stats::dbeta(eval_g, post_a, post_b)
      p0 <- stats::dbeta(th, pa, pb)
      q0 <- stats::dbeta(th, post_a, post_b)
      qs <- stats::qbeta(c(alpha, 0.5, 1.0 - alpha), post_a, post_b)
    } else if (identical(alternative, "greater")) {
      grid   <- seq(max(th, 0.0), 1.0, length.out = 401L)
      eval_g <- pmin(pmax(grid, 1e-6), 1.0 - 1e-6)
      z_pr   <- stats::pbeta(th, pa, pb, lower.tail = FALSE)
      z_po   <- stats::pbeta(th, post_a, post_b, lower.tail = FALSE)
      prior_y <- if (z_pr > 0.0) stats::dbeta(eval_g, pa, pb) / z_pr else rep(NaN, length(eval_g))
      post_y  <- if (z_po > 0.0) stats::dbeta(eval_g, post_a, post_b) / z_po else rep(NaN, length(eval_g))
      p0 <- if (z_pr > 0.0) stats::dbeta(th, pa, pb) / z_pr else NaN
      q0 <- if (z_po > 0.0) stats::dbeta(th, post_a, post_b) / z_po else NaN
      lo_cdf <- stats::pbeta(th, post_a, post_b, lower.tail = TRUE)
      qs <- if (z_po > 0.0) stats::qbeta(lo_cdf + z_po * c(alpha, 0.5, 1.0 - alpha), post_a, post_b) else c(NaN, NaN, NaN)
    } else {
      grid   <- seq(0.0, min(th, 1.0), length.out = 401L)
      eval_g <- pmin(pmax(grid, 1e-6), 1.0 - 1e-6)
      z_pr   <- stats::pbeta(th, pa, pb, lower.tail = TRUE)
      z_po   <- stats::pbeta(th, post_a, post_b, lower.tail = TRUE)
      prior_y <- if (z_pr > 0.0) stats::dbeta(eval_g, pa, pb) / z_pr else rep(NaN, length(eval_g))
      post_y  <- if (z_po > 0.0) stats::dbeta(eval_g, post_a, post_b) / z_po else rep(NaN, length(eval_g))
      p0 <- if (z_pr > 0.0) stats::dbeta(th, pa, pb) / z_pr else NaN
      q0 <- if (z_po > 0.0) stats::dbeta(th, post_a, post_b) / z_po else NaN
      qs <- if (z_po > 0.0) stats::qbeta(z_po * c(alpha, 0.5, 1.0 - alpha), post_a, post_b) else c(NaN, NaN, NaN)
    }

    list(
      x                 = grid,
      prior_density     = prior_y,
      posterior_density = post_y,
      prior_at_null     = as.numeric(p0),
      posterior_at_null = as.numeric(q0),
      ci_lower          = as.numeric(qs[1L]),
      median            = as.numeric(qs[2L]),
      ci_upper          = as.numeric(qs[3L])
    )
  }

#' Bayesian Binomial Test from summary successes and failures counts.
#' @export
SummaryStatsBinomialTestBayesian <- jaspNg::jasp_analysis(
  "SummaryStatsBinomialTestBayesian",
  options    = SummaryStatsBinomialTestBayesianOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  theta0 <- tryCatch(
    .ss_parse_formula(opts$test_value, default = 0.5, name = "testValue"),
    error = function(e) {
      report$callout("invalidTestValue", conditionMessage(e), level = "warning")
      NULL
    }
  )
  if (is.null(theta0)) return(report)

  if (theta0 < 0.0 || theta0 > 1.0) {
    report$callout("testValueRange", "Test value must be between 0 and 1.", level = "warning")
    return(report)
  }
  if (theta0 == 1.0 && identical(opts$alternative, "greater")) {
    report$callout(
      "invalidHypGreater",
      "Cannot test the hypothesis that the test value is greater than 1.",
      level = "warning"
    )
    return(report)
  }
  if (theta0 == 0.0 && identical(opts$alternative, "less")) {
    report$callout(
      "invalidHypLess",
      "Cannot test the hypothesis that the test value is less than 0.",
      level = "warning"
    )
    return(report)
  }

  bf_title <- .ss_bf_header(opts$bayes_factor_type, alternative = opts$alternative)
  cols <- list(
    jaspNg::jasp_col("successes", "Successes", "int"),
    jaspNg::jasp_col("failures", "Failures", "int"),
    jaspNg::jasp_col("proportion", "Proportion", "number"),
    jaspNg::jasp_col("theta0", "Test value", "number"),
    jaspNg::jasp_col("BF", bf_title, "number"),
    jaspNg::jasp_col("pValue", "p", "pvalue")
  )

  if (opts$successes + opts$failures == 0L) {
    report$table("bayesianBinomialTable", "Bayesian Binomial Test", columns = cols, rows = list())
    return(report)
  }

  res <- .ss_binom_bf_step(
    opts$successes, opts$failures, theta0,
    opts$beta_prior_a, opts$beta_prior_b, opts$alternative
  )
  bf_disp <- .ss_recode_bf(res$bf10, opts$bayes_factor_type, log_bf10 = res$log_bf10)

  raw_tv <- .ss_raw_formula(opts$test_value, theta0)
  alt_note <- switch(opts$alternative,
    twoSided = sprintf("Proportions tested against value: %s.", raw_tv),
    greater  = sprintf("For all tests, the alternative hypothesis specifies that the proportion is greater than %s.", raw_tv),
    less     = sprintf("For all tests, the alternative hypothesis specifies that the proportion is less than %s.", raw_tv)
  )
  cit_note <- paste(
    .SS_CITATIONS[["Jeffreys1961"]],
    .SS_CITATIONS[["OHaganForster2004"]],
    .SS_CITATIONS[["Haldane1932"]]
  )

  report$table(
    id      = "bayesianBinomialTable",
    title   = "Bayesian Binomial Test",
    columns = cols,
    rows    = list(list(
      successes  = res$successes,
      failures   = res$failures,
      proportion = res$proportion,
      theta0     = res$theta0,
      BF         = bf_disp,
      pValue     = res$p_value
    )),
    footnotes = .ss_make_footnotes(c(alt_note, cit_note))
  )

  if (isTRUE(opts$prior_posterior_plot)) {
    curves <- .ss_binom_curves_step(
      opts$successes, opts$failures, theta0,
      opts$beta_prior_a, opts$beta_prior_b, opts$alternative
    )
    if (!is.finite(curves$ci_lower) || !is.finite(curves$ci_upper) ||
        abs(curves$ci_upper - curves$ci_lower) <= 1e-12) {
      report$callout("priorPosteriorPlotError", "Plotting not possible: Posterior too peaked!", level = "warning")
      return(report)
    }
    if (!all(is.finite(curves$prior_density)) || !all(is.finite(curves$posterior_density))) {
      report$callout("priorPosteriorPlotError", "Plotting not possible: Cannot evaluate prior or posterior density!", level = "warning")
      return(report)
    }
    p0_use <- if (is.finite(curves$prior_at_null) && is.finite(curves$posterior_at_null)) curves$prior_at_null else NULL
    q0_use <- if (!is.null(p0_use)) curves$posterior_at_null else NULL
    spec_pp <- .ss_plot_prior_posterior(
      x                 = curves$x,
      prior_density     = curves$prior_density,
      posterior_density = curves$posterior_density,
      bf10              = res$bf10,
      log_bf10          = res$log_bf10,
      null_x            = theta0,
      prior_at_null     = p0_use,
      posterior_at_null = q0_use,
      median            = curves$median,
      ci_lower          = curves$ci_lower,
      ci_upper          = curves$ci_upper,
      ci_level          = 0.95,
      parameter_label   = "Population proportion \u03b8",
      hypothesis        = .ss_norm_alt(opts$alternative),
      bf_type           = opts$bayes_factor_type,
      show_info         = opts$prior_posterior_plot_additional_info,
      width             = 480L,
      height            = 300L
    )
    report$plot("priorPosteriorPlot", "Prior and Posterior", spec_pp, width = 480L, height = 300L)
  }

  report
}
