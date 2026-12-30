# 8. Bayesian A/B Test from Summary Counts (`SummaryStatsABTestBayesian`)
# Uses `abtest::ab_test` + `jaspBayesNg` A/B test workflow & Vega-Lite v6 plot helpers.

SummaryStatsABTestBayesianOptions <- jaspNg::jasp_options(
  y1                                   = jaspNg::opt_int(default = 0L, min = 0L),
  n1                                   = jaspNg::opt_int(default = 0L, min = 0L),
  y2                                   = jaspNg::opt_int(default = 0L, min = 0L),
  n2                                   = jaspNg::opt_int(default = 0L, min = 0L),
  bayes_factor_type                    = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  normal_prior_mean                    = jaspNg::opt_number(default = 0.0),
  normal_prior_sd                      = jaspNg::opt_number(default = 1.0, min = 1e-6),
  descriptives_table                   = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot                 = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_type            = jaspNg::opt_enum(
    c("logOddsRatio", "oddsRatio", "relativeRisk", "absoluteRisk", "p1P2"),
    default = "logOddsRatio"
  ),
  bf_sequential_plot                   = jaspNg::opt_bool(default = FALSE),
  prior_plot                           = jaspNg::opt_bool(default = FALSE),
  prior_plot_type                      = jaspNg::opt_enum(
    c("logOddsRatio", "oddsRatio", "relativeRisk", "absoluteRisk", "p1P2", "p1", "p2"),
    default = "logOddsRatio"
  ),
  bf_robustness_plot                   = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_type              = jaspNg::opt_enum(
    c("BF10", "BF+0", "BF-0", "BF01", "BF0+", "BF0-"),
    default = "BF10"
  ),
  bayes_factor_order                   = jaspNg::opt_enum(c("bestModelTop", "nullModelTop"), default = "bestModelTop"),
  prior_model_probability_equal        = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  prior_model_probability_greater      = jaspNg::opt_number(default = 0.25, min = 0.0, max = 1.0),
  prior_model_probability_less         = jaspNg::opt_number(default = 0.25, min = 0.0, max = 1.0),
  prior_model_probability_two_sided    = jaspNg::opt_number(default = 0.0, min = 0.0, max = 1.0),
  samples                              = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
  set_seed                             = jaspNg::opt_bool(default = FALSE),
  seed                                 = jaspNg::opt_int(default = 1L),
  bf_robustness_plot_steps_prior_mean  = jaspNg::opt_int(default = 5L, min = 3L, max = 100L),
  bf_robustness_plot_steps_prior_sd    = jaspNg::opt_int(default = 5L, min = 3L, max = 100L),
  bf_robustness_plot_lower_prior_mean  = jaspNg::opt_number(default = -0.5),
  bf_robustness_plot_upper_prior_mean  = jaspNg::opt_number(default = 0.5),
  bf_robustness_plot_lower_prior_sd    = jaspNg::opt_number(default = 0.1, min = 1e-6),
  bf_robustness_plot_upper_prior_sd    = jaspNg::opt_number(default = 1.0, min = 1e-6)
)

.ss_ab_what_code <- function(nm) {
  switch(as.character(nm)[1L],
    logOddsRatio = "logor",
    oddsRatio    = "or",
    relativeRisk = "rrisk",
    absoluteRisk = "arisk",
    p1P2         = "p1p2",
    p1           = "p1",
    p2           = "p2",
    "logor"
  )
}

.ss_ab_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y1, n1, y2, n2, mu_psi, sigma_psi, prior_prob, nsamples, set_seed, seed) {
    ab_data <- list(
      y1 = as.integer(y1)[1L],
      n1 = as.integer(n1)[1L],
      y2 = as.integer(y2)[1L],
      n2 = as.integer(n2)[1L]
    )
    prior_par <- list(
      mu_psi     = as.numeric(mu_psi)[1L],
      sigma_psi  = as.numeric(sigma_psi)[1L],
      mu_beta    = 0.0,
      sigma_beta = 1.0
    )
    obj <- .ss_with_null_device(
      jaspNg::jasp_with_optional_seed(
        isTRUE(set_seed),
        as.integer(seed)[1L],
        abtest::ab_test(
          data       = ab_data,
          prior_par  = prior_par,
          prior_prob = prior_prob,
          posterior  = TRUE,
          nsamples   = as.integer(nsamples)[1L]
        )
      )
    )
    jaspNg::jasp_strip_model_env(obj)
  }

.ss_ab_post_curves_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(ab_obj, what) {
    ab_ns <- asNamespace("abtest")
    dprior_fn     <- get("dprior", envir = ab_ns)
    qprior_fn     <- get("qprior", envir = ab_ns)
    dposterior_fn <- get("dposterior", envir = ab_ns)
    qposterior_fn <- get("qposterior", envir = ab_ns)
    fitdist_fn    <- get("fitdist", envir = ab_ns)

    post_h1 <- ab_obj$post$H1
    if (is.null(post_h1)) post_h1 <- ab_obj$post[["H+"]] %||% ab_obj$post[["H-"]]

    if (identical(what, "p1p2")) {
      fit1 <- fitdist_fn(post_samples = post_h1, what = "p1")
      fit2 <- fitdist_fn(post_samples = post_h1, what = "p2")
      xx  <- seq(0.002, 0.998, length.out = 250L)
      pr1 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = "p1", hypothesis = "H1")
      pr2 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = "p2", hypothesis = "H1")
      po1 <- dposterior_fn(x = xx, what = "p1", hypothesis = "H1", fit = fit1)
      po2 <- dposterior_fn(x = xx, what = "p2", hypothesis = "H1", fit = fit2)
      return(list(xx = xx, pr1 = pr1, po1 = po1, pr2 = pr2, po2 = po2))
    }

    fit <- fitdist_fn(post_samples = post_h1, what = what)
    pr_rng <- qprior_fn(p = c(0.05, 0.95), prior_par = ab_obj$input$prior_par, what = what, hypothesis = "H1")
    if (what %in% c("or", "rrisk")) {
      po_rng <- qposterior_fn(p = c(0.002, 0.998), what = what, hypothesis = "H1", fit = fit)
      pr_lo  <- pr_rng[1L]
      if (!is.finite(pr_lo) || pr_lo <= 1e-4) pr_lo <- po_rng[1L]
      x_lo <- max(1e-3, min(c(pr_lo, po_rng[1L])))
      x_hi <- max(c(pr_rng[2L], po_rng[2L]))
      xx   <- seq(x_lo, x_hi, length.out = 260L)
    } else {
      po_rng <- qposterior_fn(p = c(0.001, 0.999), what = what, hypothesis = "H1", fit = fit)
      xlim   <- range(pretty(c(pr_rng, po_rng)))
      xx     <- seq(xlim[1L], xlim[2L], length.out = 260L)
    }
    pr_y  <- dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = what, hypothesis = "H1")
    po_y  <- dposterior_fn(x = xx, what = what, hypothesis = "H1", fit = fit)
    ci_lo <- qposterior_fn(p = 0.025, what = what, hypothesis = "H1", fit = fit)
    ci_hi <- qposterior_fn(p = 0.975, what = what, hypothesis = "H1", fit = fit)
    med   <- qposterior_fn(p = 0.5, what = what, hypothesis = "H1", fit = fit)
    list(xx = xx, pr_y = pr_y, po_y = po_y, ci_lo = ci_lo, ci_hi = ci_hi, med = med)
  }

.ss_ab_prior_curves_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mu_psi, sigma_psi, what) {
    ab_ns <- asNamespace("abtest")
    dprior_fn <- get("dprior", envir = ab_ns)
    qprior_fn <- get("qprior", envir = ab_ns)
    prior_par <- list(
      mu_psi     = as.numeric(mu_psi)[1L],
      sigma_psi  = as.numeric(sigma_psi)[1L],
      mu_beta    = 0.0,
      sigma_beta = 1.0
    )
    if (identical(what, "p1p2")) {
      xx  <- seq(0.002, 0.998, length.out = 250L)
      pr1 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "p1", hypothesis = "H1")
      pr2 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "p2", hypothesis = "H1")
      return(list(xx = xx, pr1 = pr1, pr2 = pr2))
    }
    if (identical(what, "logor")) {
      xx <- seq(prior_par$mu_psi - 3.5 * prior_par$sigma_psi,
                prior_par$mu_psi + 3.5 * prior_par$sigma_psi,
                length.out = 250L)
    } else if (identical(what, "or")) {
      lo <- max(1e-4, exp(prior_par$mu_psi - 2.5 * prior_par$sigma_psi))
      hi <- min(100.0, exp(prior_par$mu_psi + 2.5 * prior_par$sigma_psi))
      xx <- seq(lo, hi, length.out = 250L)
    } else if (what %in% c("p1", "p2")) {
      xx <- seq(0.002, 0.998, length.out = 250L)
    } else if (identical(what, "rrisk")) {
      pr_rng <- qprior_fn(p = c(0.02, 0.98), prior_par = prior_par, what = what, hypothesis = "H1")
      x_lo <- max(1e-3, if (is.finite(pr_rng[1L]) && pr_rng[1L] > 1e-4) pr_rng[1L] else 1e-3)
      x_hi <- max(pr_rng[2L], x_lo + 0.1)
      xx <- seq(x_lo, x_hi, length.out = 250L)
    } else {
      pr_rng <- qprior_fn(p = c(0.01, 0.99), prior_par = prior_par, what = what, hypothesis = "H1")
      xx <- seq(pr_rng[1L], pr_rng[2L], length.out = 250L)
    }
    pr_y <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = what, hypothesis = "H1")
    list(xx = xx, pr_y = pr_y)
  }

.ss_ab_seq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y1, n1, y2, n2, mu_psi, sigma_psi, prior_prob, nsamples, set_seed, seed) {
    seq_df <- jaspBayesNg::jb_ab_proportional_sequence(y1, n1, y2, n2, max_steps = 30L)
    if (nrow(seq_df) < 1L) return(list(step = numeric(0), prob = numeric(0), model = character(0)))
    prior_par <- list(
      mu_psi     = as.numeric(mu_psi)[1L],
      sigma_psi  = as.numeric(sigma_psi)[1L],
      mu_beta    = 0.0,
      sigma_beta = 1.0
    )
    ab_obj <- .ss_with_null_device(
      jaspNg::jasp_with_optional_seed(
        isTRUE(set_seed),
        as.integer(seed)[1L],
        abtest::ab_test(
          data       = seq_df,
          prior_par  = prior_par,
          prior_prob = prior_prob,
          posterior  = FALSE,
          nsamples   = as.integer(nsamples)[1L]
        )
      )
    )
    data_in <- ab_obj$input$data
    ntotal  <- length(data_in$n1)
    hyps    <- names(ab_obj$input$prior_prob)[ab_obj$input$prior_prob > 0]
    compute_seq <- get("compute_ab_seq", envir = asNamespace("abtest"))
    n_vec   <- as.numeric(data_in$n1 + data_in$n2)
    out     <- vector("list", ntotal)
    for (i in seq_len(ntotal)) {
      if ((i %% 8L) == 0L) jaspNg::jasp_check_cancelled()
      out[[i]] <- compute_seq(i, ab = ab_obj, data = data_in, ntotal = ntotal)
    }
    steps <- numeric(0)
    probs <- numeric(0)
    mods  <- character(0)
    for (h in hyps) {
      vals  <- c(as.numeric(ab_obj$input$prior_prob[[h]]),
                 vapply(out, function(o) as.numeric(o$post_prob[[h]]), numeric(1L)))
      steps <- c(steps, c(0.0, n_vec))
      probs <- c(probs, vals)
      mods  <- c(mods, rep(h, length(vals)))
    }
    list(step = steps, prob = probs, model = mods)
  }

.ss_ab_rob_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y1, n1, y2, n2, prior_prob, nsamples, mu_range, sigma_range, mu_steps, sigma_steps, set_seed, seed) {
    ab_data <- list(
      y1 = as.integer(y1)[1L],
      n1 = as.integer(n1)[1L],
      y2 = as.integer(y2)[1L],
      n2 = as.integer(n2)[1L]
    )
    .ss_with_null_device(
      jaspNg::jasp_with_optional_seed(
        isTRUE(set_seed),
        as.integer(seed)[1L],
        {
          mu_seq <- seq(mu_range[1L], mu_range[2L], length.out = as.integer(mu_steps))
          sg_seq <- seq(sigma_range[1L], sigma_range[2L], length.out = as.integer(sigma_steps))
          grid   <- expand.grid(mu_psi = mu_seq, sigma_psi = sg_seq, KEEP.OUT.ATTRS = FALSE)
          n_grid <- nrow(grid)
          lbf10  <- numeric(n_grid)
          lbfp0  <- numeric(n_grid)
          lbfm0  <- numeric(n_grid)
          for (r in seq_len(n_grid)) {
            jaspNg::jasp_check_cancelled()
            pp_i <- list(mu_psi = grid$mu_psi[r], sigma_psi = grid$sigma_psi[r],
                         mu_beta = 0.0, sigma_beta = 1.0)
            fit <- abtest::ab_test(
              data       = ab_data,
              prior_par  = pp_i,
              prior_prob = prior_prob,
              nsamples   = as.integer(nsamples)[1L],
              posterior  = FALSE
            )
            lbf10[r] <- as.numeric(fit$logbf[["bf10"]])
            lbfp0[r] <- as.numeric(fit$logbf[["bfplus0"]])
            lbfm0[r] <- as.numeric(fit$logbf[["bfminus0"]])
          }
          list(
            mu       = grid$mu_psi,
            sigma    = grid$sigma_psi,
            bf10     = lbf10,
            bfplus0  = lbfp0,
            bfminus0 = lbfm0
          )
        }
      )
    )
  }

#' Bayesian A/B Test from summary counts.
#' @export
SummaryStatsABTestBayesian <- jaspNg::jasp_analysis(
  "SummaryStatsABTestBayesian",
  options    = SummaryStatsABTestBayesianOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  if (opts$y1 > opts$n1 || opts$y2 > opts$n2) {
    report$callout("invalidCounts", "Successes cannot exceed sample size in either group.", level = "warning")
    return(report)
  }

  bf_type <- opts$bayes_factor_type
  bf_lbl  <- .ss_bf_header(bf_type, alternative = "twoSided")
  cols <- list(
    jaspNg::jasp_col("models", "Models", "string"),
    jaspNg::jasp_col("prior_prob", "P(M)", "number"),
    jaspNg::jasp_col("post_prob", "P(M|data)", "number"),
    jaspNg::jasp_col("bf", bf_lbl, "number")
  )

  if (opts$n1 == 0L || opts$n2 == 0L) {
    report$table("abTestBayesianTable", "Bayesian A/B Test", columns = cols, rows = list())
    return(report)
  }

  prior_prob <- tryCatch(
    jaspBayesNg::jb_normalize_ab_model_priors(
      prior_h1      = opts$prior_model_probability_two_sided,
      prior_h_plus  = opts$prior_model_probability_greater,
      prior_h_minus = opts$prior_model_probability_less,
      prior_h0      = opts$prior_model_probability_equal
    ),
    error = function(e) {
      report$callout("invalidPriors", conditionMessage(e), level = "warning")
      NULL
    }
  )
  if (is.null(prior_prob)) return(report)

  ab_obj <- .ss_ab_fit_step(
    y1         = opts$y1,
    n1         = opts$n1,
    y2         = opts$y2,
    n2         = opts$n2,
    mu_psi     = opts$normal_prior_mean,
    sigma_psi  = opts$normal_prior_sd,
    prior_prob = prior_prob,
    nsamples   = opts$samples,
    set_seed   = opts$set_seed,
    seed       = opts$seed
  )

  rows <- jaspBayesNg::jb_ab_test_rows(
    prior_probs        = prior_prob,
    post_probs         = ab_obj$post_prob,
    log_bfs            = ab_obj$logbf,
    bf_type            = bf_type,
    bayes_factor_order = opts$bayes_factor_order
  )
  report$table(
    id        = "abTestBayesianTable",
    title     = "Bayesian A/B Test",
    columns   = cols,
    rows      = rows,
    footnotes = jaspBayesNg::JB_AB_TEST_FOOTNOTE
  )

  if (isTRUE(opts$descriptives_table)) {
    desc_cols <- list(
      jaspNg::jasp_col("group", "", "string"),
      jaspNg::jasp_col("counts", "Counts", "int"),
      jaspNg::jasp_col("total", "Total", "int"),
      jaspNg::jasp_col("proportion", "Proportion", "number")
    )
    report$table(
      id      = "abTestBayesianDescriptivesTable",
      title   = "Descriptives",
      columns = desc_cols,
      rows    = jaspBayesNg::jb_ab_descriptives_rows(opts$y1, opts$n1, opts$y2, opts$n2)
    )
  }

  if (isTRUE(opts$prior_plot)) {
    what <- .ss_ab_what_code(opts$prior_plot_type)
    pr <- .ss_ab_prior_curves_step(opts$normal_prior_mean, opts$normal_prior_sd, what)
    if (identical(what, "p1p2")) {
      spec_pr <- jaspBayesNg::jb_plot_ab_p1p2(
        curves      = list(pr$pr1, pr$pr2),
        x_grid      = pr$xx,
        x_label     = "p1 & p2",
        width       = 480L,
        height      = 300L,
        curve_names = c("p1 Prior", "p2 Prior")
      )
    } else {
      spec_pr <- jaspBayesNg::jb_plot_ab_prior(
        x_grid  = pr$xx,
        y_grid  = pr$pr_y,
        x_label = jaspBayesNg::jb_ab_what_label(what),
        width   = 480L,
        height  = 300L
      )
    }
    report$plot(
      "priorPlot",
      sprintf("Prior (%s)", jaspBayesNg::jb_ab_what_label(what)),
      spec_pr,
      width = 480L, height = 300L
    )
  }

  if (isTRUE(opts$prior_posterior_plot)) {
    what <- .ss_ab_what_code(opts$prior_posterior_plot_type)
    curves <- .ss_ab_post_curves_step(ab_obj, what)
    if (identical(what, "p1p2")) {
      spec_pp <- jaspBayesNg::jb_plot_ab_p1p2(
        curves      = list(curves$pr1, curves$po1, curves$pr2, curves$po2),
        x_grid      = curves$xx,
        x_label     = "p1 & p2",
        width       = 480L,
        height      = 320L,
        curve_names = c("p1 Prior", "p1 Posterior", "p2 Prior", "p2 Posterior")
      )
    } else {
      null_x <- if (what %in% c("or", "rrisk")) 1.0 else 0.0
      spec_pp <- jaspBayesNg::jb_plot_ab_prior_posterior(
        x_grid             = curves$xx,
        prior_y            = curves$pr_y,
        post_y             = curves$po_y,
        ci                 = c(curves$ci_lo, curves$ci_hi),
        median_val         = curves$med,
        x_label            = jaspBayesNg::jb_ab_what_label(what),
        width              = 480L,
        height             = 320L,
        bf10               = as.numeric(ab_obj$bf[["bf10"]]),
        log_bf10           = as.numeric(ab_obj$logbf[["bf10"]]),
        bf_type            = .ss_bf_plot_mode(bf_type),
        null_x             = null_x,
        ci_level           = 0.95,
        show_pizza         = TRUE,
        show_savage_dickey = identical(what, "logor"),
        show_cri           = TRUE
      )
    }
    report$plot(
      "priorPosteriorPlot",
      sprintf("Prior and Posterior (%s)", jaspBayesNg::jb_ab_what_label(what)),
      spec_pp,
      width = 480L, height = 320L
    )
  }

  if (isTRUE(opts$bf_sequential_plot)) {
    seq_res <- .ss_ab_seq_step(
      opts$y1, opts$n1, opts$y2, opts$n2,
      opts$normal_prior_mean, opts$normal_prior_sd,
      prior_prob, opts$samples, opts$set_seed, opts$seed
    )
    if (length(seq_res$step) >= 2L) {
      spec_seq <- jaspBayesNg::jb_plot_ab_sequential(
        steps        = seq_res$step,
        prob_matrix  = seq_res$prob,
        model_names  = seq_res$model,
        width        = 480L,
        height       = 320L,
        x_label      = "Total n",
        y_label      = "Posterior Probability",
        legend_title = "Hypothesis"
      )
      report$plot("bfSequentialPlot", "Sequential Analysis", spec_seq, width = 480L, height = 320L)
    }
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    mu_rng <- sort(c(opts$bf_robustness_plot_lower_prior_mean, opts$bf_robustness_plot_upper_prior_mean))
    sg_rng <- sort(c(opts$bf_robustness_plot_lower_prior_sd, opts$bf_robustness_plot_upper_prior_sd))
    if (mu_rng[1L] >= mu_rng[2L] || sg_rng[1L] >= sg_rng[2L]) {
      report$callout("invalidRobBounds", "Robustness plot lower bounds must be strictly less than upper bounds.", level = "warning")
      return(report)
    }
    rob <- .ss_ab_rob_step(
      opts$y1, opts$n1, opts$y2, opts$n2,
      prior_prob, opts$samples,
      mu_rng, sg_rng,
      opts$bf_robustness_plot_steps_prior_mean,
      opts$bf_robustness_plot_steps_prior_sd,
      opts$set_seed, opts$seed
    )
    bftype <- opts$bf_robustness_plot_type
    bf_key <- switch(bftype,
      "BF10" = "bf10",    "BF01" = "bf10",
      "BF+0" = "bfplus0", "BF0+" = "bfplus0",
      "BF-0" = "bfminus0","BF0-" = "bfminus0"
    )
    invert  <- bftype %in% c("BF01", "BF0+", "BF0-")
    lbf_v   <- rob[[bf_key]]
    bf_vals <- if (invert) jaspBayesNg::jb_safe_exp(-lbf_v) else jaspBayesNg::jb_safe_exp(lbf_v)
    spec_rob <- jaspBayesNg::jb_plot_ab_robustness_heatmap(
      mu_grid    = rob$mu,
      sigma_grid = rob$sigma,
      bf_mat     = bf_vals,
      bf_label   = bftype,
      width      = 480L,
      height     = 360L
    )
    report$plot("bfRobustnessPlot", "Bayes Factor Robustness Check", spec_rob, width = 480L, height = 360L)
  }

  report
}
