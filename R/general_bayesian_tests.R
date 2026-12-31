# 10. General Bayesian Tests (`SummaryStatsGeneralBayesianTests`)
# Uses `bayesplay` (`0.9.3`) across all 6 likelihoods and 6 prior families with granular
# per-prior CAS caching (loop outside `jasp_step`) and theme-free clipped Vega-Lite v6 plots.

SummaryStatsGeneralPriorItemSchema <- jaspNg::jasp_options(
  name             = jaspNg::opt_string(default = ""),
  type             = jaspNg::opt_enum(c("normal", "t", "cauchy", "beta", "uniform", "spike"), default = "normal"),
  par_mean         = jaspNg::opt_any(default = "0"),
  par_location     = jaspNg::opt_any(default = "0"),
  par_scale        = jaspNg::opt_any(default = "1"),
  par_scale2       = jaspNg::opt_any(default = "1"),
  par_df           = jaspNg::opt_any(default = "2"),
  par_alpha        = jaspNg::opt_any(default = "1"),
  par_beta         = jaspNg::opt_any(default = "1"),
  par_a            = jaspNg::opt_any(default = "0"),
  par_b            = jaspNg::opt_any(default = "1"),
  truncation_lower = jaspNg::opt_any(default = "-Inf"),
  truncation_upper = jaspNg::opt_any(default = "Inf")
)

SummaryStatsGeneralBayesianTestsOptions <- jaspNg::jasp_options(
  likelihood               = jaspNg::opt_enum(
    c("normal", "t", "binomial", "nonCentralD", "nonCentralD2", "nonCentralT"),
    default = "normal"
  ),
  data_mean                = jaspNg::opt_any(default = "0"),
  data_t                   = jaspNg::opt_any(default = "0"),
  data_d                   = jaspNg::opt_any(default = "0"),
  data_sd                  = jaspNg::opt_any(default = "1"),
  data_df                  = jaspNg::opt_int(default = 25L, min = 1L),
  data_successes           = jaspNg::opt_int(default = 5L, min = 0L),
  data_observations        = jaspNg::opt_int(default = 10L, min = 1L),
  data_observations_group1 = jaspNg::opt_int(default = 10L, min = 1L),
  data_observations_group2 = jaspNg::opt_int(default = 10L, min = 1L),
  null_type                = jaspNg::opt_enum(c("spike", "normal", "t", "cauchy", "beta", "uniform"), default = "spike"),
  null_par_mean            = jaspNg::opt_any(default = "0"),
  null_par_location        = jaspNg::opt_any(default = "0"),
  null_par_scale           = jaspNg::opt_any(default = "1"),
  null_par_scale2          = jaspNg::opt_any(default = "1"),
  null_par_df              = jaspNg::opt_any(default = "2"),
  null_par_alpha           = jaspNg::opt_any(default = "1"),
  null_par_beta            = jaspNg::opt_any(default = "1"),
  null_par_a               = jaspNg::opt_any(default = "0"),
  null_par_b               = jaspNg::opt_any(default = "1"),
  null_truncation_lower    = jaspNg::opt_any(default = "-Inf"),
  null_truncation_upper    = jaspNg::opt_any(default = "Inf"),
  priors_alt               = jaspNg::opt_list(
    default     = list(list(type = "normal")),
    item_schema = SummaryStatsGeneralPriorItemSchema
  ),
  prior_plot               = jaspNg::opt_bool(default = FALSE),
  prediction_plot          = jaspNg::opt_bool(default = FALSE),
  prediction_plot_ratio    = jaspNg::opt_any(default = NULL),
  likelihood_plot          = jaspNg::opt_bool(default = FALSE),
  posterior_plot           = jaspNg::opt_bool(default = FALSE),
  posterior_plot_prior     = jaspNg::opt_bool(default = FALSE),
  bayes_factor_type        = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10")
)

.ss_gbt_build_likelihood <- function(lik_kind, lparams) {
  switch(lik_kind,
    normal       = bayesplay::likelihood(family = "normal",       mean = lparams$mean, sd = lparams$sd),
    t            = bayesplay::likelihood(family = "student_t",    mean = lparams$mean, sd = lparams$sd, df = lparams$df),
    binomial     = bayesplay::likelihood(family = "binomial",     successes = lparams$successes, trials = lparams$trials),
    nonCentralT  = bayesplay::likelihood(family = "noncentral_t", t = lparams$t, df = lparams$df),
    nonCentralD  = bayesplay::likelihood(family = "noncentral_d", d = lparams$d, n = lparams$n),
    nonCentralD2 = bayesplay::likelihood(family = "noncentral_d2", d = lparams$d, n1 = lparams$n1, n2 = lparams$n2),
    stop(sprintf("Unsupported likelihood: %s", lik_kind), call. = FALSE)
  )
}

.ss_gbt_build_prior <- function(ptype, pparams) {
  switch(ptype,
    normal  = bayesplay::prior(family = "normal",    mean = pparams$mean, sd = pparams$sd, range = c(pparams$lo, pparams$hi)),
    t       = bayesplay::prior(family = "student_t", mean = pparams$mean, sd = pparams$sd, df = pparams$df, range = c(pparams$lo, pparams$hi)),
    cauchy  = bayesplay::prior(family = "cauchy",    location = pparams$location, scale = pparams$scale, range = c(pparams$lo, pparams$hi)),
    beta    = bayesplay::prior(family = "beta",      alpha = pparams$alpha, beta = pparams$beta),
    uniform = bayesplay::prior(family = "uniform",   min = pparams$a, max = pparams$b),
    spike   = bayesplay::prior(family = "point",     point = pparams$point),
    stop(sprintf("Unsupported prior type: %s", ptype), call. = FALSE)
  )
}

.ss_gbt_resolve_prior <- function(raw_spec) {
  ptype <- as.character(raw_spec$type %||% "normal")[1L]
  pf <- function(v, d, nm) jaspNg::jasp_parse_formula_num(v, default = d, name = nm, allow_inf = TRUE)

  if (identical(ptype, "normal")) {
    p <- list(
      mean = pf(raw_spec$par_mean, 0.0, "parMean"),
      sd   = pf(raw_spec$par_scale, 1.0, "parScale"),
      lo   = pf(raw_spec$truncation_lower, -Inf, "truncationLower"),
      hi   = pf(raw_spec$truncation_upper, Inf, "truncationUpper")
    )
    if (!is.finite(p$sd) || p$sd <= 0.0) stop("Normal prior scale (\u03c3) must be positive.", call. = FALSE)
  } else if (identical(ptype, "t")) {
    p <- list(
      mean = pf(raw_spec$par_mean, 0.0, "parMean"),
      sd   = pf(raw_spec$par_scale, 1.0, "parScale"),
      df   = pf(raw_spec$par_df, 2.0, "parDf"),
      lo   = pf(raw_spec$truncation_lower, -Inf, "truncationLower"),
      hi   = pf(raw_spec$truncation_upper, Inf, "truncationUpper")
    )
    if (!is.finite(p$sd) || p$sd <= 0.0 || !is.finite(p$df) || p$df <= 0.0) {
      stop("Student-t prior scale and df must be positive.", call. = FALSE)
    }
  } else if (identical(ptype, "cauchy")) {
    p <- list(
      location = pf(raw_spec$par_location, 0.0, "parLocation"),
      scale    = pf(raw_spec$par_scale2, 1.0, "parScale2"),
      lo       = pf(raw_spec$truncation_lower, -Inf, "truncationLower"),
      hi       = pf(raw_spec$truncation_upper, Inf, "truncationUpper")
    )
    if (!is.finite(p$scale) || p$scale <= 0.0) stop("Cauchy prior scale (\u03b8) must be positive.", call. = FALSE)
  } else if (identical(ptype, "beta")) {
    p <- list(alpha = pf(raw_spec$par_alpha, 1.0, "parAlpha"), beta = pf(raw_spec$par_beta, 1.0, "parBeta"), lo = 0.0, hi = 1.0)
    if (!is.finite(p$alpha) || p$alpha <= 0.0 || !is.finite(p$beta) || p$beta <= 0.0) {
      stop("Beta prior parameters \u03b1 and \u03b2 must be positive.", call. = FALSE)
    }
  } else if (identical(ptype, "uniform")) {
    a <- pf(raw_spec$par_a, 0.0, "parA"); b <- pf(raw_spec$par_b, 1.0, "parB")
    if (!is.finite(a) || !is.finite(b) || b <= a) stop("Uniform prior bounds must be finite with b > a.", call. = FALSE)
    p <- list(a = a, b = b, lo = a, hi = b)
  } else {
    p <- list(point = pf(raw_spec$par_location, 0.0, "parLocation"))
    if (!is.finite(p$point)) stop("Spike location (x\u2080) must be finite.", call. = FALSE)
  }

  if (!identical(ptype, "spike") && p$hi <= p$lo) {
    stop("Prior upper truncation bound must exceed lower bound.", call. = FALSE)
  }
  list(type = ptype, params = p)
}

.ss_gbt_prior_label <- function(ptype, p) {
  base <- switch(ptype,
    normal  = sprintf("Normal(%s, %s)", .ss_fmt_num(p$mean), .ss_fmt_num(p$sd)),
    t       = sprintf("Student-t(%s, %s, %s)", .ss_fmt_num(p$mean), .ss_fmt_num(p$sd), .ss_fmt_num(p$df)),
    cauchy  = sprintf("Cauchy(%s, %s)", .ss_fmt_num(p$location), .ss_fmt_num(p$scale)),
    beta    = sprintf("Beta(%s, %s)", .ss_fmt_num(p$alpha), .ss_fmt_num(p$beta)),
    uniform = sprintf("Uniform(%s, %s)", .ss_fmt_num(p$a), .ss_fmt_num(p$b)),
    spike   = sprintf("Spike(%s)", .ss_fmt_num(p$point))
  )
  if (ptype %in% c("normal", "t", "cauchy") && (is.finite(p$lo) || is.finite(p$hi))) {
    return(sprintf("%s[%s,%s]", base, .ss_fmt_num(p$lo), .ss_fmt_num(p$hi)))
  }
  base
}

.ss_gbt_prior_range <- function(pr_obj, ptype, pparams, lik_kind) {
  if (identical(lik_kind, "binomial")) return(c(0.0, 1.0))
  rng <- tryCatch(as.numeric(pr_obj@plot$range), error = function(e) NULL)
  if (is.null(rng) || length(rng) != 2L || !all(is.finite(rng)) || rng[2L] <= rng[1L]) {
    rng <- switch(ptype,
      spike   = c(pparams$point - 0.5, pparams$point + 0.5),
      uniform = c(pparams$a, pparams$b),
      beta    = c(0.0, 1.0),
      c(-4.0, 4.0)
    )
  }
  if (ptype %in% c("normal", "t", "cauchy")) {
    if (is.finite(pparams$lo)) rng[1L] <- max(rng[1L], pparams$lo)
    if (is.finite(pparams$hi)) rng[2L] <- min(rng[2L], pparams$hi)
    if (rng[2L] <= rng[1L]) rng[2L] <- rng[1L] + 1.0
  }
  rng
}

# ── Granular Per-Prior CAS Steps (pure numeric outputs, zero S4 closures) ────

.ss_gbt_marginal_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(lik_kind, lparams, ptype, pparams) {
    jaspNg::jasp_with_sandbox_guards({
      lik <- .ss_gbt_build_likelihood(lik_kind, lparams)
      pr  <- .ss_gbt_build_prior(ptype, pparams)
      as.numeric(bayesplay::integral(lik * pr))[1L]
    })
  }

.ss_gbt_prior_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(lik_kind, ptype, pparams, n_points = 201L) {
    if (identical(ptype, "spike")) {
      dom <- if (identical(lik_kind, "binomial")) c(0.0, 1.0) else c(pparams$point - 0.5, pparams$point + 0.5)
      return(list(spike_x = as.numeric(pparams$point), x_domain = dom))
    }
    jaspNg::jasp_with_sandbox_guards({
      pr  <- .ss_gbt_build_prior(ptype, pparams)
      rng <- .ss_gbt_prior_range(pr, ptype, pparams, lik_kind)
      gx  <- seq(rng[1L], rng[2L], length.out = as.integer(n_points))
      ex  <- if (identical(ptype, "beta")) pmin(pmax(gx, 1e-6), 1.0 - 1e-6) else gx
      fn  <- pr@func
      list(x = gx, y = vapply(ex, function(v) as.numeric(fn(v))[1L], numeric(1L)), x_domain = rng)
    })
  }

.ss_gbt_lik_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(lik_kind, lparams, n_points = 201L) {
    jaspNg::jasp_with_sandbox_guards({
      lik <- .ss_gbt_build_likelihood(lik_kind, lparams)
      rng <- if (identical(lik_kind, "binomial")) c(0.0, 1.0) else as.numeric(lik@plot$range)
      if (length(rng) != 2L || !all(is.finite(rng)) || rng[2L] <= rng[1L]) rng <- c(-4.0, 4.0)
      gx <- seq(rng[1L], rng[2L], length.out = as.integer(n_points))
      fn <- lik@func
      list(x = gx, y = vapply(gx, function(v) as.numeric(fn(v))[1L], numeric(1L)), x_domain = rng)
    })
  }

.ss_gbt_posterior_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(lik_kind, lparams, ptype, pparams, n_points = 201L) {
    if (identical(ptype, "spike")) {
      dom <- if (identical(lik_kind, "binomial")) c(0.0, 1.0) else c(pparams$point - 0.5, pparams$point + 0.5)
      return(list(spike_x = as.numeric(pparams$point), x_domain = dom))
    }
    jaspNg::jasp_with_sandbox_guards({
      lik   <- .ss_gbt_build_likelihood(lik_kind, lparams)
      pr    <- .ss_gbt_build_prior(ptype, pparams)
      post  <- bayesplay::extract_posterior(lik * pr)
      rng   <- .ss_gbt_prior_range(pr, ptype, pparams, lik_kind)
      gx    <- seq(rng[1L], rng[2L], length.out = as.integer(n_points))
      ex    <- if (identical(ptype, "beta")) pmin(pmax(gx, 1e-6), 1.0 - 1e-6) else gx
      pr_fn <- pr@func
      po_fn <- post$posterior_function
      list(
        x           = gx,
        prior_y     = vapply(ex, function(v) as.numeric(pr_fn(v))[1L], numeric(1L)),
        posterior_y = vapply(ex, function(v) as.numeric(po_fn(v))[1L], numeric(1L)),
        x_domain    = rng
      )
    })
  }

.ss_gbt_prediction_curve_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(lik_kind, lparams, ptype, pparams) {
    jaspNg::jasp_with_sandbox_guards({
      lik   <- .ss_gbt_build_likelihood(lik_kind, lparams)
      pr    <- .ss_gbt_build_prior(ptype, pparams)
      pred  <- bayesplay::extract_predictions(pr * lik)
      pfn   <- pred$prediction_function
      obs   <- as.numeric(pred@likelihood_obj@observation)[1L]
      obs_y <- as.numeric(pfn(obs))[1L]

      if (identical(lik_kind, "binomial")) {
        n_tr <- as.integer(round(lparams$trials))
        xs   <- as.numeric(seq.int(0L, n_tr))
        ys   <- vapply(xs, function(k) {
          jaspNg::jasp_check_cancelled()
          as.numeric(pfn(k))[1L]
        }, numeric(1L))
        return(list(x = xs, y = ys, obs_x = obs, obs_y = obs_y, discrete = TRUE, x_domain = c(0.0, as.numeric(n_tr))))
      }

      get_rng_fn <- get0("get_max_range", envir = asNamespace("bayesplay"), inherits = FALSE)
      rng <- if (is.function(get_rng_fn)) tryCatch(as.numeric(get_rng_fn(pred)), error = function(e) NULL)
      if (is.null(rng) || length(rng) != 2L || !all(is.finite(rng)) || rng[2L] <= rng[1L]) {
        rng <- range(c(as.numeric(lik@plot$range), as.numeric(pr@plot$range), obs), na.rm = TRUE)
      }
      gx <- seq(rng[1L], rng[2L], length.out = 81L)
      ys <- numeric(length(gx))
      for (i in seq_along(gx)) {
        if ((i %% 16L) == 0L) jaspNg::jasp_check_cancelled()
        ys[i] <- as.numeric(pfn(gx[i]))[1L]
      }
      list(x = gx, y = ys, obs_x = obs, obs_y = obs_y, discrete = FALSE, x_domain = rng)
    })
  }

#' General Bayesian Tests powered by `bayesplay`.
#' @export
SummaryStatsGeneralBayesianTests <- jaspNg::jasp_analysis(
  "SummaryStatsGeneralBayesianTests",
  options    = SummaryStatsGeneralBayesianTestsOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  pf <- function(v, d, nm) jaspNg::jasp_parse_formula_num(v, default = d, name = nm, allow_inf = TRUE)
  spec <- tryCatch(
    {
      lk <- opts$likelihood
      lparams <- if (identical(lk, "normal")) {
        s <- pf(opts$data_sd, 1.0, "dataSd")
        if (!is.finite(s) || s <= 0.0) stop("Normal likelihood SE must be positive.", call. = FALSE)
        list(mean = pf(opts$data_mean, 0.0, "dataMean"), sd = s)
      } else if (identical(lk, "t")) {
        s <- pf(opts$data_sd, 1.0, "dataSd")
        if (!is.finite(s) || s <= 0.0) stop("Student-t likelihood SE must be positive.", call. = FALSE)
        list(mean = pf(opts$data_mean, 0.0, "dataMean"), sd = s, df = as.numeric(opts$data_df))
      } else if (identical(lk, "binomial")) {
        if (opts$data_successes > opts$data_observations) stop("Successes cannot exceed observations.", call. = FALSE)
        list(successes = as.numeric(opts$data_successes), trials = as.numeric(opts$data_observations))
      } else if (identical(lk, "nonCentralT")) {
        list(t = pf(opts$data_t, 0.0, "dataT"), df = as.numeric(opts$data_df))
      } else if (identical(lk, "nonCentralD")) {
        n_v <- as.numeric(opts$data_observations)
        if (n_v < 2.0) stop("Observations (n) must be at least 2 for non-central d.", call. = FALSE)
        list(d = pf(opts$data_d, 0.0, "dataD"), n = n_v)
      } else {
        n1_v <- as.numeric(opts$data_observations_group1)
        n2_v <- as.numeric(opts$data_observations_group2)
        if (n1_v < 1.0 || n2_v < 1.0 || (n1_v + n2_v) < 3.0) {
          stop("Group sample sizes must sum to at least 3 for non-central d2.", call. = FALSE)
        }
        list(d = pf(opts$data_d, 0.0, "dataD"), n1 = n1_v, n2 = n2_v)
      }

      null_spec <- .ss_gbt_resolve_prior(list(
        type             = opts$null_type,
        par_mean         = opts$null_par_mean,
        par_location     = opts$null_par_location,
        par_scale        = opts$null_par_scale,
        par_scale2       = opts$null_par_scale2,
        par_df           = opts$null_par_df,
        par_alpha        = opts$null_par_alpha,
        par_beta         = opts$null_par_beta,
        par_a            = opts$null_par_a,
        par_b            = opts$null_par_b,
        truncation_lower = opts$null_truncation_lower,
        truncation_upper = opts$null_truncation_upper
      ))
      alt_specs <- lapply(opts$priors_alt, .ss_gbt_resolve_prior)
      list(lk = lk, lparams = lparams, null_spec = null_spec, alt_specs = alt_specs)
    },
    error = function(e) {
      report$callout("invalidSpec", sprintf("Invalid specification: %s", conditionMessage(e)), level = "warning")
      NULL
    }
  )
  if (is.null(spec)) return(report)

  lk        <- spec$lk
  lparams   <- spec$lparams
  null_spec <- spec$null_spec
  alt_specs <- spec$alt_specs
  null_lbl  <- .ss_gbt_prior_label(null_spec$type, null_spec$params)

  m0 <- tryCatch(
    .ss_gbt_marginal_step(lk, lparams, null_spec$type, null_spec$params),
    error = function(e) {
      report$callout("marginalNullError", sprintf("Null model integration failed: %s", conditionMessage(e)), level = "warning")
      NULL
    }
  )
  if (is.null(m0)) return(report)

  bf_title <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type, alternative = "twoSided")
  rows <- vector("list", length(alt_specs))
  for (i in seq_along(alt_specs)) {
    jaspNg::jasp_check_cancelled()
    aspec <- alt_specs[[i]]
    # Loop outside step: each alternative prior has its own independent CAS entry
    m1 <- tryCatch(.ss_gbt_marginal_step(lk, lparams, aspec$type, aspec$params), error = function(e) NA_real_)
    bf_d <- if (is.finite(m0) && m0 > 0.0 && is.finite(m1) && m1 >= 0.0) {
      jaspBayesNg::jb_recode_bf(m1 / m0, opts$bayes_factor_type)
    } else {
      NaN
    }
    rows[[i]] <- list(prior = .ss_gbt_prior_label(aspec$type, aspec$params), bf = bf_d)
  }

  notes <- c(
    sprintf("Compared to %s.", null_lbl),
    if (identical(lk, "normal")) "The variance parameter of the normal distribution is assumed to be known.",
    .SS_CITATIONS[["Dienes2014"]]
  )

  report$table(
    id        = "summaryTable",
    title     = "Model Summary",
    columns   = list(
      jaspNg::jasp_col("prior", "Prior", "string"),
      jaspNg::jasp_col("bf", bf_title, "number")
    ),
    rows      = rows,
    footnotes = notes
  )

  all_priors <- c(
    list(list(spec = null_spec, id_tag = "NullPlot", title_tag = sprintf("Null hypothesis (%s)", null_lbl))),
    lapply(seq_along(alt_specs), function(i) {
      list(
        spec      = alt_specs[[i]],
        id_tag    = sprintf("AltPlot%d", i),
        title_tag = .ss_gbt_prior_label(alt_specs[[i]]$type, alt_specs[[i]]$params)
      )
    })
  )

  if (isTRUE(opts$prior_plot)) {
    for (entry in all_priors) {
      pc <- .ss_gbt_prior_curve_step(lk, entry$spec$type, entry$spec$params)
      ch <- .ss_plot_curve_or_spike(
        x = pc$x, y = pc$y, spike_x = pc$spike_x,
        x_label = "\u03b8", y_label = "P(\u03b8)", x_domain = pc$x_domain
      )
      report$plot(paste0("priorsPlot/prior", entry$id_tag), sprintf("Prior: %s", entry$title_tag), ch, width = 450L, height = 300L)
    }
  }

  if (isTRUE(opts$prediction_plot)) {
    for (entry in all_priors) {
      pred <- .ss_gbt_prediction_curve_step(lk, lparams, entry$spec$type, entry$spec$params)
      ch <- .ss_plot_curve_or_spike(
        x = pred$x, y = pred$y, x_label = "Outcome", y_label = "Marginal probability",
        discrete_points = isTRUE(pred$discrete), highlight_xy = c(pred$obs_x, pred$obs_y), x_domain = pred$x_domain
      )
      report$plot(
        paste0("predictionsPlot/predictions", entry$id_tag),
        sprintf("Prior Prediction: %s", entry$title_tag),
        ch,
        width = 450L, height = 300L
      )
    }
  }

  if (isTRUE(opts$likelihood_plot)) {
    lc <- .ss_gbt_lik_curve_step(lk, lparams)
    report$plot(
      "likelihoodPlot", "Likelihood",
      .ss_plot_curve_or_spike(x = lc$x, y = lc$y, x_label = "\u03b8", y_label = "P(Outcome)", x_domain = lc$x_domain),
      width = 450L, height = 300L
    )
  }

  if (isTRUE(opts$posterior_plot)) {
    for (entry in all_priors) {
      po <- .ss_gbt_posterior_curve_step(lk, lparams, entry$spec$type, entry$spec$params)
      ch <- .ss_plot_curve_or_spike(
        x        = po$x,
        y        = po$posterior_y,
        spike_x  = po$spike_x,
        prior_x  = if (isTRUE(opts$posterior_plot_prior) && is.null(po$spike_x)) po$x else NULL,
        prior_y  = if (isTRUE(opts$posterior_plot_prior) && is.null(po$spike_x)) po$prior_y else NULL,
        x_label  = "\u03b8",
        y_label  = if (!is.null(po$spike_x)) "Probability" else "P(\u03b8 | Data)",
        x_domain = po$x_domain
      )
      report$plot(
        paste0("posteriorsPlot/posterior", entry$id_tag),
        sprintf("Posterior: %s", entry$title_tag),
        ch,
        width = 450L, height = 300L
      )
    }
  }

  report
}
