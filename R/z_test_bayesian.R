# 9. Bayesian Z-Test from Summary Statistics (`SummaryStatsBayesianZTest`)

SummaryStatsBayesianZTestOptions <- jaspNg::jasp_options(
  data_type                               = jaspNg::opt_enum(c("esAndSe", "esAndCi", "esAndCiLog", "esAndN"), default = "esAndSe"),
  data_es                                 = jaspNg::opt_any(default = "0"),
  data_se                                 = jaspNg::opt_any(default = "1"),
  data_sd                                 = jaspNg::opt_any(default = "1"),
  data_n                                  = jaspNg::opt_any(default = "1"),
  data_l_ci                               = jaspNg::opt_any(default = "-1.96", alias = "dataLCi"),
  data_u_ci                               = jaspNg::opt_any(default = "1.96", alias = "dataUCi"),
  alternative                             = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  prior_mean                              = jaspNg::opt_any(default = "0"),
  prior_sd                                = jaspNg::opt_any(default = "1"),
  bayes_factor_type                       = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  default_bf                              = jaspNg::opt_bool(default = FALSE),
  default_bf_type                         = jaspNg::opt_enum(c("select", "cohensD", "logOr", "logHr", "custom"), default = "select"),
  default_bf_sd                           = jaspNg::opt_number(default = 1.0, min = 0.0),
  prior_posterior_plot                    = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_info    = jaspNg::opt_bool(default = TRUE),
  bf_robustness_plot                      = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_prior_mean_min       = jaspNg::opt_number(default = -1.0),
  bf_robustness_plot_prior_mean_max       = jaspNg::opt_number(default = 1.0),
  bf_robustness_plot_prior_sd_min         = jaspNg::opt_number(default = 0.0, min = 0.0),
  bf_robustness_plot_prior_sd_max         = jaspNg::opt_number(default = 1.0, min = 0.0),
  bf_robustness_plot_prior_contour        = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_prior_contour_values = jaspNg::opt_string(default = "1/100, 1/30, 1/10, 1/3, 1, 3, 10, 30, 100")
)

.ss_parse_formula_list <- function(expr) {
  s <- jaspNg::jasp_unwrap_scalar(expr)
  if (is.null(s) || !nzchar(trimws(as.character(s)[1L]))) {
    stop("Bayes factor contours breaks could not be parsed into numbers.", call. = FALSE)
  }
  parts <- trimws(strsplit(as.character(s)[1L], ",", fixed = TRUE)[[1L]])
  if (length(parts) == 0L || any(!nzchar(parts))) {
    stop("Bayes factor contours breaks could not be parsed into numbers.", call. = FALSE)
  }
  vapply(parts, function(p) {
    vals <- jaspNg::jasp_eval_formula(p)
    if (length(vals) != 1L || !is.finite(vals[1L])) {
      stop(sprintf("Bayes factor contours breaks could not be parsed into numbers: '%s'.", p), call. = FALSE)
    }
    as.numeric(vals[1L])
  }, numeric(1L), USE.NAMES = FALSE)
}

.ss_ztest_log_bf10 <- function(x, se, mu, sigma, alternative = "twoSided") {
  if (!is.finite(se) || se <= 0.0 || !is.finite(sigma) || sigma < 0.0) return(NaN)
  if (sigma == 0.0) {
    return(0.5 * ((x / se)^2 - ((x - mu) / se)^2))
  }
  var_tot    <- se^2 + sigma^2
  log_bf_unc <- stats::dnorm(x, mean = mu, sd = sqrt(var_tot), log = TRUE) -
                stats::dnorm(x, mean = 0.0, sd = se, log = TRUE)
  if (identical(alternative, "twoSided")) return(as.numeric(log_bf_unc))
  post_sd   <- sqrt((se^2 * sigma^2) / var_tot)
  post_mean <- (mu * se^2 + x * sigma^2) / var_tot
  sgn       <- if (identical(alternative, "greater")) 1.0 else if (identical(alternative, "less")) -1.0 else return(NaN)
  as.numeric(log_bf_unc + stats::pnorm(sgn * post_mean / post_sd, log.p = TRUE) - stats::pnorm(sgn * mu / sigma, log.p = TRUE))
}

.ss_ztest_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(es, se, mu, sigma, alternative, default_sd) {
    lbf  <- .ss_ztest_log_bf10(es, se, mu, sigma, alternative)
    lmax <- 0.5 * (es / se)^2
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
      z_pr <- stats::pnorm(0.0, mean = mu, sd = sigma, lower.tail = FALSE)
      z_po <- stats::pnorm(0.0, mean = post_mean, sd = post_sd, lower.tail = FALSE)
      c0   <- stats::pnorm(0.0, mean = post_mean, sd = post_sd)
    } else if (identical(alternative, "less")) {
      lo   <- min(mu - 3.0 * sigma, post_mean - 3.5 * post_sd, -0.5)
      hi   <- 0.0
      z_pr <- stats::pnorm(0.0, mean = mu, sd = sigma, lower.tail = TRUE)
      z_po <- stats::pnorm(0.0, mean = post_mean, sd = post_sd, lower.tail = TRUE)
      c0   <- 0.0
    } else {
      lo   <- min(mu - 3.0 * sigma, post_mean - 3.5 * post_sd)
      hi   <- max(mu + 3.0 * sigma, post_mean + 3.5 * post_sd)
      z_pr <- 1.0
      z_po <- 1.0
      c0   <- 0.0
    }

    grid <- seq(lo, hi, length.out = as.integer(n_points))
    qs   <- stats::qnorm(c0 + z_po * c(0.025, 0.5, 0.975), mean = post_mean, sd = post_sd)
    y_pr <- if (z_pr > 0.0) stats::dnorm(grid, mean = mu, sd = sigma) / z_pr else rep(0.0, length(grid))
    y_po <- if (z_po > 0.0) stats::dnorm(grid, mean = post_mean, sd = post_sd) / z_po else rep(0.0, length(grid))
    p0   <- if (z_pr > 0.0) stats::dnorm(0.0, mean = mu, sd = sigma) / z_pr else NaN
    q0   <- if (z_po > 0.0) stats::dnorm(0.0, mean = post_mean, sd = post_sd) / z_po else NaN

    if (isTRUE(is_log)) {
      eg   <- exp(pmin(pmax(grid, -20.0), 20.0))
      grid <- eg; y_pr <- y_pr / eg; y_po <- y_po / eg
      qs   <- jaspBayesNg::jb_safe_exp(qs)
    }

    list(
      x                 = grid,
      prior_density     = y_pr,
      posterior_density = y_po,
      null_x            = if (isTRUE(is_log)) 1.0 else 0.0,
      prior_at_null     = p0,
      posterior_at_null = q0,
      median            = qs[2L],
      ci_lower          = qs[1L],
      ci_upper          = qs[3L]
    )
  }

.ss_ztest_rob_grid_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(es, se, alternative, mu_min, mu_max, sd_min, sd_max, bf_min, bf_max, n_grid = 40L) {
    mu_vals <- seq(as.numeric(mu_min), as.numeric(mu_max), length.out = as.integer(n_grid))
    sd_raw  <- seq(as.numeric(sd_min), as.numeric(sd_max), length.out = as.integer(n_grid))
    sd_vals <- sd_raw[sd_raw > 0.001]
    if (length(sd_vals) == 0L) sd_vals <- max(as.numeric(sd_max), 0.01)

    lo_log <- log(max(as.numeric(bf_min), 1e-12))
    hi_log <- log(max(as.numeric(bf_max), 1e-12))
    grid   <- expand.grid(sd = sd_vals, mu = mu_vals, KEEP.OUT.ATTRS = FALSE)
    l10    <- numeric(nrow(grid))
    for (idx in seq_len(nrow(grid))) {
      if ((idx %% 64L) == 0L) jaspNg::jasp_check_cancelled()
      lbf      <- .ss_ztest_log_bf10(es, se, grid$mu[idx], grid$sd[idx], alternative)
      lbf_c    <- if (is.finite(lbf)) min(max(lbf, lo_log), hi_log) else 0.0
      l10[idx] <- lbf_c / log(10.0)
    }
    grid$log10_bf10 <- l10
    grid
  }

.ss_ztest_plot_robustness <- function(grid, is_log, contour_levels, width = 480L, height = 340L) {
  y_label <- if (isTRUE(is_log)) "exp(Prior mean)" else "Prior mean"
  z_label <- "log\u2081\u2080(BF\u2081\u2080)"

  base_spec <- jaspGraphsNg::jg_contour_plot(
    grid_df      = grid,
    x            = "sd",
    y            = "mu",
    z            = "log10_bf10",
    x_label      = "Prior standard deviation",
    y_label      = y_label,
    z_label      = z_label,
    levels       = NULL,
    show_heatmap = TRUE,
    show_lines   = FALSE,
    show_labels  = FALSE,
    color_scheme = "redblue",
    width        = width,
    height       = height
  )

  zv <- as.numeric(grid$log10_bf10)
  ok <- is.finite(zv)
  eff_levels <- as.numeric(contour_levels)
  eff_levels <- eff_levels[is.finite(eff_levels)]
  ux <- sort(unique(as.numeric(grid$sd)))
  uy <- sort(unique(as.numeric(grid$mu)))

  if (length(eff_levels) == 0L || length(ux) < 2L || length(uy) < 2L ||
      !any(ok) || max(zv[ok]) <= min(zv[ok])) {
    return(base_spec)
  }

  z_min <- min(zv[ok])
  z_max <- max(zv[ok])
  z_span <- z_max - z_min
  z_mat <- matrix(NA_real_, nrow = length(ux), ncol = length(uy))
  ix <- match(as.numeric(grid$sd), ux)
  iy <- match(as.numeric(grid$mu), uy)
  for (k in seq_len(nrow(grid))) {
    z_mat[ix[k], iy[k]] <- zv[k]
  }

  cl <- local({
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    grDevices::contourLines(x = ux, y = uy, z = z_mat, levels = eff_levels)
  })
  if (length(cl) == 0L) return(base_spec)

  x_span <- max(max(ux) - min(ux), 1e-12)
  y_span <- max(max(uy) - min(uy), 1e-12)
  line_parts <- vector("list", length(cl))
  best_lbl <- list()
  best_len <- numeric(0)

  for (k in seq_along(cl)) {
    ck <- cl[[k]]
    cx <- as.numeric(ck$x)
    cy <- as.numeric(ck$y)
    lv <- as.numeric(ck$level)[1L]
    lv_txt <- sprintf("%.3g", lv)
    line_parts[[k]] <- data.frame(
      path_id = rep(paste0("c", k), length(cx)),
      order   = seq_along(cx),
      x       = cx,
      y       = cy,
      level   = rep(lv, length(cx)),
      label   = rep(lv_txt, length(cx)),
      stringsAsFactors = FALSE
    )
    if (length(cx) >= 2L) {
      arc_len <- sum(sqrt(((diff(cx) / x_span)^2) + ((diff(cy) / y_span)^2)))
      prev <- if (lv_txt %in% names(best_len)) best_len[[lv_txt]] else -1.0
      if (arc_len > prev) {
        best_len[[lv_txt]] <- arc_len
        mid_i <- max(1L, as.integer(ceiling(length(cx) / 2L)))
        best_lbl[[lv_txt]] <- data.frame(
          x = cx[mid_i], y = cy[mid_i], level = lv, label = lv_txt,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  line_df <- do.call(rbind, line_parts)
  lbl_df  <- if (length(best_lbl) > 0L) do.call(rbind, unname(best_lbl)) else NULL

  is_light_bg <- function(lv_vec) {
    t_v <- if (z_span > 0.0) (lv_vec - z_min) / z_span else rep(0.5, length(lv_vec))
    (t_v >= 0.22) & (t_v <= 0.78)
  }

  x_scale <- base_spec$encoding$x$scale
  y_scale <- base_spec$encoding$y$scale
  x_enc_c <- jaspGraphsNg::vl_q("x", title = "Prior standard deviation", scale = x_scale)
  y_enc_c <- jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale)

  base_layer <- base_spec
  base_layer$width <- NULL
  base_layer$height <- NULL
  layers <- list(base_layer)

  line_light <- is_light_bg(line_df$level)
  for (cfg in list(
    list(mask = line_light,  col = "#111827", op = 0.80),
    list(mask = !line_light, col = "#ffffff", op = 0.88)
  )) {
    if (any(cfg$mask)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(line_df[cfg$mask, , drop = FALSE]) |>
        jaspGraphsNg::vl_mark_line(
          strokeWidth = 1.3,
          strokeDash  = c(5, 3),
          opacity     = cfg$op,
          color       = cfg$col,
          clip        = TRUE
        ) |>
        jaspGraphsNg::vl_encode(
          x       = x_enc_c,
          y       = y_enc_c,
          detail  = jaspGraphsNg::vl_n("path_id"),
          order   = jaspGraphsNg::vl_q("order"),
          tooltip = list(jaspGraphsNg::vl_tooltip("level:Q", format = ".4g", title = z_label))
        )
    }
  }

  if (!is.null(lbl_df) && nrow(lbl_df) > 0L) {
    lbl_light <- is_light_bg(lbl_df$level)
    for (cfg in list(
      list(mask = lbl_light,  fg = "#111827", halo = "#ffffff", hop = 0.92),
      list(mask = !lbl_light, fg = "#ffffff", halo = "#0f172a", hop = 0.85)
    )) {
      if (any(cfg$mask)) {
        sub_l <- lbl_df[cfg$mask, , drop = FALSE]
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sub_l) |>
          jaspGraphsNg::vl_mark_text(
            fontSize   = 9.5,
            fontWeight = "bold",
            color      = cfg$halo,
            stroke     = cfg$halo,
            strokeWidth = 3.0,
            strokeJoin = "round",
            opacity    = cfg$hop,
            dy         = -4,
            clip       = TRUE
          ) |>
          jaspGraphsNg::vl_encode(x = x_enc_c, y = y_enc_c, text = jaspGraphsNg::vl_text("label"))
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sub_l) |>
          jaspGraphsNg::vl_mark_text(
            fontSize   = 9.5,
            fontWeight = "bold",
            color      = cfg$fg,
            dy         = -4,
            clip       = TRUE
          ) |>
          jaspGraphsNg::vl_encode(x = x_enc_c, y = y_enc_c, text = jaspGraphsNg::vl_text("label"))
      }
    }
  }

  jaspGraphsNg::vl_layer(layers) |>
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

  pf <- function(v, d, nm) jaspNg::jasp_parse_formula_num(v, default = d, name = nm, allow_inf = TRUE)
  parsed <- tryCatch(
    {
      mu     <- pf(opts$prior_mean, 0.0, "priorMean")
      sigma  <- pf(opts$prior_sd, 1.0, "priorSd")
      raw_es <- pf(opts$data_es, 0.0, "dataEs")
      dt     <- opts$data_type
      if (identical(dt, "esAndSe")) {
        es <- raw_es; se <- pf(opts$data_se, 1.0, "dataSe")
      } else if (identical(dt, "esAndCi")) {
        lci <- pf(opts$data_l_ci, -1.96, "dataLCi")
        uci <- pf(opts$data_u_ci,  1.96, "dataUCi")
        es  <- raw_es; se <- (uci - lci) / (2.0 * stats::qnorm(0.975))
      } else if (identical(dt, "esAndCiLog")) {
        lci <- pf(opts$data_l_ci, exp(-1.96), "dataLCi")
        uci <- pf(opts$data_u_ci, exp( 1.96), "dataUCi")
        if (raw_es <= 0.0 || lci <= 0.0 || uci <= 0.0) {
          stop("Effect size and CI bounds must be positive for log scale.", call. = FALSE)
        }
        es <- log(raw_es); se <- (log(uci) - log(lci)) / (2.0 * stats::qnorm(0.975))
      } else {
        sd_v <- pf(opts$data_sd, 1.0, "dataSd")
        n_v  <- pf(opts$data_n, 1.0, "dataN")
        if (n_v <= 0.0) stop("Sample size N must be positive.", call. = FALSE)
        es <- raw_es; se <- sd_v / sqrt(n_v)
      }
      list(es = es, se = se, mu = mu, sigma = sigma)
    },
    error = function(e) {
      report$callout("formulaError", conditionMessage(e), level = "warning")
      NULL
    }
  )
  if (is.null(parsed)) return(report)

  es <- parsed$es; se <- parsed$se; mu <- parsed$mu; sigma <- parsed$sigma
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
  }

  fit      <- .ss_ztest_fit_step(es, se, mu, sigma, opts$alternative, default_sd)
  bf_title <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type, alternative = "twoSided")

  cols <- list(
    jaspNg::jasp_col("es", "Effect size", "number"),
    jaspNg::jasp_col("se", "Standard error", "number"),
    jaspNg::jasp_col("bf", bf_title, "number"),
    jaspNg::jasp_col("maxBf", sprintf("Max %s", bf_title), "number")
  )
  row <- list(
    es    = fit$es,
    se    = fit$se,
    bf    = jaspBayesNg::jb_recode_bf(fit$bf10, opts$bayes_factor_type, log_bf10 = fit$log_bf10),
    maxBf = jaspBayesNg::jb_recode_bf(fit$max_bf, opts$bayes_factor_type, log_bf10 = fit$log_max_bf)
  )

  notes <- character(0)
  if (show_default && !is.null(default_sd)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("defBf", sprintf("Default %s", bf_title), "number")
    row$defBf <- jaspBayesNg::jb_recode_bf(fit$def_bf, opts$bayes_factor_type, log_bf10 = fit$log_def_bf)
    lbl <- switch(opts$default_bf_type, cohensD = "Cohen's d", logOr = "log(OR)", logHr = "log(HR)", custom = "custom")
    notes <- c(notes, sprintf(
      "The default Bayes factor is based on unit information prior corresponding to a %s effect size, a normal distribution with mean = 0 and sd = %s.",
      lbl, .ss_fmt_num(default_sd)
    ))
  }
  notes <- c(notes, paste(.SS_CITATIONS[c("BartosEtAl2022", "Dienes2014", "SpiegelhalterEtAl2004")], collapse = " "))

  report$table(id = "summaryTable", title = "Model Summary", columns = cols, rows = list(row), footnotes = notes)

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
        hypothesis        = jaspBayesNg::jb_normalize_hypothesis(opts$alternative),
        bf_type           = opts$bayes_factor_type,
        show_info         = opts$prior_posterior_plot_additional_info,
        width             = 480L,
        height            = 300L
      )
      report$plot("priorPosteriorPlot", "Prior and Posterior", spec_pp, width = 480L, height = 300L)
    }
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    show_contours <- isTRUE(opts$bf_robustness_plot_prior_contour)
    breaks <- if (show_contours) {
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
    mu_rng <- sort(c(opts$bf_robustness_plot_prior_mean_min, opts$bf_robustness_plot_prior_mean_max))
    sd_rng <- sort(c(opts$bf_robustness_plot_prior_sd_min, opts$bf_robustness_plot_prior_sd_max))
    grid   <- .ss_ztest_rob_grid_step(es, se, opts$alternative, mu_rng[1L], mu_rng[2L], sd_rng[1L], sd_rng[2L], bf_lo, bf_hi)
    spec_rob <- .ss_ztest_plot_robustness(
      grid           = grid,
      is_log         = is_log,
      contour_levels = log10(breaks),
      width          = 480L,
      height         = 340L
    )
    report$plot("robustnessPlot", "Bayes Factor Robustness Plot", spec_rob, width = 480L, height = 340L)
  }

  report
}
