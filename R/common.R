# Shared helpers, citations, BF formatting, formula parsing, and Vega-Lite v6 plot builders
# for `jaspSummaryStatisticsNg`.

`%||%` <- function(a, b) if (is.null(a)) b else a

.SS_CITATIONS <- c(
  GronauEtAl2017        = "Gronau, Q. F., Ly, A., & Wagenmakers, E.-J. (2017). Informed Bayesian T-Tests. The American Statistician.",
  Haldane1932           = "Haldane, J. B. S. (1932). A note on inverse probability. Mathematical Proceedings of the Cambridge Philosophical Society, 28, 55-61.",
  Jeffreys1961          = "Jeffreys, H. (1961). Theory of Probability. Oxford, Oxford University Press.",
  LiangEtAl2008         = "Liang, F., Paulo, R., Molina, G., Clyde, M. A., & Berger, J. O. (2008). Mixtures of g-priors for Bayesian Variable Selection. Journal of the American Statistical Association, 103, 410-423.",
  LyEtAl2016            = "Ly, A., Verhagen, A. J., & Wagenmakers, E.-J. (2016). Harold Jeffreys's Default Bayes Factor Hypothesis Tests: Explanation, Extension, and Application in Psychology. Journal of Mathematical Psychology, 72, 19-32.",
  LyEtAl2018            = "Ly, A., Marsman, M., & Wagenmakers, E.-J. (2018). Analytic Posteriors for Pearson's Correlation Coefficient. Statistica Neerlandica, 72(1), 4-13.",
  MoreyRouder2015       = "Morey, R. D., & Rouder, J. N. (2015). BayesFactor (Version 0.9.11-3) [Computer software].",
  OHaganForster2004     = "O'Hagan, A., & Forster, J. (2004). Kendall's advanced theory of statistics vol. 2B: Bayesian inference (2nd ed.). London: Arnold.",
  RouderEtAl2009        = "Rouder, J. N., Speckman, P. L., Sun, D., Morey, R. D., & Iverson, G. (2009). Bayesian t tests for accepting and rejecting the null hypothesis. Psychonomic Bulletin & Review, 16, 225-237.",
  RouderMorey2012       = "Rouder, J. N., & Morey, R. D. (2012). Default Bayes factors for model selection in regression. Multivariate Behavioral Research, 47, 877-903.",
  vanDoornEtAl2018      = "van Doorn, J. B., Ly, A., Marsman, M., & Wagenmakers, E.-J. (2018). Bayesian Inference for Kendall's Rank Correlation Coefficient. The American Statistician, 72(4), 303-308.",
  Dienes2014            = "Dienes, Z. (2014). Using Bayes to get the most out of non-significant results. Frontiers in Psychology, 5, 781.",
  BartosEtAl2022        = "Barto\u0161, F., Pawel, S., & Wagenmakers, E.-J. (2022). When Evidence and Significance Collide. arXiv Preprint.",
  SpiegelhalterEtAl2004 = "Spiegelhalter, D. J., Abrams, K. R., & Myles, J. P. (2004). Bayesian approaches to clinical trials and health-care evaluation. John Wiley & Sons."
)

.ss_norm_alt <- function(alt) {
  jaspBayesNg::jb_normalize_hypothesis(alt)
}

.ss_bf_header <- function(bf_type = "BF10", alternative = "twoSided") {
  jaspBayesNg::jb_bf_header(bf_type = bf_type, alternative = alternative)
}

.ss_recode_bf <- function(bf10 = NA_real_, bf_type = "BF10", log_bf10 = NULL) {
  jaspBayesNg::jb_recode_bf(bf10 = bf10, bf_type = bf_type, log_bf10 = log_bf10)
}

.ss_bf_plot_mode <- function(bf_type) {
  if (identical(as.character(bf_type)[1L], "BF01")) "BF01" else "BF10"
}

.ss_with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

.ss_make_footnotes <- function(texts) {
  clean <- character(0)
  for (t in texts) {
    if (!is.null(t) && length(t) >= 1L && !is.na(t[1L]) && nzchar(trimws(as.character(t[1L])))) {
      clean <- c(clean, as.character(t[1L]))
    }
  }
  if (length(clean) == 0L) return(NULL)
  clean
}

.ss_parse_formula <- function(val, default = NA_real_, name = "value", allow_inf = FALSE) {
  jaspNg::jasp_parse_formula_num(val, default = default, name = name, allow_inf = isTRUE(allow_inf))
}

.ss_raw_formula <- function(val, numeric_val) {
  jaspNg::jasp_raw_formula_str(val, numeric_val)
}

.ss_parse_formula_list <- function(expr) {
  s <- jaspNg::jasp_unwrap_scalar(expr)
  if (is.null(s) || !nzchar(trimws(as.character(s)[1L]))) {
    stop("Bayes factor contours breaks could not be parsed into numbers.", call. = FALSE)
  }
  parts <- trimws(strsplit(as.character(s)[1L], ",", fixed = TRUE)[[1L]])
  if (length(parts) == 0L || any(!nzchar(parts))) {
    stop("Bayes factor contours breaks could not be parsed into numbers.", call. = FALSE)
  }
  out <- numeric(length(parts))
  for (i in seq_along(parts)) {
    vals <- jaspNg::jasp_eval_formula(parts[i])
    if (length(vals) != 1L || !is.finite(vals[1L])) {
      stop(sprintf("Bayes factor contours breaks could not be parsed into numbers: '%s'.", parts[i]), call. = FALSE)
    }
    out[i] <- as.numeric(vals[1L])
  }
  out
}

.ss_fmt_num <- function(x) {
  xv <- as.numeric(x)[1L]
  if (is.na(xv)) return("NA")
  if (!is.finite(xv)) return(if (xv < 0) "-Inf" else "Inf")
  if (abs(xv - round(xv)) < 1e-12) return(as.character(as.integer(round(xv))))
  format(xv, trim = TRUE, digits = 6L, scientific = FALSE)
}

.ss_p_value_from_t <- function(t_val, df) {
  t_num <- as.numeric(t_val)[1L]
  df_num <- as.numeric(df)[1L]
  if (!is.finite(df_num) || df_num <= 0.0 || is.na(t_num)) {
    return(list(twoSided = NaN, greater = NaN, less = NaN))
  }
  list(
    twoSided = 2.0 * stats::pt(-abs(t_num), df = df_num),
    greater  = stats::pt(t_num, df = df_num, lower.tail = FALSE),
    less     = stats::pt(t_num, df = df_num, lower.tail = TRUE)
  )
}

# ── Shared Theme-Free Vega-Lite v6 Plot Helpers ───────────────────────────────

#' Build a theme-free Vega-Lite v6 Prior and Posterior plot delegating to `jg_prior_and_posterior`.
.ss_plot_prior_posterior <- function(x,
                                     prior_density,
                                     posterior_density,
                                     bf10 = NA_real_,
                                     log_bf10 = NULL,
                                     null_x = 0.0,
                                     prior_at_null = NULL,
                                     posterior_at_null = NULL,
                                     median = NULL,
                                     ci_lower = NULL,
                                     ci_upper = NULL,
                                     ci_level = 0.95,
                                     parameter_label = "Effect size \u03b4",
                                     hypothesis = "two-sided",
                                     bf_type = "BF10",
                                     show_info = TRUE,
                                     show_estimation_info = NULL,
                                     show_testing_info = NULL,
                                     width = 480L,
                                     height = 300L) {
  do_est  <- if (is.null(show_estimation_info)) isTRUE(show_info) else isTRUE(show_estimation_info)
  do_test <- if (is.null(show_testing_info)) isTRUE(show_info) else isTRUE(show_testing_info)

  x_arr  <- as.numeric(x)
  pr_arr <- as.numeric(prior_density)
  po_arr <- as.numeric(posterior_density)
  ok <- is.finite(x_arr) & is.finite(pr_arr) & is.finite(po_arr)
  x_arr  <- x_arr[ok]
  pr_arr <- pr_arr[ok]
  po_arr <- po_arr[ok]
  if (length(x_arr) < 2L) {
    stop("Prior and posterior plot requires at least 2 finite points.", call. = FALSE)
  }

  bf_num <- if (is.null(bf10) || length(bf10) == 0L) NA_real_ else as.numeric(bf10)[1L]
  bf_ok  <- !is.na(bf_num) && bf_num >= 0.0
  lbf_ok <- if (!is.null(log_bf10) && length(log_bf10) >= 1L && !is.na(as.numeric(log_bf10)[1L])) {
    as.numeric(log_bf10)[1L]
  } else {
    NULL
  }

  med_use <- if (do_est && !is.null(median) && is.finite(as.numeric(median)[1L])) as.numeric(median)[1L] else NULL
  lo_use  <- if (do_est && !is.null(ci_lower) && is.finite(as.numeric(ci_lower)[1L])) as.numeric(ci_lower)[1L] else NULL
  hi_use  <- if (do_est && !is.null(ci_upper) && is.finite(as.numeric(ci_upper)[1L])) as.numeric(ci_upper)[1L] else NULL
  p0_use  <- if (do_test && !is.null(prior_at_null) && is.finite(as.numeric(prior_at_null)[1L])) as.numeric(prior_at_null)[1L] else NULL
  q0_use  <- if (do_test && !is.null(posterior_at_null) && is.finite(as.numeric(posterior_at_null)[1L])) as.numeric(posterior_at_null)[1L] else NULL

  if (!bf_ok && (do_est || do_test)) {
    return(jaspBayesNg::jb_plot_ab_prior_posterior(
      x_grid             = x_arr,
      prior_y            = pr_arr,
      post_y             = po_arr,
      ci                 = if (!is.null(lo_use) && !is.null(hi_use)) c(lo_use, hi_use) else NULL,
      median_val         = med_use,
      x_label            = parameter_label,
      width              = as.integer(width),
      height             = as.integer(height),
      bf10               = NULL,
      null_x             = null_x,
      prior_at_null      = p0_use,
      posterior_at_null  = q0_use,
      ci_level           = ci_level,
      show_pizza         = FALSE,
      show_savage_dickey = isTRUE(do_test),
      show_cri           = isTRUE(do_est)
    ))
  }

  jaspGraphsNg::jg_prior_and_posterior(
    x                  = x_arr,
    prior_density      = pr_arr,
    posterior_density  = po_arr,
    bf10               = if (bf_ok) bf_num else 1.0,
    log_bf10           = lbf_ok,
    median             = med_use,
    ci_lower           = lo_use,
    ci_upper           = hi_use,
    ci_level           = as.numeric(ci_level),
    prior_at_zero      = p0_use,
    posterior_at_zero  = q0_use,
    null_x             = as.numeric(null_x),
    parameter_label    = parameter_label,
    hypothesis         = hypothesis,
    bf_type            = .ss_bf_plot_mode(bf_type),
    show_pizza         = isTRUE(do_test && bf_ok),
    show_savage_dickey = isTRUE(do_test),
    show_cri           = isTRUE(do_est),
    width              = as.integer(width),
    height             = as.integer(height)
  )
}

.ss_override_x_title <- function(spec, new_title) {
  if (is.null(new_title) || !nzchar(new_title)) return(spec)
  walk <- function(node) {
    if (!is.list(node)) return(node)
    if (!is.null(node$encoding) && is.list(node$encoding) &&
        !is.null(node$encoding$x) && is.list(node$encoding$x) &&
        identical(node$encoding$x$field, "rscale") && !is.null(node$encoding$x$title)) {
      node$encoding$x$title <- as.character(new_title)[1L]
    }
    if (!is.null(node$layer) && is.list(node$layer)) {
      node$layer <- lapply(node$layer, walk)
    }
    if (!is.null(node$vconcat) && is.list(node$vconcat)) {
      node$vconcat <- lapply(node$vconcat, walk)
    }
    if (!is.null(node$hconcat) && is.list(node$hconcat)) {
      node$hconcat <- lapply(node$hconcat, walk)
    }
    node
  }
  cls <- class(spec)
  out <- walk(unclass(spec))
  structure(out, class = cls)
}

#' Build a theme-free Vega-Lite v6 BF Robustness Check plot delegating to `jg_bf_robustness`.
.ss_plot_bf_robustness <- function(rscale,
                                   bf10,
                                   log_bf10 = NULL,
                                   user_rscale = sqrt(0.5),
                                   user_bf10 = NULL,
                                   user_log_bf10 = NULL,
                                   hypothesis = "two-sided",
                                   bf_type = "BF10",
                                   show_info = TRUE,
                                   x_title = NULL,
                                   width = 480L,
                                   height = 320L) {
  r_arr  <- as.numeric(rscale)
  bf_arr <- as.numeric(bf10)
  l_arr  <- if (!is.null(log_bf10)) as.numeric(log_bf10) else NULL
  ok <- is.finite(r_arr) & (!is.na(bf_arr) & bf_arr >= 0.0)
  if (!is.null(l_arr)) ok <- ok & !is.na(l_arr)
  r_arr  <- r_arr[ok]
  bf_arr <- bf_arr[ok]
  if (!is.null(l_arr)) l_arr <- l_arr[ok]
  if (length(r_arr) < 2L) {
    stop("Robustness plot requires at least 2 valid prior width points.", call. = FALSE)
  }

  spec <- jaspGraphsNg::jg_bf_robustness(
    rscale              = r_arr,
    bf10                = bf_arr,
    log_bf10            = l_arr,
    user_rscale         = as.numeric(user_rscale),
    user_bf10           = user_bf10,
    user_log_bf10       = user_log_bf10,
    hypothesis          = hypothesis,
    bf_type             = .ss_bf_plot_mode(bf_type),
    show_evidence_bands = TRUE,
    show_max_bf         = isTRUE(show_info),
    show_pizza          = isTRUE(show_info),
    width               = as.integer(width),
    height              = as.integer(height)
  )
  .ss_override_x_title(spec, x_title)
}

#' Theme-free Vega-Lite v6 curve, spike, or discrete predictive plot (all marks clipped).
.ss_plot_curve_or_spike <- function(x = NULL,
                                    y = NULL,
                                    spike_x = NULL,
                                    x_label = "\u03b8",
                                    y_label = "Density",
                                    prior_x = NULL,
                                    prior_y = NULL,
                                    discrete_points = FALSE,
                                    highlight_xy = NULL,
                                    x_domain = NULL,
                                    width = 450L,
                                    height = 300L) {
  x_lbl <- jaspNg::jasp_decode(as.character(x_label)[1L])
  y_lbl <- jaspNg::jasp_decode(as.character(y_label)[1L])

  if (!is.null(spike_x) && is.finite(as.numeric(spike_x)[1L])) {
    sx <- as.numeric(spike_x)[1L]
    dom <- if (!is.null(x_domain) && length(x_domain) == 2L &&
               all(is.finite(as.numeric(x_domain))) && x_domain[2L] > x_domain[1L]) {
      as.numeric(x_domain)
    } else {
      c(sx - 0.5, sx + 0.5)
    }
    x_sc <- jaspGraphsNg::vl_scale(domain = dom)
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.1))
    df_s <- data.frame(x = sx, y0 = 0.0, y = 1.0)
    stem <- jaspGraphsNg::vl_chart(df_s) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
        y  = jaspGraphsNg::vl_q("y0", title = "Probability", scale = y_sc),
        y2 = jaspGraphsNg::vl_field("y")
      )
    dot <- jaspGraphsNg::vl_chart(df_s) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 110, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
        y = jaspGraphsNg::vl_q("y", title = "Probability", scale = y_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".2f", title = "Probability")
        )
      )
    return(
      jaspGraphsNg::vl_layer(stem, dot) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  x_arr <- as.numeric(x)
  y_arr <- as.numeric(y)
  ok <- is.finite(x_arr) & is.finite(y_arr)
  x_arr <- x_arr[ok]
  y_arr <- y_arr[ok]
  if (length(x_arr) < 1L) {
    stop("Curve plot requires at least one finite point.", call. = FALSE)
  }

  x_sc <- if (!is.null(x_domain) && length(x_domain) == 2L &&
              all(is.finite(as.numeric(x_domain))) && x_domain[2L] > x_domain[1L]) {
    jaspGraphsNg::vl_scale(domain = as.numeric(x_domain))
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }

  y_max <- max(y_arr, na.rm = TRUE)
  if (!is.null(prior_x) && !is.null(prior_y)) {
    px_arr <- as.numeric(prior_x)
    py_arr <- as.numeric(prior_y)
    pok <- is.finite(px_arr) & is.finite(py_arr)
    px_arr <- px_arr[pok]
    py_arr <- py_arr[pok]
    if (length(py_arr) > 0L) y_max <- max(y_max, max(py_arr, na.rm = TRUE))
    y_top <- max(y_max * 1.12, 1e-9)
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
    curve_dom <- c("Posterior", "Prior")
    df <- data.frame(
      x     = c(x_arr, px_arr),
      y     = c(y_arr, py_arr),
      curve = c(rep("Posterior", length(x_arr)), rep("Prior", length(px_arr))),
      stringsAsFactors = FALSE
    )
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
          y = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc),
          color = jaspGraphsNg::vl_n(
            "curve",
            title  = NULL,
            sort   = curve_dom,
            legend = jaspGraphsNg::vl_legend(title = NULL)
          ),
          strokeDash = jaspGraphsNg::vl_n(
            "curve",
            title  = NULL,
            sort   = curve_dom,
            legend = jaspGraphsNg::vl_legend(title = NULL),
            scale  = jaspGraphsNg::vl_scale(
              domain = curve_dom,
              range  = I(list(I(list(1, 0)), I(list(6, 4))))
            )
          ),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("curve:N", title = "Distribution"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
          )
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  y_top <- max(y_max * 1.12, 1e-9)
  y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  df <- data.frame(x = x_arr, y = y_arr)

  line <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
      y = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
        jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
      )
    )

  layers <- list(line)
  if (isTRUE(discrete_points)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
        y = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".0f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
        )
      )
  }
  if (!is.null(highlight_xy) && length(highlight_xy) >= 2L &&
      all(is.finite(as.numeric(highlight_xy[1:2])))) {
    obs_df <- data.frame(
      x     = as.numeric(highlight_xy[1L]),
      y     = as.numeric(highlight_xy[2L]),
      label = "Observed",
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(obs_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 120, strokeWidth = 1.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
        y = jaspGraphsNg::vl_q("y", title = y_lbl, scale = y_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Point"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".4f", title = y_lbl)
        )
      )
  }

  if (length(layers) == 1L) {
    return(layers[[1L]] |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
