# Shared helpers, citations, and Vega-Lite v6 plot wrappers for `jaspSummaryStatisticsNg`.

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

.ss_bf_plot_mode <- function(bf_type) {
  if (identical(as.character(bf_type)[1L], "BF01")) "BF01" else "BF10"
}

.ss_fmt_num <- function(x) {
  xv <- as.numeric(x)[1L]
  if (is.na(xv)) return("NA")
  if (!is.finite(xv)) return(if (xv < 0) "-Inf" else "Inf")
  if (abs(xv - round(xv)) < 1e-12) return(as.character(as.integer(round(xv))))
  format(xv, trim = TRUE, digits = 6L, scientific = FALSE)
}

.ss_p_value_from_stat <- function(stat, df = Inf, sd = 1.0) {
  s <- as.numeric(stat)[1L]
  d <- as.numeric(df)[1L]
  if (is.na(s) || (!is.infinite(d) && (!is.finite(d) || d <= 0.0))) {
    return(list(twoSided = NaN, greater = NaN, less = NaN))
  }
  if (is.infinite(d)) {
    return(list(
      twoSided = as.numeric(2.0 * stats::pnorm(-abs(s), sd = sd)),
      greater  = as.numeric(stats::pnorm(s, sd = sd, lower.tail = FALSE)),
      less     = as.numeric(stats::pnorm(s, sd = sd, lower.tail = TRUE))
    ))
  }
  list(
    twoSided = as.numeric(2.0 * stats::pt(-abs(s), df = d)),
    greater  = as.numeric(stats::pt(s, df = d, lower.tail = FALSE)),
    less     = as.numeric(stats::pt(s, df = d, lower.tail = TRUE))
  )
}

# ── Shared Theme-Free Vega-Lite v6 Plot Helpers ───────────────────────────────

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
  if (sum(ok) < 2L) {
    stop("Prior and posterior plot requires at least 2 finite points.", call. = FALSE)
  }

  fin1 <- function(v) {
    if (is.null(v) || length(v) == 0L) return(NULL)
    nv <- as.numeric(v)[1L]
    if (is.finite(nv)) nv else NULL
  }
  bf_num <- if (is.null(bf10) || length(bf10) == 0L) NA_real_ else as.numeric(bf10)[1L]
  bf_ok  <- !is.na(bf_num) && bf_num >= 0.0
  lbf_ok <- if (!is.null(log_bf10) && length(log_bf10) >= 1L && !is.na(as.numeric(log_bf10)[1L])) {
    as.numeric(log_bf10)[1L]
  } else {
    NULL
  }

  jaspGraphsNg::jg_prior_and_posterior(
    x                  = x_arr[ok],
    prior_density      = pr_arr[ok],
    posterior_density  = po_arr[ok],
    bf10               = if (do_test && bf_ok) bf_num else NULL,
    log_bf10           = if (do_test && bf_ok) lbf_ok else NULL,
    median             = if (do_est) fin1(median) else NULL,
    ci_lower           = if (do_est) fin1(ci_lower) else NULL,
    ci_upper           = if (do_est) fin1(ci_upper) else NULL,
    ci_level           = as.numeric(ci_level),
    prior_at_zero      = if (do_test) fin1(prior_at_null) else NULL,
    posterior_at_zero  = if (do_test) fin1(posterior_at_null) else NULL,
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

.ss_override_x_title <- function(spec, new_title, param_symbol = NULL) {
  if ((is.null(new_title) || !nzchar(new_title)) && (is.null(param_symbol) || !nzchar(param_symbol))) {
    return(spec)
  }
  lbl <- if (!is.null(new_title) && nzchar(new_title)) as.character(new_title)[1L] else NULL
  sym <- if (!is.null(param_symbol) && nzchar(param_symbol)) as.character(param_symbol)[1L] else NULL
  walk <- function(node) {
    if (!is.list(node)) return(node)
    if (is.list(node$encoding)) {
      if (!is.null(lbl) && is.list(node$encoding$x) &&
          identical(node$encoding$x$field, "rscale") && !is.null(node$encoding$x$title)) {
        node$encoding$x$title <- lbl
      }
      if (!is.null(sym) && is.list(node$encoding$tooltip)) {
        node$encoding$tooltip <- lapply(node$encoding$tooltip, function(tt) {
          if (is.list(tt) && identical(tt$field, "rscale") && identical(tt$title, "r")) {
            tt$title <- sym
          }
          tt
        })
      }
    }
    if (!is.null(sym) && is.list(node$data) && is.data.frame(node$data$values)) {
      df_v <- node$data$values
      for (cn in intersect(c("line", "label"), names(df_v))) {
        if (is.character(df_v[[cn]])) {
          df_v[[cn]] <- gsub("(r = ", paste0("(", sym, " = "), df_v[[cn]], fixed = TRUE)
        }
      }
      node$data$values <- df_v
    }
    for (k in c("layer", "vconcat", "hconcat")) {
      if (is.list(node[[k]])) node[[k]] <- lapply(node[[k]], walk)
    }
    node
  }
  structure(walk(unclass(spec)), class = class(spec))
}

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
                                   param_symbol = NULL,
                                   width = 480L,
                                   height = 320L) {
  r_arr  <- as.numeric(rscale)
  bf_arr <- as.numeric(bf10)
  l_arr  <- if (!is.null(log_bf10)) as.numeric(log_bf10) else NULL
  ok <- is.finite(r_arr) & (!is.na(bf_arr) & bf_arr >= 0.0) &
    (if (is.null(l_arr)) TRUE else !is.na(l_arr))
  if (sum(ok) < 2L) {
    stop("Robustness plot requires at least 2 valid prior width points.", call. = FALSE)
  }

  spec <- jaspGraphsNg::jg_bf_robustness(
    rscale              = r_arr[ok],
    bf10                = bf_arr[ok],
    log_bf10            = if (!is.null(l_arr)) l_arr[ok] else NULL,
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
  .ss_override_x_title(spec, x_title, param_symbol = param_symbol)
}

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
  dom <- if (!is.null(x_domain) && length(x_domain) == 2L &&
             all(is.finite(as.numeric(x_domain))) && x_domain[2L] > x_domain[1L]) {
    as.numeric(x_domain)
  } else {
    NULL
  }

  if (!is.null(spike_x) && is.finite(as.numeric(spike_x)[1L])) {
    sx <- as.numeric(spike_x)[1L]
    return(jaspGraphsNg::jg_distribution_plot(
      x           = sx,
      y           = 1.0,
      type        = "discrete",
      curve_label = "Probability",
      x_label     = x_label,
      y_label     = "Probability",
      x_domain    = dom %||% c(sx - 0.5, sx + 0.5),
      y_domain    = c(0.0, 1.1),
      width       = as.integer(width),
      height      = as.integer(height)
    ))
  }

  has_prior <- !is.null(prior_x) && !is.null(prior_y)
  ov_df <- if (has_prior) {
    data.frame(x = as.numeric(prior_x), y = as.numeric(prior_y), series = "Prior", stringsAsFactors = FALSE)
  } else {
    NULL
  }
  sp_df <- if (!is.null(highlight_xy) && length(highlight_xy) >= 2L &&
               all(is.finite(as.numeric(highlight_xy[1:2])))) {
    data.frame(x = as.numeric(highlight_xy[1L]), y = as.numeric(highlight_xy[2L]),
               label = "Observed", stringsAsFactors = FALSE)
  } else {
    NULL
  }

  jaspGraphsNg::jg_distribution_plot(
    x           = as.numeric(x),
    y           = as.numeric(y),
    type        = if (isTRUE(discrete_points)) "discrete" else "continuous",
    curve_label = if (has_prior) "Posterior" else y_label,
    x_label     = x_label,
    y_label     = y_label,
    overlay_df  = ov_df,
    spike_df    = sp_df,
    x_domain    = dom,
    width       = as.integer(width),
    height      = as.integer(height)
  )
}
