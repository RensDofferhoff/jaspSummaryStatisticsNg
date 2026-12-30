# 5. Bayesian Correlation from Summary Statistics (`SummaryStatsCorrelationBayesianPairs`)
# Uses `bstats::bcor.testSumStat`, `bstats::pValueFromCor`, `SuppDists::pKendall`,
# `bstats::computeCorPosteriorLine`, and `bstats::computeCorRobustnessLine`.

SummaryStatsCorrelationBayesianPairsOptions <- jaspNg::jasp_options(
  n                                                = jaspNg::opt_int(default = 0L, min = 0L),
  method                                           = jaspNg::opt_enum(c("pearson", "kendall", "spearman"), default = "pearson"),
  r_obs                                            = jaspNg::opt_number(default = 0.0, min = -1.0, max = 1.0),
  tau_obs                                          = jaspNg::opt_number(default = 0.0, min = -1.0, max = 1.0),
  rho_s_obs                                        = jaspNg::opt_number(default = 0.0, min = -1.0, max = 1.0, alias = "rhoSObs"),
  alternative                                      = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  ci                                               = jaspNg::opt_bool(default = FALSE),
  ci_level                                         = jaspNg::opt_ci(default = 0.95),
  prior_posterior_plot                             = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_estimation_info  = jaspNg::opt_bool(default = TRUE),
  prior_posterior_plot_additional_testing_info     = jaspNg::opt_bool(default = TRUE),
  bf_robustness_plot                               = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_additional_info               = jaspNg::opt_bool(default = TRUE),
  bayes_factor_type                                = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  prior_width                                      = jaspNg::opt_number(default = 1.0, min = 0.003, max = 2.0)
)

.ss_cor_pvals <- function(stat_obs, n, method) {
  n_i <- as.integer(n)[1L]
  s   <- as.numeric(stat_obs)[1L]
  if (n_i <= 2L || !is.finite(s)) {
    return(list(two.sided = NA_real_, greater = NA_real_, less = NA_real_))
  }
  if (identical(method, "pearson")) {
    pv <- bstats::pValueFromCor(n = n_i, stat = s, method = "pearson")
    return(list(
      two.sided = as.numeric(pv$two.sided$p),
      greater   = as.numeric(pv$greater$p),
      less      = as.numeric(pv$less$p)
    ))
  }
  if (identical(method, "kendall")) {
    if (n_i < 50L) {
      p_two <- 1.0 - SuppDists::pKendall(q = abs(s), N = n_i) + SuppDists::pKendall(q = -abs(s), N = n_i)
      p_lt  <- SuppDists::pKendall(q = s, N = n_i)
      p_gt  <- SuppDists::pKendall(q = s, N = n_i, lower.tail = FALSE)
      return(list(
        two.sided = as.numeric(min(1.0, max(0.0, p_two))),
        greater   = as.numeric(min(1.0, max(0.0, p_gt))),
        less      = as.numeric(min(1.0, max(0.0, p_lt)))
      ))
    }
    sd_k <- sqrt(2.0 * (2.0 * n_i + 5.0) / (9.0 * n_i * (n_i - 1.0)))
    return(list(
      two.sided = as.numeric(2.0 * stats::pnorm(-abs(s), sd = sd_k)),
      greater   = as.numeric(stats::pnorm(s, sd = sd_k, lower.tail = FALSE)),
      less      = as.numeric(stats::pnorm(s, sd = sd_k))
    ))
  }
  # Spearman asymptotic t-approximation for summary statistics
  if (abs(s) >= 1.0) {
    return(list(
      two.sided = 0.0,
      greater   = if (s > 0) 0.0 else 1.0,
      less      = if (s < 0) 0.0 else 1.0
    ))
  }
  df_s <- n_i - 2.0
  t_s  <- s * sqrt(df_s / (1.0 - s^2))
  list(
    two.sided = as.numeric(2.0 * stats::pt(-abs(t_s), df = df_s)),
    greater   = as.numeric(stats::pt(t_s, df = df_s, lower.tail = FALSE)),
    less      = as.numeric(stats::pt(t_s, df = df_s, lower.tail = TRUE))
  )
}

.ss_cor_core_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(n, stat_obs, method, kappa) {
    n_i <- as.integer(n)[1L]
    s   <- as.numeric(stat_obs)[1L]
    kap <- as.numeric(kappa)[1L]

    if (identical(method, "spearman")) {
      r_lat <- max(-0.999999, min(0.999999, 2.0 * sin(pi * s / 6.0)))
      cor_obj <- bstats::bcor.testSumStat(
        n           = n_i,
        stat        = r_lat,
        alternative = "two.sided",
        method      = "pearson",
        ciValue     = 0.95,
        kappa       = kap
      )
      cor_obj$pearson_r_used <- r_lat
      for (sd_nm in c("two.sided", "less", "greater")) {
        if (is.list(cor_obj[[sd_nm]])) cor_obj[[sd_nm]]$stat <- s
      }
      cor_obj$original_method <- "spearman"
    } else {
      cor_obj <- bstats::bcor.testSumStat(
        n           = n_i,
        stat        = s,
        alternative = "two.sided",
        method      = method,
        ciValue     = 0.95,
        kappa       = kap
      )
      cor_obj$original_method <- method
    }
    cor_obj$call <- NULL
    cor_obj <- jaspNg::jasp_strip_model_env(cor_obj)
    pvals <- .ss_cor_pvals(s, n_i, method)
    list(cor_obj = cor_obj, pvals = pvals)
  }

.ss_cor_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(cor_obj, method, ci_level, kappa) {
    if (is.null(cor_obj) || !is.null(cor_obj$error)) return(cor_obj)
    if (abs(as.numeric(ci_level) - 0.95) < 1e-10) return(cor_obj)

    if (method %in% c("pearson", "spearman")) {
      if (is.finite(cor_obj$betaA) && is.finite(cor_obj$betaB)) {
        ci_fb <- tryCatch(
          bstats::computePearsonCredibleInterval(cor_obj$betaA, cor_obj$betaB, ciValue = as.numeric(ci_level)),
          error = function(e) NULL
        )
        if (!is.null(ci_fb)) {
          for (s in c("two.sided", "less", "greater")) {
            cor_obj[[s]]$lowerCi         <- ci_fb[[s]]$lowerCi
            cor_obj[[s]]$upperCi         <- ci_fb[[s]]$upperCi
            cor_obj[[s]]$posteriorMedian <- ci_fb[[s]]$posteriorMedian
          }
          cor_obj$ciValue <- as.numeric(ci_level)
        }
      }
    } else if (identical(method, "kendall")) {
      ci_k <- tryCatch(
        bstats::computeKendallCredibleInterval(
          n       = cor_obj$two.sided$n,
          tauObs  = cor_obj$two.sided$stat,
          kappa   = as.numeric(kappa),
          var     = 1.0,
          ciValue = as.numeric(ci_level),
          h0      = if (!is.null(cor_obj$h0)) cor_obj$h0 else 0.0
        ),
        error = function(e) NULL
      )
      if (!is.null(ci_k)) {
        for (s in c("two.sided", "less", "greater")) {
          if (!is.na(ci_k[[s]]$lowerCi)) cor_obj[[s]]$lowerCi <- ci_k[[s]]$lowerCi
          if (!is.na(ci_k[[s]]$upperCi)) cor_obj[[s]]$upperCi <- ci_k[[s]]$upperCi
          if (!is.na(ci_k[[s]]$posteriorMedian)) cor_obj[[s]]$posteriorMedian <- ci_k[[s]]$posteriorMedian
        }
        cor_obj$ciValue <- as.numeric(ci_level)
      }
    }
    cor_obj
  }

.ss_cor_post_line_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(cor_obj, alt_r) {
    if (is.null(cor_obj) || !is.null(cor_obj$error)) return(NULL)
    obj_eval <- cor_obj
    if (identical(cor_obj$original_method, "spearman") && !is.null(cor_obj$pearson_r_used)) {
      for (s in c("two.sided", "less", "greater")) {
        if (is.list(obj_eval[[s]])) obj_eval[[s]]$stat <- cor_obj$pearson_r_used
      }
    }
    pl <- tryCatch(
      bstats::computeCorPosteriorLine(obj_eval, alternative = alt_r),
      error = function(e) NULL
    )
    if (is.null(pl)) return(NULL)
    list(
      xDomain         = as.numeric(pl$xDomain),
      priorLine       = as.numeric(pl$priorLine),
      posteriorLine   = as.numeric(pl$posteriorLine),
      priorAtH0       = as.numeric(pl$priorAtH0),
      posteriorAtH0   = as.numeric(pl$posteriorAtH0),
      bf              = as.numeric(pl$bf),
      lowerCi         = as.numeric(pl$lowerCi),
      upperCi         = as.numeric(pl$upperCi),
      posteriorMedian = as.numeric(pl$posteriorMedian),
      tooPeaked       = isTRUE(pl$tooPeaked)
    )
  }

.ss_cor_rob_line_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(cor_obj) {
    if (is.null(cor_obj) || !is.null(cor_obj$error)) return(NULL)
    obj_eval <- cor_obj
    if (identical(cor_obj$original_method, "spearman") && !is.null(cor_obj$pearson_r_used)) {
      for (s in c("two.sided", "less", "greater")) {
        if (is.list(obj_eval[[s]])) obj_eval[[s]]$stat <- cor_obj$pearson_r_used
      }
    }
    rl <- tryCatch(
      bstats::computeCorRobustnessLine(obj_eval),
      error = function(e) NULL
    )
    if (is.null(rl)) return(NULL)
    list(
      kappaDomain = as.numeric(rl$kappaDomain),
      two.sided   = as.numeric(rl$two.sided$robustnessLine),
      greater     = as.numeric(rl$greater$robustnessLine),
      less        = as.numeric(rl$less$robustnessLine)
    )
  }

#' Bayesian Correlation (Pearson's r, Kendall's tau-b, Spearman's rho) from summary statistics.
#' @export
SummaryStatsCorrelationBayesianPairs <- jaspNg::jasp_analysis(
  "SummaryStatsCorrelationBayesianPairs",
  options    = SummaryStatsCorrelationBayesianPairsOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  method   <- opts$method
  stat_obs <- switch(method,
    pearson  = as.numeric(opts$r_obs),
    kendall  = as.numeric(opts$tau_obs),
    spearman = as.numeric(opts$rho_s_obs)
  )
  stat_label <- switch(method, pearson = "r", kendall = "tau", spearman = "rho")
  bf_title   <- .ss_bf_header(opts$bayes_factor_type, alternative = opts$alternative)

  cols <- list(
    jaspNg::jasp_col("n", "n", "int"),
    jaspNg::jasp_col("stat", stat_label, "number"),
    jaspNg::jasp_col("bf", bf_title, "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$ci)) {
    pct <- as.integer(round(opts$ci_level * 100.0))
    ov  <- sprintf("%d%% Credible interval", pct)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lowerCi", "Lower", "number", overtitle = ov)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upperCi", "Upper", "number", overtitle = ov)
  }

  if (opts$n < 3L) {
    if (opts$n > 0L) {
      report$callout("nTooSmall", "Sample size must be at least 3 for Bayesian correlation.", level = "warning")
    }
    report$table("corBayesTable", "Bayesian Correlation Table", columns = cols, rows = list())
    return(report)
  }

  if (abs(stat_obs) >= 1.0) {
    report$callout("extremeCorr", "Correlation must lie strictly in (-1, 1).", level = "warning")
    report$table("corBayesTable", "Bayesian Correlation Table", columns = cols, rows = list())
    return(report)
  }

  core <- .ss_cor_core_step(opts$n, stat_obs, method, opts$prior_width)
  cor_raw <- core$cor_obj
  if (!is.null(cor_raw$error)) {
    report$callout("corError", as.character(cor_raw$error), level = "warning")
    report$table("corBayesTable", "Bayesian Correlation Table", columns = cols, rows = list())
    return(report)
  }

  cor_ci <- if (isTRUE(opts$ci) || isTRUE(opts$prior_posterior_plot)) {
    .ss_cor_ci_step(cor_raw, method, opts$ci_level, opts$prior_width)
  } else {
    cor_raw
  }

  alt_r   <- switch(opts$alternative, twoSided = "two.sided", greater = "greater", less = "less")
  alt_hyp <- .ss_norm_alt(opts$alternative)
  sided   <- bstats::getSidedObject(cor_ci, alternative = alt_r)
  bf10    <- as.numeric(sided$bf)
  lbf10   <- if (is.finite(bf10) && bf10 > 0.0) log(bf10) else if (bf10 == 0.0) -Inf else Inf
  bf_disp <- .ss_recode_bf(bf10, opts$bayes_factor_type, log_bf10 = lbf10)

  row <- list(
    n    = as.integer(sided$n),
    stat = as.numeric(sided$stat),
    bf   = bf_disp,
    p    = as.numeric(core$pvals[[alt_r]])
  )
  if (isTRUE(opts$ci)) {
    row$lowerCi <- as.numeric(sided$lowerCi)
    row$upperCi <- as.numeric(sided$upperCi)
  }

  alt_note <- if (identical(opts$alternative, "greater")) {
    "For all tests, the alternative hypothesis specifies that the correlation is positive."
  } else if (identical(opts$alternative, "less")) {
    "For all tests, the alternative hypothesis specifies that the correlation is negative."
  } else {
    NULL
  }
  sp_note <- if (identical(method, "spearman")) {
    "Spearman's rho from summary statistics uses the latent-normal Pearson transformation r = 2 sin(\u03c0 \u03c1s / 6)."
  } else {
    NULL
  }
  cit_note <- if (identical(method, "kendall")) {
    .SS_CITATIONS[["vanDoornEtAl2018"]]
  } else {
    paste(.SS_CITATIONS[["LyEtAl2016"]], .SS_CITATIONS[["LyEtAl2018"]])
  }

  report$table(
    id        = "corBayesTable",
    title     = "Bayesian Correlation Table",
    columns   = cols,
    rows      = list(row),
    footnotes = .ss_make_footnotes(c(alt_note, sp_note, cit_note))
  )

  param_lbl <- switch(method,
    pearson  = "Pearson's \u03c1",
    kendall  = "Kendall's \u03c4",
    spearman = "Spearman's \u03c1s"
  )

  if (isTRUE(opts$prior_posterior_plot)) {
    pl <- .ss_cor_post_line_step(cor_raw, alt_r)
    if (!is.null(pl) && !isTRUE(pl$tooPeaked)) {
      keep <- if (identical(alt_r, "greater")) {
        pl$xDomain >= 0.0
      } else if (identical(alt_r, "less")) {
        pl$xDomain <= 0.0
      } else {
        rep(TRUE, length(pl$xDomain))
      }
      med_use <- if (is.finite(sided$posteriorMedian)) as.numeric(sided$posteriorMedian) else pl$posteriorMedian
      lo_use  <- if (is.finite(sided$lowerCi)) as.numeric(sided$lowerCi) else pl$lowerCi
      hi_use  <- if (is.finite(sided$upperCi)) as.numeric(sided$upperCi) else pl$upperCi
      spec_pp <- .ss_plot_prior_posterior(
        x                    = pl$xDomain[keep],
        prior_density        = pl$priorLine[keep],
        posterior_density    = pl$posteriorLine[keep],
        bf10                 = bf10,
        log_bf10             = lbf10,
        null_x               = 0.0,
        prior_at_null        = pl$priorAtH0,
        posterior_at_null    = pl$posteriorAtH0,
        median               = med_use,
        ci_lower             = lo_use,
        ci_upper             = hi_use,
        ci_level             = opts$ci_level,
        parameter_label      = param_lbl,
        hypothesis           = alt_hyp,
        bf_type              = opts$bayes_factor_type,
        show_estimation_info = opts$prior_posterior_plot_additional_estimation_info,
        show_testing_info    = opts$prior_posterior_plot_additional_testing_info,
        width                = 480L,
        height               = 300L
      )
      report$plot("priorPosteriorPlot", "Prior and Posterior", spec_pp, width = 480L, height = 300L)
    } else {
      report$callout("priorPosteriorPlotError", "Plotting not possible: Posterior too peaked.", level = "warning")
    }
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    rl <- .ss_cor_rob_line_step(cor_raw)
    if (!is.null(rl)) {
      bf_line <- rl[[alt_r]]
      spec_rob <- .ss_plot_bf_robustness(
        rscale      = rl$kappaDomain,
        bf10        = bf_line,
        user_rscale = opts$prior_width,
        user_bf10   = bf10,
        hypothesis  = alt_hyp,
        bf_type     = opts$bayes_factor_type,
        show_info   = opts$bf_robustness_plot_additional_info,
        x_title     = "Stretched beta prior width",
        width       = 480L,
        height      = 320L
      )
      report$plot("bfRobustnessPlot", "Bayes Factor Robustness Check", spec_rob, width = 480L, height = 320L)
    }
  }

  report
}
