# 6. Bayesian Linear Regression from R^2 Summary Statistics (`SummaryStatsRegressionLinearBayesian`)
# Uses `BayesFactor::linearReg.R2stat`.

SummaryStatsRegressionLinearBayesianOptions <- jaspNg::jasp_options(
  sample_size                      = jaspNg::opt_int(default = 3L, min = 3L),
  null_number_of_covariates        = jaspNg::opt_int(default = 0L, min = 0L),
  null_unadjusted_r_squared        = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.999999),
  alternative_number_of_covariates = jaspNg::opt_int(default = 1L, min = 1L),
  alternative_unadjusted_r_squared = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.999999),
  bayes_factor_type                = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  bf_robustness_plot               = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_additional_info = jaspNg::opt_bool(default = TRUE),
  prior_r_scale                    = jaspNg::opt_number(default = 0.354, min = 1e-6, max = 2.0)
)

.ss_reg_r2_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(n, p, r2, rscale) {
    res <- BayesFactor::linearReg.R2stat(
      N      = as.numeric(n)[1L],
      p      = as.numeric(p)[1L],
      R2     = as.numeric(r2)[1L],
      rscale = as.numeric(rscale)[1L]
    )
    lbf <- as.numeric(res$bf)[1L]
    list(
      log_bf10  = lbf,
      bf10      = jaspBayesNg::jb_safe_exp(lbf),
      properror = as.numeric(res$properror)[1L]
    )
  }

.ss_reg_rob_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(n, p_alt, r2_alt, p_null, r2_null, compare_null, user_rscale) {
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
      r <- r_grid[i]
      lbf1 <- as.numeric(BayesFactor::linearReg.R2stat(N = n, p = p_alt, R2 = r2_alt, rscale = r)$bf)[1L]
      if (isTRUE(compare_null)) {
        lbf0 <- as.numeric(BayesFactor::linearReg.R2stat(N = n, p = p_null, R2 = r2_null, rscale = r)$bf)[1L]
        lbf[i] <- lbf1 - lbf0
      } else {
        lbf[i] <- lbf1
      }
    }
    list(
      rscale   = r_grid,
      bf10     = jaspBayesNg::jb_safe_exp(lbf),
      log_bf10 = lbf
    )
  }

#' Bayesian Linear Regression from R^2 summary statistics.
#' @export
SummaryStatsRegressionLinearBayesian <- jaspNg::jasp_analysis(
  "SummaryStatsRegressionLinearBayesian",
  options    = SummaryStatsRegressionLinearBayesianOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  n      <- opts$sample_size
  p1     <- opts$alternative_number_of_covariates
  r2_1   <- opts$alternative_unadjusted_r_squared
  p0     <- opts$null_number_of_covariates
  r2_0   <- opts$null_unadjusted_r_squared
  rscale <- opts$prior_r_scale

  if (p1 != 0L && (n - p1) < 2L) {
    report$callout(
      "altCovariatesError",
      "Number of Covariates must be less than N-1 (sample size minus 1)",
      level = "warning"
    )
    return(report)
  }
  if (p0 != 0L && (n - p0) < 2L) {
    report$callout(
      "nullCovariatesError",
      "Number of Covariates must be less than N-1 (sample size minus 1)",
      level = "warning"
    )
    return(report)
  }
  if (p1 > p0 && r2_1 < r2_0) {
    report$callout(
      "r2OrderError",
      "Input: When number of covariates for Alternative hypothesis is greater than that of Null hypothesis, the R\u00b2 has to be higher under Alternative than under Null hypothesis",
      level = "warning"
    )
    return(report)
  }

  compare_null <- !(p0 == 0L && r2_0 == 0.0)
  if (compare_null && p0 < 1L) {
    report$callout(
      "nullModelError",
      "Null model with non-zero R\u00b2 must have at least 1 covariate.",
      level = "warning"
    )
    return(report)
  }

  h1 <- .ss_reg_r2_step(n, p1, r2_1, rscale)
  bf_title <- .ss_bf_header(opts$bayes_factor_type, alternative = "twoSided")
  notes <- .ss_make_footnotes(c(
    sprintf("r scale used is: %s.", .ss_fmt_num(rscale)),
    paste(.SS_CITATIONS[["LiangEtAl2008"]], .SS_CITATIONS[["RouderMorey2012"]])
  ))

  if (compare_null) {
    h0 <- .ss_reg_r2_step(n, p0, r2_0, rscale)
    log_bf10 <- h1$log_bf10 - h0$log_bf10
    bf10     <- jaspBayesNg::jb_safe_exp(log_bf10)
    bf_h1    <- .ss_recode_bf(bf10, opts$bayes_factor_type, log_bf10 = log_bf10)
    bf_h0    <- .ss_recode_bf(jaspBayesNg::jb_safe_exp(-log_bf10), opts$bayes_factor_type, log_bf10 = -log_bf10)
    col_bf_lbl <- if (identical(opts$bayes_factor_type, "LogBF10")) bf_title else "BF"
    cols <- list(
      jaspNg::jasp_col("sampleSize", sprintf("n = %d", n), "string"),
      jaspNg::jasp_col("nCovariates", "Number of covariates", "int"),
      jaspNg::jasp_col("R2", "R\u00b2", "number"),
      jaspNg::jasp_col("BF", col_bf_lbl, "number"),
      jaspNg::jasp_col("error", "error %", "number")
    )
    rows <- list(
      list(
        sampleSize  = "Null model",
        nCovariates = as.integer(p0),
        R2          = as.numeric(r2_0),
        BF          = bf_h0,
        error       = as.numeric(h0$properror)
      ),
      list(
        sampleSize  = "Alternative model",
        nCovariates = as.integer(p1),
        R2          = as.numeric(r2_1),
        BF          = bf_h1,
        error       = as.numeric(h1$properror)
      )
    )
    report$table("regressionTable", "Model Comparison", columns = cols, rows = rows, footnotes = notes)
  } else {
    log_bf10 <- h1$log_bf10
    bf10     <- h1$bf10
    cols <- list(
      jaspNg::jasp_col("sampleSize", "n", "int"),
      jaspNg::jasp_col("nCovariates", "Number of covariates", "int"),
      jaspNg::jasp_col("R2", "R\u00b2", "number"),
      jaspNg::jasp_col("BF", bf_title, "number"),
      jaspNg::jasp_col("error", "error %", "number")
    )
    rows <- list(
      list(
        sampleSize  = as.integer(n),
        nCovariates = as.integer(p1),
        R2          = as.numeric(r2_1),
        BF          = .ss_recode_bf(bf10, opts$bayes_factor_type, log_bf10 = log_bf10),
        error       = as.numeric(h1$properror)
      )
    )
    report$table("regressionTable", "Bayesian Linear Regression", columns = cols, rows = rows, footnotes = notes)
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    rob <- .ss_reg_rob_step(n, p1, r2_1, p0, r2_0, compare_null, rscale)
    spec_rob <- .ss_plot_bf_robustness(
      rscale        = rob$rscale,
      bf10          = rob$bf10,
      log_bf10      = rob$log_bf10,
      user_rscale   = rscale,
      user_bf10     = bf10,
      user_log_bf10 = log_bf10,
      hypothesis    = "two-sided",
      bf_type       = opts$bayes_factor_type,
      show_info     = opts$bf_robustness_plot_additional_info,
      x_title       = "r scale",
      width         = 480L,
      height        = 320L
    )
    report$plot("bfRobustnessPlot", "Robustness Plot", spec_rob, width = 480L, height = 320L)
  }

  report
}
