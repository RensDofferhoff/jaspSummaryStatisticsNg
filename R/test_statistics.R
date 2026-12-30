# 1. Classical Test Statistics (`SummaryStatsTestStatistics`)

SummaryStatsTestStatisticsOptions <- jaspNg::jasp_options(
  test_type      = jaspNg::opt_enum(c("z", "t", "chi2", "f"), default = "z"),
  z_statistic    = jaspNg::opt_number(default = 0.0),
  t_statistic    = jaspNg::opt_number(default = 0.0),
  t_df           = jaspNg::opt_int(default = 1L, min = 1L),
  chi2_statistic = jaspNg::opt_number(default = 0.0, min = 0.0),
  chi2_df        = jaspNg::opt_int(default = 1L, min = 1L),
  f_statistic    = jaspNg::opt_number(default = 0.0, min = 0.0),
  f_df1          = jaspNg::opt_int(default = 1L, min = 1L),
  f_df2          = jaspNg::opt_int(default = 1L, min = 1L),
  alternative    = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided")
)

.ss_test_stat_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(test_type, statistic, df1, df2, alternative) {
    stat <- as.numeric(statistic)[1L]
    if (identical(test_type, "z")) {
      p_val <- if (identical(alternative, "twoSided")) {
        2.0 * stats::pnorm(-abs(stat))
      } else if (identical(alternative, "greater")) {
        stats::pnorm(stat, lower.tail = FALSE)
      } else {
        stats::pnorm(stat, lower.tail = TRUE)
      }
      return(list(test_type = "z", statistic = stat, p_value = as.numeric(p_val)))
    }
    if (identical(test_type, "t")) {
      df_v <- as.integer(df1)[1L]
      p_val <- if (identical(alternative, "twoSided")) {
        2.0 * stats::pt(-abs(stat), df = df_v)
      } else if (identical(alternative, "greater")) {
        stats::pt(stat, df = df_v, lower.tail = FALSE)
      } else {
        stats::pt(stat, df = df_v, lower.tail = TRUE)
      }
      return(list(test_type = "t", statistic = stat, df = df_v, p_value = as.numeric(p_val)))
    }
    if (identical(test_type, "chi2")) {
      df_v <- as.integer(df1)[1L]
      p_val <- stats::pchisq(stat, df = df_v, lower.tail = FALSE)
      return(list(test_type = "\u03c7\u00b2", statistic = stat, df = df_v, p_value = as.numeric(p_val)))
    }
    d1 <- as.integer(df1)[1L]
    d2 <- as.integer(df2)[1L]
    p_val <- stats::pf(stat, df1 = d1, df2 = d2, lower.tail = FALSE)
    list(test_type = "F", statistic = stat, df1 = d1, df2 = d2, p_value = as.numeric(p_val))
  }

#' Classical Test Statistics from summary z, t, chi-squared, or F statistics.
#' @export
SummaryStatsTestStatistics <- jaspNg::jasp_analysis(
  "SummaryStatsTestStatistics",
  options    = SummaryStatsTestStatisticsOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()
  tt <- opts$test_type
  alt <- opts$alternative

  if (identical(tt, "z")) {
    res <- .ss_test_stat_step("z", opts$z_statistic, NULL, NULL, alt)
    cols <- list(
      jaspNg::jasp_col("testType", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
    row <- list(testType = res$test_type, statistic = res$statistic, pValue = res$p_value)
  } else if (identical(tt, "t")) {
    res <- .ss_test_stat_step("t", opts$t_statistic, opts$t_df, NULL, alt)
    cols <- list(
      jaspNg::jasp_col("testType", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
    row <- list(testType = res$test_type, statistic = res$statistic, df = res$df, pValue = res$p_value)
  } else if (identical(tt, "chi2")) {
    res <- .ss_test_stat_step("chi2", opts$chi2_statistic, opts$chi2_df, NULL, "greater")
    cols <- list(
      jaspNg::jasp_col("testType", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
    row <- list(testType = res$test_type, statistic = res$statistic, df = res$df, pValue = res$p_value)
  } else {
    res <- .ss_test_stat_step("f", opts$f_statistic, opts$f_df1, opts$f_df2, "greater")
    cols <- list(
      jaspNg::jasp_col("testType", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number"),
      jaspNg::jasp_col("df1", "df1", "int"),
      jaspNg::jasp_col("df2", "df2", "int"),
      jaspNg::jasp_col("pValue", "p", "pvalue")
    )
    row <- list(
      testType  = res$test_type,
      statistic = res$statistic,
      df1       = res$df1,
      df2       = res$df2,
      pValue    = res$p_value
    )
  }

  notes <- character(0)
  if (tt %in% c("z", "t") && identical(alt, "greater")) {
    notes <- c(notes, "One-sided alternative hypothesis: greater.")
  } else if (tt %in% c("z", "t") && identical(alt, "less")) {
    notes <- c(notes, "One-sided alternative hypothesis: less.")
  }
  if (!is.finite(row$pValue)) {
    notes <- c(notes, "p-value could not be computed.")
  }

  report$table(
    id        = "testStatisticsTable",
    title     = "Test Statistics",
    columns   = cols,
    rows      = list(row),
    footnotes = .ss_make_footnotes(notes)
  )
  report
}
