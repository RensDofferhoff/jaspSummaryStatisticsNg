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
      return(list(test_type = "z", statistic = stat, p_value = .ss_p_value_from_stat(stat, df = Inf)[[alternative]]))
    }
    if (identical(test_type, "t")) {
      df_v <- as.integer(df1)[1L]
      return(list(test_type = "t", statistic = stat, df = df_v, p_value = .ss_p_value_from_stat(stat, df = df_v)[[alternative]]))
    }
    if (identical(test_type, "chi2")) {
      df_v <- as.integer(df1)[1L]
      return(list(test_type = "\u03c7\u00b2", statistic = stat, df = df_v,
                  p_value = as.numeric(stats::pchisq(stat, df = df_v, lower.tail = FALSE))))
    }
    d1 <- as.integer(df1)[1L]
    d2 <- as.integer(df2)[1L]
    list(test_type = "F", statistic = stat, df1 = d1, df2 = d2,
         p_value = as.numeric(stats::pf(stat, df1 = d1, df2 = d2, lower.tail = FALSE)))
  }

#' Classical Test Statistics from summary z, t, chi-squared, or F statistics.
#' @export
SummaryStatsTestStatistics <- jaspNg::jasp_analysis(
  "SummaryStatsTestStatistics",
  options    = SummaryStatsTestStatisticsOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()
  tt  <- opts$test_type
  alt <- opts$alternative

  args <- switch(tt,
    z    = list(stat = opts$z_statistic, df1 = NULL, df2 = NULL, alt = alt),
    t    = list(stat = opts$t_statistic, df1 = opts$t_df, df2 = NULL, alt = alt),
    chi2 = list(stat = opts$chi2_statistic, df1 = opts$chi2_df, df2 = NULL, alt = "greater"),
    f    = list(stat = opts$f_statistic, df1 = opts$f_df1, df2 = opts$f_df2, alt = "greater")
  )
  res <- .ss_test_stat_step(tt, args$stat, args$df1, args$df2, args$alt)

  df_cols <- if (tt %in% c("t", "chi2")) {
    list(jaspNg::jasp_col("df", "df", "int"))
  } else if (identical(tt, "f")) {
    list(jaspNg::jasp_col("df1", "df1", "int"), jaspNg::jasp_col("df2", "df2", "int"))
  } else {
    list()
  }
  cols <- c(
    list(
      jaspNg::jasp_col("testType", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number")
    ),
    df_cols,
    list(jaspNg::jasp_col("pValue", "p", "pvalue"))
  )

  row <- list(testType = res$test_type, statistic = res$statistic, pValue = res$p_value)
  if (!is.null(res$df))  row$df  <- res$df
  if (!is.null(res$df1)) row$df1 <- res$df1
  if (!is.null(res$df2)) row$df2 <- res$df2

  notes <- c(
    if (tt %in% c("z", "t") && alt %in% c("greater", "less")) {
      sprintf("One-sided alternative hypothesis: %s.", alt)
    },
    if (!is.finite(row$pValue)) "p-value could not be computed."
  )

  report$table(
    id        = "testStatisticsTable",
    title     = "Test Statistics",
    columns   = cols,
    rows      = list(row),
    footnotes = notes
  )
  report
}
