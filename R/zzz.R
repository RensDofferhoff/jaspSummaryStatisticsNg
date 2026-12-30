#' Module descriptor for `jaspSummaryStatisticsNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspSummaryStatisticsNg",
  version  = "0.1.0",
  analyses = list(
    SummaryStatsTestStatistics                 = SummaryStatsTestStatistics,
    SummaryStatsTTestBayesianIndependentSamples = SummaryStatsTTestBayesianIndependentSamples,
    SummaryStatsTTestBayesianPairedSamples     = SummaryStatsTTestBayesianPairedSamples,
    SummaryStatsTTestBayesianOneSample         = SummaryStatsTTestBayesianOneSample,
    SummaryStatsCorrelationBayesianPairs       = SummaryStatsCorrelationBayesianPairs,
    SummaryStatsRegressionLinearBayesian       = SummaryStatsRegressionLinearBayesian,
    SummaryStatsBinomialTestBayesian           = SummaryStatsBinomialTestBayesian,
    SummaryStatsABTestBayesian                 = SummaryStatsABTestBayesian,
    SummaryStatsBayesianZTest                  = SummaryStatsBayesianZTest,
    SummaryStatsGeneralBayesianTests           = SummaryStatsGeneralBayesianTests
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
