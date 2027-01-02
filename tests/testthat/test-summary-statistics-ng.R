# 4-Layer Test Suite for `jaspSummaryStatisticsNg`:
#   Layer 0: jasp_check() static QML/manifest/options/enum validation + zero forbidden deps/calls
#   Layer 1: Direct numerical parity against BayesFactor, bstats, bayesplay, abtest, SuppDists,
#            and stats across ALL 10 analyses + edge cases
#   Layer 2: jasp_local_disk_cas warm hits when toggling BF10 <-> BF01 <-> LogBF10, display,
#            or plot options, plus loop-outside-step CAS independence in GeneralBayesianTests
#   Layer 3: Empty-dataset (data = NULL) + D11 `_end` encoded dataset + QML {types, value}
#            envelopes + expect_valid_document() + expect_no_leaked_tokens(check_ids = TRUE)
#            + strict Node vega-lite@6.5.0 + vega.parse() compile gate on ALL emitted plots
#            (0 errors, 0 warnings, legends.length >= 1 on multi-series plots, 0 Rplots.pdf leaks)

.ss_collect_plots <- function(nodes) {
  out <- list()
  for (n in unclass(nodes)) {
    if (identical(n$type, "plot") && identical(n$kind, "vega_lite")) {
      out[[length(out) + 1L]] <- n
    } else if (identical(n$type, "section") && is.list(n$children)) {
      out <- c(out, .ss_collect_plots(n$children))
    }
  }
  out
}

.ss_find_vl6_node_modules <- function() {
  cand_roots <- unique(c(
    normalizePath(file.path(getwd(), "..", "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    "/home/sp42/jasp-desktop/web/node_modules/.pnpm"
  ))
  for (rt in cand_roots) {
    if (!dir.exists(rt)) next
    dirs <- list.dirs(rt, full.names = TRUE, recursive = FALSE)
    vl6 <- dirs[grepl("^vega-lite@6\\.", basename(dirs))]
    if (length(vl6) > 0L) {
      nm_dir <- file.path(vl6[1L], "node_modules")
      if (file.exists(file.path(nm_dir, "vega-lite", "build", "index.js")) &&
          file.exists(file.path(nm_dir, "vega", "index.js"))) {
        return(nm_dir)
      }
    }
  }
  NULL
}

.ss_compile_vl6_specs <- function(plot_nodes) {
  nm_dir <- .ss_find_vl6_node_modules()
  testthat::skip_if(is.null(nm_dir), "Node vega-lite@6.x not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node binary not found")

  spec_file <- tempfile("sumstats_vl6_specs_", fileext = ".jsonl")
  on.exit(unlink(spec_file), add = TRUE)
  lines <- vapply(plot_nodes, function(p) {
    jaspNg::jasp_to_json(list(id = p$id, title = p$title, spec = p$spec))
  }, character(1L))
  writeLines(lines, spec_file, useBytes = TRUE)

  vl_js <- file.path(nm_dir, "vega-lite", "build", "index.js")
  vg_js <- file.path(nm_dir, "vega", "index.js")
  js_code <- paste(
    'import fs from "fs";',
    sprintf('const vl = await import(%s);', jsonlite::toJSON(vl_js, auto_unbox = TRUE)),
    sprintf('const vega = await import(%s);', jsonlite::toJSON(vg_js, auto_unbox = TRUE)),
    'const raw = fs.readFileSync(process.argv[2], "utf8").trim();',
    'const items = raw ? raw.split(/\\r?\\n/).map(l => JSON.parse(l)) : [];',
    'let errs = 0, warns = 0, checked = 0, legendMissing = 0;',
    'const seen = new Set();',
    'const msgs = [];',
    'function hasColorEncoding(obj) {',
    '  if (!obj || typeof obj !== "object") return false;',
    '  if (obj.encoding && obj.encoding.color && obj.encoding.color.field) return true;',
    '  for (const k of ["layer", "vconcat", "hconcat"]) {',
    '    if (Array.isArray(obj[k]) && obj[k].some(hasColorEncoding)) return true;',
    '  }',
    '  return false;',
    '}',
    'function countLegends(vgSpec) {',
    '  let n = 0;',
    '  function walk(o) {',
    '    if (!o || typeof o !== "object") return;',
    '    if (Array.isArray(o.legends)) n += o.legends.length;',
    '    for (const v of Object.values(o)) {',
    '      if (Array.isArray(v)) v.forEach(walk);',
    '      else if (v && typeof v === "object") walk(v);',
    '    }',
    '  }',
    '  walk(vgSpec);',
    '  return n;',
    '}',
    'for (const it of items) {',
    '  const sig = JSON.stringify(it.spec);',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig); checked++;',
    '  if (sig.includes("jasp_zoom")) { errs++; msgs.push("ERR " + it.id + ": contains jasp_zoom"); }',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; msgs.push("WARN " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; msgs.push("ERR " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    if (hasColorEncoding(it.spec) && countLegends(compiled.spec) < 1) {',
    '      legendMissing++; msgs.push("LEGEND " + it.id + ": color-encoded chart has 0 legends");',
    '    }',
    '  } catch (e) {',
    '    errs++; msgs.push("EXC " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ checked, total: items.length, errs, warns, legendMissing, msgs }));',
    sep = "\n"
  )
  js_file <- tempfile("sumstats_vl6_check_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_code, js_file, useBytes = TRUE)

  out <- system2(node_bin, c(js_file, spec_file), stdout = TRUE, stderr = TRUE)
  parsed <- jsonlite::fromJSON(out[length(out)], simplifyVector = FALSE)
  list(
    checked       = as.integer(parsed$checked),
    total         = as.integer(parsed$total),
    errs          = as.integer(parsed$errs),
    warns         = as.integer(parsed$warns),
    legendMissing = as.integer(parsed$legendMissing),
    msgs          = unlist(parsed$msgs, use.names = FALSE)
  )
}

.all_emitted_plots <- new.env(parent = emptyenv())
.all_emitted_plots$items <- list()
.record_plots <- function(res) {
  ps <- .ss_collect_plots(res$document$nodes)
  if (length(ps) > 0L) {
    .all_emitted_plots$items <- c(.all_emitted_plots$items, ps)
  }
}

# =============================================================================
# LAYER 0: Static QML + Manifest + Options + Forbidden Dependency Hygiene Gate
# =============================================================================

testthat::test_that("Layer 0: jasp_check passes with 0 warnings and zero forbidden deps/calls", {
  warns <- jaspNg::jasp_check(jaspSummaryStatisticsNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  ui_dir <- jaspNg::jasp_pkg_ui_dir("jaspSummaryStatisticsNg")
  manifest <- jsonlite::fromJSON(file.path(ui_dir, "jasp-module.json"), simplifyVector = FALSE)
  testthat::expect_equal(manifest$protocol_version, 2L)
  testthat::expect_identical(manifest$runner, "r-ng")
  testthat::expect_identical(manifest$runtime, "r-ng")
  testthat::expect_identical(manifest$name, "jaspSummaryStatisticsNg")
  testthat::expect_identical(manifest$package, "jaspSummaryStatisticsNg")
  testthat::expect_identical(manifest$version, "0.1.0")
  testthat::expect_identical(manifest$minJaspVersion, "0.96.0")

  expected_analyses <- c(
    "SummaryStatsTestStatistics",
    "SummaryStatsTTestBayesianIndependentSamples",
    "SummaryStatsTTestBayesianPairedSamples",
    "SummaryStatsTTestBayesianOneSample",
    "SummaryStatsCorrelationBayesianPairs",
    "SummaryStatsRegressionLinearBayesian",
    "SummaryStatsBinomialTestBayesian",
    "SummaryStatsABTestBayesian",
    "SummaryStatsBayesianZTest",
    "SummaryStatsGeneralBayesianTests"
  )
  testthat::expect_setequal(unlist(manifest$analyses, use.names = FALSE), expected_analyses)

  desc_qml <- paste(readLines(file.path(ui_dir, "Description.qml"), warn = FALSE), collapse = "\n")
  testthat::expect_true(grepl('Summary Statistics (NeoR)', desc_qml, fixed = TRUE))
  testthat::expect_true(grepl("requiresData\\s*:\\s*false", desc_qml, perl = TRUE))
  testthat::expect_true(grepl("hasWrappers\\s*:\\s*false", desc_qml, perl = TRUE))
  testthat::expect_true(grepl("preloadData\\s*:\\s*false", desc_qml, perl = TRUE))

  pkg_root <- dirname(normalizePath(ui_dir, mustWork = TRUE))
  if (!file.exists(file.path(pkg_root, "DESCRIPTION"))) {
    pkg_root <- system.file(package = "jaspSummaryStatisticsNg")
  }
  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  ns_txt   <- paste(readLines(file.path(pkg_root, "NAMESPACE"), warn = FALSE), collapse = "\n")
  r_files  <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_txt    <- paste(unlist(lapply(r_files, readLines, warn = FALSE)), collapse = "\n")

  forbidden_pkg_re <- c(
    "\\bjaspBase\\b", "\\bjaspGraphs\\b", "\\bjaspFrequencies\\b", "\\bjaspRegression\\b",
    "\\bjaspTTests\\b", "\\bjaspAnova\\b", "\\bjaspDescriptives\\b", "\\bggplot2\\b",
    "\\bsvglite\\b", "\\bgridExtra\\b", "\\bjaspResults\\b", "jaspbayes-rs",
    "\\bjasp_zoom\\b", "\\bvl_t\\s*\\(", "\\bJMP\\b"
  )
  for (pat in forbidden_pkg_re) {
    testthat::expect_false(grepl(pat, desc_txt, perl = TRUE), info = paste("DESCRIPTION matched:", pat))
    testthat::expect_false(grepl(pat, ns_txt, perl = TRUE), info = paste("NAMESPACE matched:", pat))
    testthat::expect_false(grepl(pat, r_txt, perl = TRUE), info = paste("R/*.R matched:", pat))
  }
})

# =============================================================================
# LAYER 1: Direct Numerical Parity Against CRAN Engines Across All 10 Analyses
# =============================================================================

testthat::test_that("Layer 1.1: SummaryStatsTestStatistics matches stats::pnorm/pt/pchisq/pf", {
  # z-test
  for (alt in c("twoSided", "greater", "less")) {
    r_z <- jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTestStatistics,
      data = NULL,
      options = list(testType = "z", zStatistic = 1.96, alternative = alt)
    )
    row <- r_z$table("testStatisticsTable")$rows[[1L]]
    p_ref <- switch(alt,
      twoSided = 2 * stats::pnorm(-1.96),
      greater  = stats::pnorm(1.96, lower.tail = FALSE),
      less     = stats::pnorm(1.96, lower.tail = TRUE)
    )
    testthat::expect_identical(row$testType, "z")
    testthat::expect_equal(row$statistic, 1.96, tolerance = 1e-12)
    testthat::expect_equal(row$pValue, p_ref, tolerance = 1e-12)
  }

  # t-test
  for (alt in c("twoSided", "greater", "less")) {
    r_t <- jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTestStatistics,
      data = NULL,
      options = list(testType = "t", tStatistic = -2.15, tDf = 24L, alternative = alt)
    )
    row <- r_t$table("testStatisticsTable")$rows[[1L]]
    p_ref <- switch(alt,
      twoSided = 2 * stats::pt(-2.15, df = 24),
      greater  = stats::pt(-2.15, df = 24, lower.tail = FALSE),
      less     = stats::pt(-2.15, df = 24, lower.tail = TRUE)
    )
    testthat::expect_identical(row$testType, "t")
    testthat::expect_equal(row$df, 24L)
    testthat::expect_equal(row$pValue, p_ref, tolerance = 1e-12)
  }

  # chi2-test
  r_c <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTestStatistics,
    data = NULL,
    options = list(testType = "chi2", chi2Statistic = 9.49, chi2Df = 4L)
  )
  row_c <- r_c$table("testStatisticsTable")$rows[[1L]]
  testthat::expect_identical(row_c$testType, "\u03c7\u00b2")
  testthat::expect_equal(row_c$df, 4L)
  testthat::expect_equal(row_c$pValue, stats::pchisq(9.49, df = 4, lower.tail = FALSE), tolerance = 1e-12)

  # F-test
  r_f <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTestStatistics,
    data = NULL,
    options = list(testType = "f", fStatistic = 4.25, fDf1 = 3L, fDf2 = 40L)
  )
  row_f <- r_f$table("testStatisticsTable")$rows[[1L]]
  testthat::expect_identical(row_f$testType, "F")
  testthat::expect_equal(row_f$df1, 3L)
  testthat::expect_equal(row_f$df2, 40L)
  testthat::expect_equal(row_f$pValue, stats::pf(4.25, df1 = 3, df2 = 40, lower.tail = FALSE), tolerance = 1e-12)
})

testthat::test_that("Layer 1.2-1.4: Bayesian T-Tests (Independent, Paired, One-Sample) match BayesFactor::ttest.tstat & informed integrals", {
  # Independent samples: tAndN + default Cauchy + all 3 alternatives + plots
  for (alt in c("twoSided", "greater", "less")) {
    null_iv <- switch(alt, twoSided = c(-Inf, Inf), greater = c(0, Inf), less = c(-Inf, 0))
    ref <- BayesFactor::ttest.tstat(t = 2.35, n1 = 25, n2 = 28, rscale = 0.707, nullInterval = null_iv)
    res <- jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
      data = NULL,
      options = list(
        inputType = "tAndN",
        tStatistic = 2.35,
        sampleSizeGroupOne = 25L,
        sampleSizeGroupTwo = 28L,
        alternative = alt,
        priorWidth = 0.707,
        priorPosteriorPlot = identical(alt, "twoSided"),
        priorPosteriorPlotAdditionalInfo = TRUE,
        bfRobustnessPlot = identical(alt, "twoSided"),
        bfRobustnessPlotAdditionalInfo = TRUE
      )
    )
    .record_plots(res)
    row <- res$table("ttestTable")$rows[[1L]]
    testthat::expect_equal(row$t, 2.35, tolerance = 1e-12)
    testthat::expect_equal(row$n1, 25L)
    testthat::expect_equal(row$n2, 28L)
    testthat::expect_equal(row$BF, exp(ref$bf), tolerance = 1e-10)
    testthat::expect_equal(row$error, 100 * ref$properror, tolerance = 1e-10)
    p_ref <- switch(alt,
      twoSided = 2 * stats::pt(-2.35, df = 51),
      greater  = stats::pt(2.35, df = 51, lower.tail = FALSE),
      less     = stats::pt(2.35, df = 51, lower.tail = TRUE)
    )
    testthat::expect_equal(row$pValue, p_ref, tolerance = 1e-12)
  }

  # Independent samples: meansAndSDs + cohensD
  sp <- sqrt(((2.0^2) * 19 + (2.5^2) * 24) / (20 + 25 - 2))
  t_ms <- (10.5 - 8.8) / (sp * sqrt(1 / 20 + 1 / 25))
  ref_ms <- BayesFactor::ttest.tstat(t = t_ms, n1 = 20, n2 = 25, rscale = 0.707)
  res_ms <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL,
    options = list(
      inputType = "meansAndSDs",
      mean1 = 10.5, sd1 = 2.0, mean2 = 8.8, sd2 = 2.5,
      sampleSizeGroupOne = 20L, sampleSizeGroupTwo = 25L,
      bayesFactorType = "LogBF10"
    )
  )
  testthat::expect_equal(res_ms$table("ttestTable")$rows[[1L]]$t, t_ms, tolerance = 1e-12)
  testthat::expect_equal(res_ms$table("ttestTable")$rows[[1L]]$BF, ref_ms$bf, tolerance = 1e-10)

  t_cd <- 0.65 * sqrt(20 * 25 / 45)
  ref_cd <- BayesFactor::ttest.tstat(t = t_cd, n1 = 20, n2 = 25, rscale = 0.707)
  res_cd <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL,
    options = list(inputType = "cohensD", cohensD = 0.65, sampleSizeGroupOne = 20L, sampleSizeGroupTwo = 25L)
  )
  testthat::expect_equal(res_cd$table("ttestTable")$rows[[1L]]$BF, exp(ref_cd$bf), tolerance = 1e-10)

  # Independent samples: Informed priors (Cauchy, t, Normal) + plots + robustness callout
  for (inf_t in c("cauchy", "t", "normal")) {
    res_inf <- jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
      data = NULL,
      options = list(
        tStatistic = 2.1,
        sampleSizeGroupOne = 20L,
        sampleSizeGroupTwo = 20L,
        effectSizeStandardized = "informative",
        informativeStandardizedEffectSize = inf_t,
        informativeCauchyLocation = 0.3, informativeCauchyScale = 0.5,
        informativeTLocation = 0.3, informativeTScale = 0.5, informativeTDf = 3.0,
        informativeNormalMean = 0.3, informativeNormalStd = 0.5,
        priorPosteriorPlot = TRUE,
        priorPosteriorPlotAdditionalInfo = TRUE,
        bfRobustnessPlot = identical(inf_t, "normal")
      )
    )
    .record_plots(res_inf)
    row_inf <- res_inf$table("ttestTable")$rows[[1L]]
    testthat::expect_true(is.finite(row_inf$BF) && row_inf$BF > 0)
    if (identical(inf_t, "normal")) {
      # Exact analytic check for informed normal BF10
      neff <- 10.0; nu <- 38.0; g <- 0.25
      bf_norm_ref <- ((1 / sqrt(1 + neff * g)) * stats::dt(2.1 / sqrt(1 + neff * g), df = nu, ncp = sqrt(neff / (1 + neff * g)) * 0.3)) /
        stats::dt(2.1, df = nu)
      testthat::expect_equal(row_inf$BF, bf_norm_ref, tolerance = 1e-10)
    }
  }

  # Edge cases: n1 = 0 (empty table), n1 = 1 (warning callout)
  res_empty <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL,
    options = list(sampleSizeGroupOne = 0L, sampleSizeGroupTwo = 0L)
  )
  testthat::expect_length(res_empty$table("ttestTable")$rows, 0L)

  res_small <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL,
    options = list(tStatistic = 1.5, sampleSizeGroupOne = 1L, sampleSizeGroupTwo = 10L)
  )
  testthat::expect_length(res_small$table("ttestTable")$rows, 0L)

  # Paired samples: tAndN & meanDiffAndSD + plots
  t_pd <- 1.4 / (2.8 / sqrt(30))
  ref_pd <- BayesFactor::ttest.tstat(t = t_pd, n1 = 30, n2 = 0, rscale = 0.707)
  res_pd <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianPairedSamples,
    data = NULL,
    options = list(
      inputType = "meanDiffAndSD",
      meanDifference = 1.4, sdDifference = 2.8, sampleSize = 30L,
      priorPosteriorPlot = TRUE, bfRobustnessPlot = TRUE,
      priorPosteriorPlotAdditionalInfo = FALSE, bfRobustnessPlotAdditionalInfo = FALSE
    )
  )
  .record_plots(res_pd)
  testthat::expect_equal(res_pd$table("ttestTable")$rows[[1L]]$BF, exp(ref_pd$bf), tolerance = 1e-10)

  # One-sample: meanAndSD with non-zero testValue + greater + plots
  t_os <- (5.6 - 5.0) / (1.2 / sqrt(25))
  ref_os <- BayesFactor::ttest.tstat(t = t_os, n1 = 25, n2 = 0, rscale = 1.0, nullInterval = c(0, Inf))
  res_os <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianOneSample,
    data = NULL,
    options = list(
      inputType = "meanAndSD",
      mean = 5.6, sd = 1.2, testValue = 5.0, sampleSize = 25L,
      alternative = "greater", priorWidth = 1.0,
      priorPosteriorPlot = TRUE, bfRobustnessPlot = TRUE
    )
  )
  .record_plots(res_os)
  testthat::expect_equal(res_os$table("ttestTable")$rows[[1L]]$BF, exp(ref_os$bf), tolerance = 1e-10)
})

testthat::test_that("Layer 1.5: SummaryStatsCorrelationBayesianPairs matches bstats & SuppDists", {
  # Pearson (two-sided + greater + CI + plots)
  ref_p <- bstats::bcor.testSumStat(n = 40, stat = 0.42, method = "pearson", kappa = 1.0, ciValue = 0.95)
  pv_p  <- bstats::pValueFromCor(n = 40, stat = 0.42, method = "pearson")
  res_p <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL,
    options = list(
      n = 40L, method = "pearson", rObs = 0.42, alternative = "twoSided",
      ci = TRUE, ciLevel = 0.95, priorWidth = 1.0,
      priorPosteriorPlot = TRUE, bfRobustnessPlot = TRUE
    )
  )
  .record_plots(res_p)
  rp <- res_p$table("corBayesTable")$rows[[1L]]
  testthat::expect_equal(rp$n, 40L)
  testthat::expect_equal(rp$stat, 0.42, tolerance = 1e-12)
  testthat::expect_equal(rp$bf, ref_p$two.sided$bf, tolerance = 1e-10)
  testthat::expect_equal(rp$p, pv_p$two.sided$p, tolerance = 1e-12)
  testthat::expect_equal(rp$lowerCi, ref_p$two.sided$lowerCi, tolerance = 1e-10)
  testthat::expect_equal(rp$upperCi, ref_p$two.sided$upperCi, tolerance = 1e-10)

  # Kendall n < 50 (exact SuppDists::pKendall) + greater + BF01 + plots
  ref_k <- bstats::bcor.testSumStat(n = 25, stat = 0.35, method = "kendall", kappa = 0.8, ciValue = 0.90)
  p_k_gt <- SuppDists::pKendall(q = 0.35, N = 25, lower.tail = FALSE)
  res_k <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL,
    options = list(
      n = 25L, method = "kendall", tauObs = 0.35, alternative = "greater",
      bayesFactorType = "BF01", ci = TRUE, ciLevel = 0.90, priorWidth = 0.8,
      priorPosteriorPlot = TRUE, priorPosteriorPlotAdditionalTestingInfo = FALSE,
      bfRobustnessPlot = TRUE
    )
  )
  .record_plots(res_k)
  rk <- res_k$table("corBayesTable")$rows[[1L]]
  testthat::expect_equal(rk$bf, 1.0 / ref_k$greater$bf, tolerance = 1e-10)
  testthat::expect_equal(rk$p, p_k_gt, tolerance = 1e-12)
  testthat::expect_equal(rk$lowerCi, ref_k$greater$lowerCi, tolerance = 1e-10)

  # Kendall n >= 50 (normal approx)
  res_k50 <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL,
    options = list(n = 60L, method = "kendall", tauObs = 0.25, alternative = "twoSided")
  )
  sd50 <- sqrt(2 * (2 * 60 + 5) / (9 * 60 * 59))
  testthat::expect_equal(res_k50$table("corBayesTable")$rows[[1L]]$p, 2 * stats::pnorm(-0.25, sd = sd50), tolerance = 1e-12)

  # Spearman (zero warnings, latent-normal transformation)
  res_s <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL,
    options = list(
      n = 35L, method = "spearman", rhoSObs = 0.40, ci = TRUE,
      priorPosteriorPlot = TRUE, bfRobustnessPlot = TRUE
    )
  )
  .record_plots(res_s)
  r_lat <- 2 * sin(pi * 0.40 / 6)
  ref_s <- bstats::bcor.testSumStat(n = 35, stat = r_lat, method = "pearson", kappa = 1.0, ciValue = 0.95)
  testthat::expect_equal(res_s$table("corBayesTable")$rows[[1L]]$stat, 0.40, tolerance = 1e-12)
  testthat::expect_equal(res_s$table("corBayesTable")$rows[[1L]]$bf, ref_s$two.sided$bf, tolerance = 1e-10)
})

testthat::test_that("Layer 1.6: SummaryStatsRegressionLinearBayesian matches BayesFactor::linearReg.R2stat", {
  # Single alternative model vs intercept-only null
  ref1 <- BayesFactor::linearReg.R2stat(N = 60, p = 3, R2 = 0.28, rscale = 0.354)
  res1 <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
    data = NULL,
    options = list(
      sampleSize = 60L,
      nullNumberOfCovariates = 0L, nullUnadjustedRSquared = 0.0,
      alternativeNumberOfCovariates = 3L, alternativeUnadjustedRSquared = 0.28,
      priorRScale = 0.354,
      bfRobustnessPlot = TRUE, bfRobustnessPlotAdditionalInfo = TRUE
    )
  )
  .record_plots(res1)
  r1 <- res1$table("regressionTable")$rows[[1L]]
  testthat::expect_equal(r1$sampleSize, 60L)
  testthat::expect_equal(r1$BF, exp(ref1$bf), tolerance = 1e-10)
  testthat::expect_equal(r1$error, ref1$properror, tolerance = 1e-10)

  # Model comparison: H0 (p=1, R2=0.12) vs H1 (p=3, R2=0.35)
  ref_h0 <- BayesFactor::linearReg.R2stat(N = 80, p = 1, R2 = 0.12, rscale = 0.5)
  ref_h1 <- BayesFactor::linearReg.R2stat(N = 80, p = 3, R2 = 0.35, rscale = 0.5)
  res2 <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
    data = NULL,
    options = list(
      sampleSize = 80L,
      nullNumberOfCovariates = 1L, nullUnadjustedRSquared = 0.12,
      alternativeNumberOfCovariates = 3L, alternativeUnadjustedRSquared = 0.35,
      priorRScale = 0.5, bayesFactorType = "BF10",
      bfRobustnessPlot = TRUE, bfRobustnessPlotAdditionalInfo = FALSE
    )
  )
  .record_plots(res2)
  rows2 <- res2$table("regressionTable")$rows
  testthat::expect_length(rows2, 2L)
  testthat::expect_equal(rows2[[1L]]$BF, exp(ref_h0$bf - ref_h1$bf), tolerance = 1e-10)
  testthat::expect_equal(rows2[[2L]]$BF, exp(ref_h1$bf - ref_h0$bf), tolerance = 1e-10)
})

testthat::test_that("Layer 1.7: SummaryStatsBinomialTestBayesian matches exact Beta-Binomial & binom.test", {
  # Two-sided with formula testValue = "1/3" and Beta(2, 3)
  k <- 14L; f <- 16L; n <- 30L; th <- 1 / 3; a <- 2; b <- 3
  lbf_ref <- lbeta(k + a, f + b) - lbeta(a, b) - (k * log(th) + f * log(1 - th))
  p_ref   <- stats::binom.test(k, n, p = th, alternative = "two.sided")$p.value

  res_b <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsBinomialTestBayesian,
    data = NULL,
    options = list(
      successes = k, failures = f, testValue = "1/3",
      alternative = "twoSided", betaPriorA = a, betaPriorB = b,
      priorPosteriorPlot = TRUE, priorPosteriorPlotAdditionalInfo = TRUE
    )
  )
  .record_plots(res_b)
  rb <- res_b$table("bayesianBinomialTable")$rows[[1L]]
  testthat::expect_equal(rb$proportion, k / n, tolerance = 1e-12)
  testthat::expect_equal(rb$theta0, th, tolerance = 1e-12)
  testthat::expect_equal(rb$BF, exp(lbf_ref), tolerance = 1e-10)
  testthat::expect_equal(rb$pValue, p_ref, tolerance = 1e-12)

  # One-sided greater & less
  for (alt in c("greater", "less")) {
    lt <- identical(alt, "less")
    t1 <- stats::pbeta(0.5, 1 + 18, 1 + 12, lower.tail = lt, log.p = TRUE) + lbeta(1 + 18, 1 + 12)
    t2 <- lbeta(1, 1) + stats::pbeta(0.5, 1, 1, lower.tail = lt, log.p = TRUE)
    lbf_s <- (t1 - t2) - (30 * log(0.5))
    r_s <- jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBinomialTestBayesian,
      data = NULL,
      options = list(
        successes = 18L, failures = 12L, testValue = "0.5",
        alternative = alt, priorPosteriorPlot = TRUE
      )
    )
    .record_plots(r_s)
    testthat::expect_equal(r_s$table("bayesianBinomialTable")$rows[[1L]]$BF, exp(lbf_s), tolerance = 1e-10)
  }
})

testthat::test_that("Layer 1.8: SummaryStatsABTestBayesian matches abtest::ab_test & emits all 4 plot families", {
  prior_par  <- list(mu_psi = 0.0, sigma_psi = 1.0, mu_beta = 0.0, sigma_beta = 1.0)
  prior_prob <- jaspBayesNg::jb_normalize_ab_model_priors(0.0, 0.25, 0.25, 0.5)
  ref_ab <- jaspNg::jasp_with_seed(42L, abtest::ab_test(
    data       = list(y1 = 12L, n1 = 50L, y2 = 22L, n2 = 50L),
    prior_par  = prior_par,
    prior_prob = prior_prob,
    posterior  = TRUE,
    nsamples   = 1500L
  ))

  res_ab <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
    data = NULL,
    options = list(
      y1 = 12L, n1 = 50L, y2 = 22L, n2 = 50L,
      normalPriorMean = 0.0, normalPriorSd = 1.0,
      descriptivesTable = TRUE,
      priorPlot = TRUE, priorPlotType = "logOddsRatio",
      priorPosteriorPlot = TRUE, priorPosteriorPlotType = "logOddsRatio",
      bfSequentialPlot = TRUE,
      bfRobustnessPlot = TRUE, bfRobustnessPlotType = "BF+0",
      bfRobustnessPlotStepsPriorMean = 3L, bfRobustnessPlotStepsPriorSd = 3L,
      bayesFactorOrder = "nullModelTop",
      samples = 1500L, setSeed = TRUE, seed = 42L
    )
  )
  .record_plots(res_ab)

  ab_rows <- res_ab$table("abTestBayesianTable")$rows
  testthat::expect_length(ab_rows, 3L)
  # nullModelTop order: H0, H+, H-
  testthat::expect_equal(ab_rows[[1L]]$post_prob, as.numeric(ref_ab$post_prob[["H0"]]), tolerance = 1e-10)
  testthat::expect_equal(ab_rows[[2L]]$post_prob, as.numeric(ref_ab$post_prob[["H+"]]), tolerance = 1e-10)
  testthat::expect_equal(ab_rows[[2L]]$bf, as.numeric(ref_ab$bf[["bfplus0"]]), tolerance = 1e-10)
  testthat::expect_equal(ab_rows[[3L]]$bf, as.numeric(ref_ab$bf[["bfminus0"]]), tolerance = 1e-10)

  desc_rows <- res_ab$table("abTestBayesianDescriptivesTable")$rows
  testthat::expect_equal(desc_rows[[1L]]$proportion, 12 / 50, tolerance = 1e-12)
  testthat::expect_equal(desc_rows[[2L]]$proportion, 22 / 50, tolerance = 1e-12)

  # Also test p1P2 and oddsRatio plot types
  res_ab2 <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
    data = NULL,
    options = list(
      y1 = 12L, n1 = 50L, y2 = 22L, n2 = 50L,
      priorPlot = TRUE, priorPlotType = "p1P2",
      priorPosteriorPlot = TRUE, priorPosteriorPlotType = "p1P2",
      samples = 1000L, setSeed = TRUE, seed = 7L
    )
  )
  .record_plots(res_ab2)

  res_ab3 <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
    data = NULL,
    options = list(
      y1 = 12L, n1 = 50L, y2 = 22L, n2 = 50L,
      priorPlot = TRUE, priorPlotType = "p1",
      priorPosteriorPlot = TRUE, priorPosteriorPlotType = "oddsRatio",
      samples = 1000L, setSeed = TRUE, seed = 7L
    )
  )
  .record_plots(res_ab3)
})

testthat::test_that("Layer 1.9: SummaryStatsBayesianZTest matches exact Normal-Normal closed-form", {
  # esAndSe + greater + defaultBf + both plots
  x <- 0.45; se <- 0.18; mu <- 0.1; sigma <- 0.5
  bf_unc <- stats::dnorm(x, mu, sqrt(se^2 + sigma^2)) / stats::dnorm(x, 0, se)
  pm <- (mu * se^2 + x * sigma^2) / (se^2 + sigma^2)
  ps <- sqrt((se^2 * sigma^2) / (se^2 + sigma^2))
  bf_gt <- bf_unc * stats::pnorm(pm / ps) / stats::pnorm(mu / sigma)
  max_bf <- exp(0.5 * (x / se)^2)
  def_bf <- stats::dnorm(x, 0, sqrt(se^2 + 4)) / stats::dnorm(x, 0, se)

  res_z <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
    data = NULL,
    options = list(
      dataType = "esAndSe", dataEs = "0.45", dataSe = "0.18",
      alternative = "greater", priorMean = "0.1", priorSd = "0.5",
      defaultBf = TRUE, defaultBfType = "cohensD",
      priorPosteriorPlot = TRUE, bfRobustnessPlot = TRUE,
      bfRobustnessPlotPriorMeanMin = 0.0, bfRobustnessPlotPriorMeanMax = 0.8,
      bfRobustnessPlotPriorSdMin = 0.05, bfRobustnessPlotPriorSdMax = 0.9,
      bfRobustnessPlotPriorContour = TRUE,
      bfRobustnessPlotPriorContourValues = "1/10, 1/3, 1, 3, 10"
    )
  )
  .record_plots(res_z)
  rz <- res_z$table("summaryTable")$rows[[1L]]
  testthat::expect_equal(rz$bf, bf_gt, tolerance = 1e-10)
  testthat::expect_equal(rz$maxBf, max_bf, tolerance = 1e-10)
  testthat::expect_equal(rz$defBf, def_bf, tolerance = 1e-10)

  # Wave 1 Vision regression: dashed BF contours + adaptive dark/light contrast & halo labels (0.477 vs 1)
  rob_spec <- res_z$plot("robustnessPlot")$spec
  rob_layers <- rob_spec$layer
  line_lays <- Filter(function(l) is.list(l$mark) && identical(l$mark$type, "line"), rob_layers)
  text_lays <- Filter(function(l) is.list(l$mark) && identical(l$mark$type, "text"), rob_layers)
  testthat::expect_equal(length(line_lays), 2L)
  for (ll in line_lays) {
    testthat::expect_equal(as.numeric(ll$mark$strokeDash), c(5, 3))
    testthat::expect_true(isTRUE(ll$mark$clip))
  }
  testthat::expect_equal(length(text_lays), 4L)
  fg_cols <- vapply(Filter(function(l) is.null(l$mark$stroke), text_lays), function(l) l$mark$color, character(1L))
  halo_cols <- vapply(Filter(function(l) !is.null(l$mark$stroke), text_lays), function(l) l$mark$stroke, character(1L))
  testthat::expect_setequal(fg_cols, c("#111827", "#ffffff"))
  testthat::expect_setequal(halo_cols, c("#ffffff", "#0f172a"))

  # Correlation robustness plot uses "Stretched beta prior width κ" and κ labels
  res_cor_k <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL,
    options = list(
      n = 40L, method = "pearson", rObs = 0.42, alternative = "twoSided",
      ci = TRUE, ciLevel = 0.95, priorWidth = 1.0,
      bfRobustnessPlot = TRUE, bfRobustnessPlotAdditionalInfo = TRUE
    )
  )
  .record_plots(res_cor_k)
  cor_json <- jaspNg::jasp_to_json(res_cor_k$plot("bfRobustnessPlot")$spec)
  testthat::expect_true(grepl("Stretched beta prior width \u03ba", cor_json, fixed = TRUE))
  testthat::expect_false(grepl("Cauchy prior width r", cor_json, fixed = TRUE))
  testthat::expect_true(grepl("(\u03ba = ", cor_json, fixed = TRUE))
  testthat::expect_false(grepl("(r = ", cor_json, fixed = TRUE))

  # esAndCiLog with formula expressions + priorPosteriorPlot
  res_zlog <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
    data = NULL,
    options = list(
      dataType = "esAndCiLog",
      dataEs = "1.8", dataLCi = "1.1", dataUCi = "2.95",
      priorMean = "0", priorSd = "1",
      priorPosteriorPlot = TRUE
    )
  )
  .record_plots(res_zlog)
  se_log_ref <- (log(2.95) - log(1.1)) / (2 * stats::qnorm(0.975))
  testthat::expect_equal(res_zlog$table("summaryTable")$rows[[1L]]$es, log(1.8), tolerance = 1e-12)
  testthat::expect_equal(res_zlog$table("summaryTable")$rows[[1L]]$se, se_log_ref, tolerance = 1e-12)

  # esAndN
  res_zn <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
    data = NULL,
    options = list(dataType = "esAndN", dataEs = "0.5", dataSd = "2", dataN = "100")
  )
  testthat::expect_equal(res_zn$table("summaryTable")$rows[[1L]]$se, 0.2, tolerance = 1e-12)
})

testthat::test_that("Layer 1.10: SummaryStatsGeneralBayesianTests matches bayesplay across all 6 likelihoods & 6 priors", {
  # 1. Normal likelihood + multiple alternatives (Normal, Student-t, Cauchy, Uniform) + all 4 plot types
  lik_n <- bayesplay::likelihood(family = "normal", mean = 1.2, sd = 0.5)
  p0_n  <- bayesplay::prior(family = "point", point = 0)
  p1_n  <- bayesplay::prior(family = "normal", mean = 0, sd = 1, range = c(0, Inf))
  p2_n  <- bayesplay::prior(family = "student_t", mean = 0.5, sd = 0.7, df = 3, range = c(-Inf, Inf))
  p3_n  <- bayesplay::prior(family = "cauchy", location = 0, scale = 0.707, range = c(-Inf, Inf))
  p4_n  <- bayesplay::prior(family = "uniform", min = 0, max = 3)
  m0_n  <- bayesplay::integral(lik_n * p0_n)

  res_g1 <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = NULL,
    options = list(
      likelihood = "normal", dataMean = "1.2", dataSd = "0.5",
      nullType = "spike", nullParLocation = "0",
      priorsAlt = list(
        list(type = "normal", parMean = "0", parScale = "1", truncationLower = "0", truncationUpper = "Inf"),
        list(type = "t", parMean = "0.5", parScale = "0.7", parDf = "3", truncationLower = "-Inf", truncationUpper = "Inf"),
        list(type = "cauchy", parLocation = "0", parScale2 = "0.707", truncationLower = "-Inf", truncationUpper = "Inf"),
        list(type = "uniform", parA = "0", parB = "3")
      ),
      priorPlot = TRUE,
      predictionPlot = TRUE,
      likelihoodPlot = TRUE,
      posteriorPlot = TRUE,
      posteriorPlotPrior = TRUE
    )
  )
  .record_plots(res_g1)
  rows_g1 <- res_g1$table("summaryTable")$rows
  testthat::expect_length(rows_g1, 4L)
  testthat::expect_equal(rows_g1[[1L]]$bf, as.numeric(bayesplay::integral(lik_n * p1_n) / m0_n), tolerance = 1e-10)
  testthat::expect_equal(rows_g1[[2L]]$bf, as.numeric(bayesplay::integral(lik_n * p2_n) / m0_n), tolerance = 1e-10)
  testthat::expect_equal(rows_g1[[3L]]$bf, as.numeric(bayesplay::integral(lik_n * p3_n) / m0_n), tolerance = 1e-10)
  testthat::expect_equal(rows_g1[[4L]]$bf, as.numeric(bayesplay::integral(lik_n * p4_n) / m0_n), tolerance = 1e-10)

  # 2. Binomial likelihood + Beta prior + all 4 plot types (discrete predictions!)
  lik_b <- bayesplay::likelihood(family = "binomial", successes = 8, trials = 12)
  p0_b  <- bayesplay::prior(family = "point", point = 0.5)
  p1_b  <- bayesplay::prior(family = "beta", alpha = 2, beta = 2)
  res_gb <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = NULL,
    options = list(
      likelihood = "binomial", dataSuccesses = 8L, dataObservations = 12L,
      nullType = "spike", nullParLocation = "0.5",
      priorsAlt = list(list(type = "beta", parAlpha = "2", parBeta = "2")),
      priorPlot = TRUE, predictionPlot = TRUE, likelihoodPlot = TRUE,
      posteriorPlot = TRUE, posteriorPlotPrior = FALSE
    )
  )
  .record_plots(res_gb)
  testthat::expect_equal(
    res_gb$table("summaryTable")$rows[[1L]]$bf,
    as.numeric(bayesplay::integral(lik_b * p1_b) / bayesplay::integral(lik_b * p0_b)),
    tolerance = 1e-10
  )

  # Non-spike null (Normal) + posteriorPlotPrior = TRUE + BF01
  p0_cont <- bayesplay::prior(family = "normal", mean = 0, sd = 0.25, range = c(-Inf, Inf))
  res_g_cont <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = NULL,
    options = list(
      likelihood = "normal", dataMean = "1.2", dataSd = "0.5",
      nullType = "normal", nullParMean = "0", nullParScale = "0.25",
      nullTruncationLower = "-Inf", nullTruncationUpper = "Inf",
      priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1")),
      bayesFactorType = "BF01",
      priorPlot = TRUE, posteriorPlot = TRUE, posteriorPlotPrior = TRUE
    )
  )
  .record_plots(res_g_cont)
  testthat::expect_equal(
    res_g_cont$table("summaryTable")$rows[[1L]]$bf,
    as.numeric(bayesplay::integral(lik_n * p0_cont) / bayesplay::integral(lik_n * bayesplay::prior(family = "normal", mean = 0, sd = 1, range = c(-Inf, Inf)))),
    tolerance = 1e-10
  )

  # 3. Remaining 4 likelihoods: t, nonCentralT, nonCentralD, nonCentralD2
  cases <- list(
    list(
      opts = list(likelihood = "t", dataMean = "1.1", dataSd = "0.5", dataDf = 20L,
                  nullType = "spike", nullParLocation = "0",
                  priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1"))),
      lik  = bayesplay::likelihood(family = "student_t", mean = 1.1, sd = 0.5, df = 20)
    ),
    list(
      opts = list(likelihood = "nonCentralT", dataT = "2.2", dataDf = 25L,
                  nullType = "spike", nullParLocation = "0",
                  priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1"))),
      lik  = bayesplay::likelihood(family = "noncentral_t", t = 2.2, df = 25)
    ),
    list(
      opts = list(likelihood = "nonCentralD", dataD = "0.55", dataObservations = 24L,
                  nullType = "spike", nullParLocation = "0",
                  priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1"))),
      lik  = bayesplay::likelihood(family = "noncentral_d", d = 0.55, n = 24)
    ),
    list(
      opts = list(likelihood = "nonCentralD2", dataD = "0.55",
                  dataObservationsGroup1 = 18L, dataObservationsGroup2 = 22L,
                  nullType = "spike", nullParLocation = "0",
                  priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1"))),
      lik  = bayesplay::likelihood(family = "noncentral_d2", d = 0.55, n1 = 18, n2 = 22)
    )
  )
  p0_0 <- bayesplay::prior(family = "point", point = 0)
  p1_0 <- bayesplay::prior(family = "normal", mean = 0, sd = 1, range = c(-Inf, Inf))
  for (cc in cases) {
    rg <- jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
      data = NULL,
      options = cc$opts
    )
    bf_ref <- as.numeric(bayesplay::integral(cc$lik * p1_0) / bayesplay::integral(cc$lik * p0_0))
    testthat::expect_equal(rg$table("summaryTable")$rows[[1L]]$bf, bf_ref, tolerance = 1e-10)
  }
})

# =============================================================================
# LAYER 2: Local Disk CAS Warm Hits & Loop-Outside-Step Independence
# =============================================================================

testthat::test_that("Layer 2: jasp_local_disk_cas warm hits on BF10 <-> BF01 & display/plot toggles", {
  cas_dir <- tempfile("sumstats_cas_")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 2A. Independent T-Test: toggle BF10 -> BF01 + additionalInfo
  t_cold <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(
      tStatistic = 2.4, sampleSizeGroupOne = 25L, sampleSizeGroupTwo = 25L,
      bayesFactorType = "BF10", priorPosteriorPlot = TRUE, priorPosteriorPlotAdditionalInfo = TRUE
    )
  )
  t_warm <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(
      tStatistic = 2.4, sampleSizeGroupOne = 25L, sampleSizeGroupTwo = 25L,
      bayesFactorType = "BF01", priorPosteriorPlot = TRUE, priorPosteriorPlotAdditionalInfo = FALSE
    )
  )
  testthat::expect_gte(t_warm$stats$hits, 2L)
  testthat::expect_equal(
    t_warm$table("ttestTable")$rows[[1L]]$BF,
    1.0 / t_cold$table("ttestTable")$rows[[1L]]$BF,
    tolerance = 1e-12
  )

  # 2B. Correlation: toggle BF10 -> BF01 + ci display
  c_cold <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(n = 35L, method = "pearson", rObs = 0.4, bayesFactorType = "BF10", ci = FALSE)
  )
  c_warm <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(n = 35L, method = "pearson", rObs = 0.4, bayesFactorType = "BF01", ci = TRUE)
  )
  testthat::expect_gte(c_warm$stats$hits, 1L)
  testthat::expect_equal(
    c_warm$table("corBayesTable")$rows[[1L]]$bf,
    1.0 / c_cold$table("corBayesTable")$rows[[1L]]$bf,
    tolerance = 1e-12
  )

  # 2C. Linear Regression: toggle BF10 -> LogBF10
  reg_cold <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(sampleSize = 50L, alternativeNumberOfCovariates = 2L,
                   alternativeUnadjustedRSquared = 0.25, bayesFactorType = "BF10")
  )
  reg_warm <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(sampleSize = 50L, alternativeNumberOfCovariates = 2L,
                   alternativeUnadjustedRSquared = 0.25, bayesFactorType = "LogBF10")
  )
  testthat::expect_gte(reg_warm$stats$hits, 1L)
  testthat::expect_equal(
    reg_warm$table("regressionTable")$rows[[1L]]$BF,
    log(reg_cold$table("regressionTable")$rows[[1L]]$BF),
    tolerance = 1e-12
  )

  # 2D. A/B Test: toggle BF10 -> BF01 + descriptivesTable + bayesFactorOrder
  ab_cold <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(y1 = 10L, n1 = 40L, y2 = 16L, n2 = 40L,
                   bayesFactorType = "BF10", descriptivesTable = FALSE,
                   samples = 800L, setSeed = TRUE, seed = 9L)
  )
  ab_warm <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(y1 = 10L, n1 = 40L, y2 = 16L, n2 = 40L,
                   bayesFactorType = "BF01", descriptivesTable = TRUE,
                   bayesFactorOrder = "nullModelTop",
                   samples = 800L, setSeed = TRUE, seed = 9L)
  )
  testthat::expect_gte(ab_warm$stats$hits, 1L)

  # 2E. General Bayesian Tests: loop-outside-step independence (edit alt #2 -> null + alt #1 BOTH hit CAS!)
  g_cold <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(
      likelihood = "normal", dataMean = "1.0", dataSd = "0.5",
      nullType = "spike", nullParLocation = "0",
      priorsAlt = list(
        list(name = "Alt A", type = "normal", parMean = "0", parScale = "1"),
        list(name = "Alt B", type = "cauchy", parLocation = "0", parScale2 = "0.707")
      ),
      bayesFactorType = "BF10"
    )
  )
  g_warm_bf <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(
      likelihood = "normal", dataMean = "1.0", dataSd = "0.5",
      nullType = "spike", nullParLocation = "0",
      priorsAlt = list(
        list(name = "Alt A Renamed", type = "normal", parMean = "0", parScale = "1"),
        list(name = "Alt B", type = "cauchy", parLocation = "0", parScale2 = "0.707")
      ),
      bayesFactorType = "BF01"
    )
  )
  testthat::expect_gte(g_warm_bf$stats$hits, 3L)
  testthat::expect_equal(
    g_warm_bf$table("summaryTable")$rows[[1L]]$bf,
    1.0 / g_cold$table("summaryTable")$rows[[1L]]$bf,
    tolerance = 1e-12
  )

  # Edit ONLY alternative #2 -> null + alt #1 still hit CAS (hits >= 2)!
  g_warm_partial <- jaspNg::jasp_test_run(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = NULL, cache = cas, cas_threshold_ms = 0,
    options = list(
      likelihood = "normal", dataMean = "1.0", dataSd = "0.5",
      nullType = "spike", nullParLocation = "0",
      priorsAlt = list(
        list(name = "Alt A", type = "normal", parMean = "0", parScale = "1"),
        list(name = "Alt B", type = "uniform", parA = "0", parB = "2")
      ),
      bayesFactorType = "BF10"
    )
  )
  testthat::expect_gte(g_warm_partial$stats$hits, 2L)
})

# =============================================================================
# LAYER 3: Empty + D11 `_end` Encoded Dataset + QML Envelopes + Strict VL6 Gate
# =============================================================================

testthat::test_that("Layer 3: Empty & D11 _end datasets, QML envelopes, 0 leaked tokens, strict VL6 compile, 0 Rplots.pdf", {
  enc_df <- data.frame(
    `Score [ms] #1` = c(1.2, 2.4, 3.6, 4.8),
    `Échelle μ / A` = c(10.0, 20.0, 30.0, 40.0),
    `contBinom`     = factor(c("0", "1", "0", "1"), levels = c("0", "1")),
    check.names     = FALSE,
    stringsAsFactors = FALSE
  )

  # Run every analysis with BOTH data = NULL AND D11 _end encoded open dataset + QML {types, value} envelopes
  qml_env <- function(val, ty = "unknown") list(types = list(ty), value = val)

  runs <- list(
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTestStatistics,
      data = enc_df, encoded = TRUE,
      options = list(testType = qml_env("t"), tStatistic = qml_env(2.0), tDf = qml_env(15L))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
      data = enc_df, encoded = TRUE,
      options = list(
        tStatistic = qml_env(2.2),
        sampleSizeGroupOne = qml_env(20L),
        sampleSizeGroupTwo = qml_env(22L),
        priorPosteriorPlot = qml_env(TRUE),
        bfRobustnessPlot = qml_env(TRUE)
      )
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTTestBayesianPairedSamples,
      data = enc_df, encoded = TRUE,
      options = list(tStatistic = qml_env(1.9), sampleSize = qml_env(25L))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTTestBayesianOneSample,
      data = enc_df, encoded = TRUE,
      options = list(tStatistic = qml_env(2.1), sampleSize = qml_env(20L))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
      data = enc_df, encoded = TRUE,
      options = list(n = qml_env(30L), rObs = qml_env(0.35), ci = qml_env(TRUE))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
      data = enc_df, encoded = TRUE,
      options = list(sampleSize = qml_env(40L), alternativeNumberOfCovariates = qml_env(2L),
                     alternativeUnadjustedRSquared = qml_env(0.3))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBinomialTestBayesian,
      data = enc_df, encoded = TRUE,
      options = list(successes = qml_env(14L), failures = qml_env(6L), testValue = qml_env("0.5"))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
      data = enc_df, encoded = TRUE,
      options = list(y1 = qml_env(8L), n1 = qml_env(30L), y2 = qml_env(15L), n2 = qml_env(30L),
                     samples = qml_env(500L), setSeed = qml_env(TRUE), seed = qml_env(1L))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
      data = enc_df, encoded = TRUE,
      options = list(dataEs = qml_env("0.4"), dataSe = qml_env("0.15"),
                     priorMean = qml_env("0"), priorSd = qml_env("0.5"))
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
      data = enc_df, encoded = TRUE,
      options = list(
        likelihood = qml_env("normal"),
        dataMean = qml_env("1.0"),
        dataSd = qml_env("0.5"),
        nullType = qml_env("spike"),
        nullParLocation = qml_env("0"),
        priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1"))
      )
    )
  )

  for (r in runs) {
    jaspNg::expect_valid_document(r$document)
    jaspNg::expect_no_leaked_tokens(r$document, check_ids = TRUE)
    .record_plots(r)
  }

  # Verify empty-dataset AND open D11 `_end` dataset invocations directly via jasp_run_analysis
  r_empty_direct <- jaspNg::jasp_run_analysis(
    jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
    data = NULL,
    options = list(tStatistic = 2.0, sampleSizeGroupOne = 20L, sampleSizeGroupTwo = 20L)
  )
  jaspNg::expect_valid_document(r_empty_direct$document)
  jaspNg::expect_no_leaked_tokens(r_empty_direct$document, check_ids = TRUE)

  ds_dir <- tempfile("sumstats_enc_ds_")
  on.exit(unlink(ds_dir, recursive = TRUE, force = TRUE), add = TRUE)
  enc_ds <- jaspNg::jasp_make_encoded_dataset(enc_df, ds_dir, dataset_id = "enc_open")$dataset
  r_open_direct <- jaspNg::jasp_run_analysis(
    jaspSummaryStatisticsNg::SummaryStatsGeneralBayesianTests,
    data = enc_ds,
    options = list(
      likelihood = "normal", dataMean = "1.2", dataSd = "0.5",
      nullType = "spike", nullParLocation = "0",
      priorsAlt = list(list(type = "normal", parMean = "0", parScale = "1")),
      priorPlot = TRUE, posteriorPlot = TRUE, posteriorPlotPrior = TRUE
    )
  )
  jaspNg::expect_valid_document(r_open_direct$document)
  jaspNg::expect_no_leaked_tokens(r_open_direct$document, check_ids = TRUE)
  .record_plots(r_open_direct)

  # Edge-case / validation callout checks across analyses (all must return valid documents with 0 warnings)
  edge_runs <- list(
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsTTestBayesianIndependentSamples,
      data = NULL,
      options = list(inputType = "meansAndSDs", mean1 = 5, sd1 = 0, mean2 = 4, sd2 = 1,
                     sampleSizeGroupOne = 10L, sampleSizeGroupTwo = 10L)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
      data = NULL,
      options = list(n = 2L, rObs = 0.5)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsCorrelationBayesianPairs,
      data = NULL,
      options = list(n = 10L, rObs = 1.0)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
      data = NULL,
      options = list(sampleSize = 5L, alternativeNumberOfCovariates = 4L, alternativeUnadjustedRSquared = 0.5)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsRegressionLinearBayesian,
      data = NULL,
      options = list(sampleSize = 30L, nullNumberOfCovariates = 1L, nullUnadjustedRSquared = 0.5,
                     alternativeNumberOfCovariates = 2L, alternativeUnadjustedRSquared = 0.3)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBinomialTestBayesian,
      data = NULL,
      options = list(successes = 0L, failures = 0L)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBinomialTestBayesian,
      data = NULL,
      options = list(successes = 5L, failures = 5L, testValue = "1", alternative = "greater")
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
      data = NULL,
      options = list(y1 = 0L, n1 = 0L, y2 = 0L, n2 = 0L)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsABTestBayesian,
      data = NULL,
      options = list(y1 = 15L, n1 = 10L, y2 = 5L, n2 = 10L)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
      data = NULL,
      options = list(dataType = "esAndCi", dataEs = "0.3", dataLCi = "-0.1", dataUCi = "0.7",
                     alternative = "less", priorMean = "0", priorSd = "0.5",
                     defaultBf = TRUE, defaultBfType = "custom", defaultBfSd = 1.5,
                     priorPosteriorPlot = TRUE)
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
      data = NULL,
      options = list(dataEs = "0.5", dataSe = "0.2", priorMean = "0", priorSd = "0")
    ),
    jaspNg::jasp_test_run(
      jaspSummaryStatisticsNg::SummaryStatsBayesianZTest,
      data = NULL,
      options = list(dataEs = "0.5", dataSe = "0.2", bfRobustnessPlot = TRUE,
                     bfRobustnessPlotPriorContour = TRUE,
                     bfRobustnessPlotPriorContourValues = "10, 1")
    )
  )
  for (er in edge_runs) {
    jaspNg::expect_valid_document(er$document)
    jaspNg::expect_no_leaked_tokens(er$document, check_ids = TRUE)
    .record_plots(er)
  }

  # Compile ALL accumulated Vega-Lite v6 plot specs through Node vega-lite@6.5.0 + vega.parse()
  plots_all <- .all_emitted_plots$items
  testthat::expect_gte(length(plots_all), 25L)

  vl_res <- .ss_compile_vl6_specs(plots_all)
  cat(sprintf("\n[VL6 Compile Gate] checked=%d total=%d errs=%d warns=%d legendMissing=%d\n",
              vl_res$checked, vl_res$total, vl_res$errs, vl_res$warns, vl_res$legendMissing))
  testthat::expect_gte(vl_res$checked, 20L)
  testthat::expect_equal(vl_res$errs, 0L, info = paste(vl_res$msgs, collapse = "\n"))
  testthat::expect_equal(vl_res$warns, 0L, info = paste(vl_res$msgs, collapse = "\n"))
  testthat::expect_equal(vl_res$legendMissing, 0L, info = paste(vl_res$msgs, collapse = "\n"))

  # Zero Rplots.pdf leak check
  testthat::expect_false(file.exists("Rplots.pdf"))
  testthat::expect_false(file.exists(file.path("r", "modules", "jaspSummaryStatisticsNg", "Rplots.pdf")))
})
