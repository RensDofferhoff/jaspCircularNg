# 4-Layer Verification Suite for `jaspCircularNg` (CRAN `circular` + `jaspNg` + `jaspGraphsNg`):
#   Layer 0: jasp_check(MODULE, check_qml_options = TRUE) == character(0) + hygiene checks
#   Layer 1: Direct numerical parity vs CRAN `circular` functions & Classic jaspCircular snapshots
#            across all 3 analyses (Descriptives, One-Sample Tests, Multiple-Sample Tests)
#   Layer 2: jasp_local_disk_cas warm hits when toggling display/alpha/plot options & reordering
#   Layer 3: D11 `_end` encoded dataset (non-alphabetical factor + numeric-level factor) +
#            QML {types, value} envelopes + expect_valid_document() +
#            expect_no_leaked_tokens(check_ids = TRUE) + strict Node vega-lite@6.5.0 + vega.parse()
#            compilation of ALL emitted plots (0 errors, 0 warnings, legends.length >= 1 on grouped)
#            + zero Rplots.pdf leak check.

.circ_collect_plots <- function(nodes) {
  out <- list()
  for (n in unclass(nodes)) {
    if (identical(n$type, "plot") && identical(n$kind, "vega_lite")) {
      out[[length(out) + 1L]] <- n
    } else if (identical(n$type, "section") && is.list(n$children)) {
      out <- c(out, .circ_collect_plots(n$children))
    }
  }
  out
}

.circ_find_vl6_node_modules <- function() {
  cand_roots <- unique(c(
    normalizePath(file.path(getwd(), "..", "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    normalizePath(file.path(getwd(), "..", "..", "web", "node_modules", ".pnpm"), mustWork = FALSE),
    normalizePath(file.path(getwd(), "web", "node_modules", ".pnpm"), mustWork = FALSE),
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

.circ_compile_vl6_specs <- function(plot_nodes) {
  nm_dir <- .circ_find_vl6_node_modules()
  testthat::skip_if(is.null(nm_dir), "Node vega-lite@6.x not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node binary not found")

  spec_file <- tempfile("circular_vl6_specs_", fileext = ".jsonl")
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
    'let errs = 0, warns = 0, checked = 0;',
    'const seen = new Set();',
    'const msgs = [];',
    'const meta = [];',
    'for (const it of items) {',
    '  const sig = JSON.stringify(it.spec);',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig); checked++;',
    '  if (sig.includes("jasp_zoom")) {',
    '    errs++; msgs.push("FORBIDDEN jasp_zoom in " + it.id);',
    '  }',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; msgs.push("WARN " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; msgs.push("ERR " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    const legends = Array.isArray(compiled.spec.legends) ? compiled.spec.legends.length : 0;',
    '    meta.push({ id: it.id, title: it.title, legends });',
    '  } catch (e) {',
    '    errs++; msgs.push("EXC " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ checked, total: items.length, errs, warns, msgs, meta }));',
    sep = "\n"
  )
  js_file <- tempfile("circular_vl6_check_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_code, js_file, useBytes = TRUE)

  out <- system2(node_bin, c(js_file, spec_file), stdout = TRUE, stderr = TRUE)
  parsed <- jsonlite::fromJSON(out[length(out)], simplifyVector = FALSE)
  list(
    checked = as.integer(parsed$checked),
    total   = as.integer(parsed$total),
    errs    = as.integer(parsed$errs),
    warns   = as.integer(parsed$warns),
    msgs    = unlist(parsed$msgs, use.names = FALSE),
    meta    = parsed$meta
  )
}

.circ_find_pkg_root <- function() {
  cands <- c(
    tryCatch(getNamespaceInfo("jaspCircularNg", "path"), error = function(e) ""),
    normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE),
    normalizePath(getwd(), mustWork = FALSE),
    "/home/sp42/jasp-desktop/r/modules/jaspCircularNg"
  )
  for (p in cands) {
    if (nzchar(p) && file.exists(file.path(p, "DESCRIPTION")) &&
        file.exists(file.path(p, "inst", "jasp-module.json"))) {
      return(normalizePath(p, winslash = "/", mustWork = TRUE))
    }
  }
  stop("Could not locate jaspCircularNg package root.")
}

.circ_load_elnino <- function() {
  root <- .circ_find_pkg_root()
  csv_path <- file.path(root, "tests", "testthat", "ElNino.csv")
  df <- utils::read.csv(csv_path, stringsAsFactors = FALSE)
  # Preserve alphabetical order for exact Classic snapshot comparison where noted,
  # and separately test non-alphabetical order in Layer 1 / Layer 3.
  df$Month <- factor(df$Month, levels = c("August", "July", "September"))
  df
}

.all_emitted_plots <- new.env(parent = emptyenv())
.all_emitted_plots$items <- list()
.record_plots <- function(res) {
  ps <- .circ_collect_plots(res$document$nodes)
  if (length(ps) > 0L) {
    .all_emitted_plots$items <- c(.all_emitted_plots$items, ps)
  }
}

.find_table <- function(doc, id) {
  for (n in unclass(doc$nodes)) {
    if (identical(n$type, "table") && identical(n$id, id)) return(n)
  }
  NULL
}

# =============================================================================
# LAYER 0: Static QML + Manifest + Options + Package Hygiene Gate
# =============================================================================

testthat::test_that("Layer 0: jasp_check passes with 0 warnings and package hygiene is clean", {
  pkg_root <- .circ_find_pkg_root()

  warns <- jaspNg::jasp_check(jaspCircularNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  # Verify common/Period.qml controls (`period`, `customPeriod`) are accepted by all 3 analyses
  for (aname in names(jaspCircularNg::MODULE$analyses)) {
    fn <- jaspCircularNg::MODULE$analyses[[aname]]
    spec <- attr(fn, "jasp_analysis")
    acc <- jaspNg::options_accepted_names(spec$options)
    testthat::expect_true("period" %in% acc, info = aname)
    testthat::expect_true("customPeriod" %in% acc, info = aname)
  }

  # Verify manifest fields
  manifest <- jsonlite::fromJSON(file.path(pkg_root, "inst", "jasp-module.json"), simplifyVector = FALSE)
  testthat::expect_identical(as.integer(manifest$protocol_version), 2L)
  testthat::expect_identical(manifest$runner, "r-ng")
  testthat::expect_identical(manifest$runtime, "r-ng")
  testthat::expect_identical(manifest$name, "jaspCircularNg")
  testthat::expect_identical(manifest$package, "jaspCircularNg")
  testthat::expect_identical(manifest$version, "0.1.0")
  testthat::expect_identical(manifest$minJaspVersion, "0.96.0")
  testthat::expect_setequal(
    unlist(manifest$analyses),
    c("CircularStatisticsDescriptives", "CircularStatisticsOneSampleTests", "CircularStatisticsMultipleSampleTests")
  )

  # Verify Description.qml title and hasWrappers
  desc_qml <- paste(readLines(file.path(pkg_root, "inst", "Description.qml"), warn = FALSE), collapse = "\n")
  testthat::expect_match(desc_qml, 'Circular Statistics \\(NeoR\\)')
  testthat::expect_match(desc_qml, 'hasWrappers\\s*:\\s*false')

  # Forbidden dependencies / legacy APIs
  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  ns_txt   <- paste(readLines(file.path(pkg_root, "NAMESPACE"), warn = FALSE), collapse = "\n")
  r_files  <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_code   <- paste(unlist(lapply(r_files, readLines, warn = FALSE)), collapse = "\n")

  forbidden_deps <- c("jaspBase", "jaspGraphs\\b", "ggplot2", "svglite", "gridExtra", "jaspResults", "jaspbayes")
  for (pat in forbidden_deps) {
    testthat::expect_false(grepl(pat, desc_txt, perl = TRUE), info = paste("DESCRIPTION:", pat))
    testthat::expect_false(grepl(pat, ns_txt, perl = TRUE), info = paste("NAMESPACE:", pat))
    testthat::expect_false(grepl(pat, r_code, perl = TRUE), info = paste("R code:", pat))
  }
  testthat::expect_false(grepl("\\bvl_t\\s*\\(", r_code, perl = TRUE))
  testthat::expect_false(grepl("jasp_zoom", r_code, fixed = TRUE))
})

# =============================================================================
# LAYER 1: Direct Numerical Parity vs `circular` & Classic JASP Snapshots
# =============================================================================

testthat::test_that("Layer 1: CircularStatisticsDescriptives matches circular & Classic snapshots", {
  df <- .circ_load_elnino()

  # 1a. Split by Month with all 6 stats + all plot options enabled
  res <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = df,
    options = list(
      variables                  = list("WindDirection"),
      splitVariable              = "Month",
      period                     = "custom",
      customPeriod               = 360,
      meanDirection              = TRUE,
      meanLength                 = TRUE,
      median                     = TRUE,
      standardDeviation          = TRUE,
      variance                   = TRUE,
      range                      = TRUE,
      distributionPlot           = TRUE,
      distributionPlotPointStack = TRUE,
      distributionPlotMeanVector = TRUE,
      distributionPlotHistogram  = TRUE
    )
  )
  jaspNg::expect_valid_document(res$document)
  .record_plots(res)

  tbl <- .find_table(res$document, "circularDescriptivesTable")
  testthat::expect_false(is.null(tbl))
  rows <- unclass(tbl$rows)
  by_stat <- stats::setNames(rows, vapply(rows, `[[`, character(1L), "statistic"))

  # Direct oracle check against `circular` package for August (c_1), July (c_2), September (c_3)
  lvls <- c("August", "July", "September")
  for (i in seq_along(lvls)) {
    ckey <- paste0("c_", i)
    vals <- df$WindDirection[df$Month == lvls[i]]
    circ <- circular::circular(((vals %% 360) / 360) * 2 * pi, modulo = "2pi")
    ref_mean <- as.numeric(circular::mean.circular(circ)) / (2 * pi) * 360
    ref_rho  <- as.numeric(circular::rho.circular(circ))
    ref_med  <- min(attr(circular::median.circular(circ), "medians")) / (2 * pi) * 360
    ref_sd   <- as.numeric(circular::sd.circular(circ))
    ref_var  <- as.numeric(circular::var.circular(circ))
    ref_rng  <- as.numeric(circular::range.circular(circ)) / (2 * pi) * 360

    testthat::expect_equal(by_stat[["Valid"]][[ckey]], 20L)
    testthat::expect_equal(by_stat[["Missing"]][[ckey]], 0L)
    testthat::expect_equal(by_stat[["Mean Direction"]][[ckey]], ref_mean, tolerance = 1e-10)
    testthat::expect_equal(by_stat[["Mean Resultant Length"]][[ckey]], ref_rho, tolerance = 1e-10)
    testthat::expect_equal(by_stat[["Median"]][[ckey]], ref_med, tolerance = 1e-10)
    testthat::expect_equal(by_stat[["Standard Deviation"]][[ckey]], ref_sd, tolerance = 1e-10)
    testthat::expect_equal(by_stat[["Variance"]][[ckey]], ref_var, tolerance = 1e-10)
    testthat::expect_equal(by_stat[["Range"]][[ckey]], ref_rng, tolerance = 1e-10)
  }

  # Exact Classic snapshot parity (`circular-descriptives.table.json`)
  testthat::expect_equal(by_stat[["Mean Direction"]][["c_1"]], 297.7641565539614, tolerance = 1e-10)
  testthat::expect_equal(by_stat[["Mean Direction"]][["c_2"]], 256.6608610723052, tolerance = 1e-10)
  testthat::expect_equal(by_stat[["Mean Direction"]][["c_3"]], 146.6367582104244, tolerance = 1e-10)
  testthat::expect_equal(by_stat[["Standard Deviation"]][["c_1"]], 1.7081244642580613, tolerance = 1e-10)
  testthat::expect_equal(by_stat[["Standard Deviation"]][["c_2"]], 0.449062608233807,  tolerance = 1e-10)
  testthat::expect_equal(by_stat[["Standard Deviation"]][["c_3"]], 0.9284237909914171, tolerance = 1e-10)

  # Should emit 1 grouped overlay plot + 3 per-level plots = 4 plots
  plots <- .circ_collect_plots(res$document$nodes)
  testthat::expect_length(plots, 4L)

  # 1b. Unsplit with period = "pi2", period = "pi", and customPeriod = 24 + distribution plots
  df_rad <- data.frame(
    angle_rad = c(0.2, 0.5, 0.7, 1.1, 6.1, NA),
    clock_hr  = c(1, 2, 23.5, 0.5, 1.5, 2.2),
    one_grp   = factor(rep("Solo", 6L))
  )
  for (cfg in list(
    list(vars = list("angle_rad"), period = "pi2", custom = 360, split = ""),
    list(vars = list("angle_rad"), period = "pi",  custom = 360, split = ""),
    list(vars = list("clock_hr"),  period = "custom", custom = 24, split = ""),
    list(vars = list("clock_hr"),  period = "custom", custom = 24, split = "one_grp")
  )) {
    r_sub <- jaspNg::jasp_test_run(
      jaspCircularNg::CircularStatisticsDescriptives,
      data = df_rad,
      options = list(
        variables                  = cfg$vars,
        splitVariable              = cfg$split,
        period                     = cfg$period,
        customPeriod               = cfg$custom,
        distributionPlot           = TRUE,
        distributionPlotMeanVector = TRUE,
        distributionPlotHistogram  = TRUE
      )
    )
    jaspNg::expect_valid_document(r_sub$document)
    .record_plots(r_sub)
  }

  # 1d. Antipodal points edge case (meanDirection = NA, rho ~ 0) with all plots enabled
  r_anti <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = data.frame(a = c(0, 180)),
    options = list(
      variables                  = list("a"),
      period                     = "custom",
      customPeriod               = 360,
      meanDirection              = TRUE,
      meanLength                 = TRUE,
      median                     = TRUE,
      standardDeviation          = TRUE,
      variance                   = TRUE,
      range                      = TRUE,
      distributionPlot           = TRUE,
      distributionPlotPointStack = TRUE,
      distributionPlotMeanVector = TRUE,
      distributionPlotHistogram  = TRUE
    )
  )
  jaspNg::expect_valid_document(r_anti$document)
  .record_plots(r_anti)

  # 1e. Empty variables shell table & error cases (infinity, invalid period)
  r_empty <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = df,
    options = list(variables = list())
  )
  jaspNg::expect_valid_document(r_empty$document)
  testthat::expect_length(unclass(.find_table(r_empty$document, "circularDescriptivesTable")$rows), 0L)

  r_bad_per <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = df,
    options = list(variables = list("WindDirection"), period = "custom", customPeriod = -5)
  )
  testthat::expect_true(length(r_bad_per$document$diagnostics) >= 1L)

  df_inf <- data.frame(x = c(10, 20, Inf))
  r_inf <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = df_inf,
    options = list(variables = list("x"), period = "custom", customPeriod = 360)
  )
  testthat::expect_true(length(r_inf$document$diagnostics) >= 1L)
})

testthat::test_that("Layer 1: CircularStatisticsOneSampleTests matches circular & Classic snapshots", {
  df <- .circ_load_elnino()

  res <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = df,
    options = list(
      variables          = list("WindDirection"),
      splitVariable      = "Month",
      period             = "custom",
      customPeriod       = 360,
      rao                = TRUE,
      raoAlpha           = "0.01",
      rayleigh           = TRUE,
      modifiedRayleigh   = TRUE,
      testValue          = 180,
      vonMisesCheck      = TRUE,
      vonMisesCheckAlpha = "0.01"
    )
  )
  jaspNg::expect_valid_document(res$document)

  unif_tbl <- .find_table(res$document, "oneSampleTable")
  vm_tbl   <- .find_table(res$document, "vonMisesCheckTable")
  testthat::expect_false(is.null(unif_tbl))
  testthat::expect_false(is.null(vm_tbl))

  u_rows <- unclass(unif_tbl$rows)
  testthat::expect_length(u_rows, 9L)

  # Classic snapshot parity (`uniformity-tests.table.json`)
  # August: Rao=142 (crit=176.01), Rayleigh=0.23250475729075534 (p=0.3435420536354299), V=-0.10830842754954076 (p=0.7516041697541759)
  testthat::expect_equal(u_rows[[1]]$statistic, 142, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[1]]$criticalValue, 176.01, tolerance = 1e-10)
  testthat::expect_null(u_rows[[1]]$p)

  testthat::expect_equal(u_rows[[2]]$statistic, 0.23250475729075534, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[2]]$p,         0.3435420536354299,  tolerance = 1e-10)
  testthat::expect_null(u_rows[[2]]$alpha)

  testthat::expect_equal(u_rows[[3]]$statistic, -0.10830842754954076, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[3]]$p,          0.7516041697541759,  tolerance = 1e-10)

  # July: Rao=255, Rayleigh=0.9040879684817501 (p=8.493427427151e-08), V=0.20858617197904714 (p=0.09444214358121714)
  testthat::expect_equal(u_rows[[4]]$statistic, 255, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[5]]$statistic, 0.9040879684817501, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[5]]$p,         8.493427427151e-08, tolerance = 1e-12)
  testthat::expect_equal(u_rows[[6]]$statistic, 0.20858617197904714, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[6]]$p,         0.09444214358121714, tolerance = 1e-10)

  # September: Rao=190, Rayleigh=0.6498684196842428 (p=8.573436579374739e-05), V=0.5427706586798744 (p=0.0001969084079708564)
  testthat::expect_equal(u_rows[[7]]$statistic, 190, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[8]]$statistic, 0.6498684196842428, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[8]]$p,         8.573436579374739e-05, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[9]]$statistic, 0.5427706586798744, tolerance = 1e-10)
  testthat::expect_equal(u_rows[[9]]$p,         0.0001969084079708564, tolerance = 1e-10)

  # Classic snapshot parity (`von-mises-assumption-check.table.json`)
  v_rows <- unclass(vm_tbl$rows)
  testthat::expect_length(v_rows, 3L)
  testthat::expect_equal(v_rows[[1]]$critical,  0.09,  tolerance = 1e-10)
  testthat::expect_equal(v_rows[[1]]$statistic, 0.04039971953331896, tolerance = 1e-10)
  testthat::expect_equal(v_rows[[1]]$kappa,     0.47814457477441347, tolerance = 1e-10)
  testthat::expect_equal(v_rows[[2]]$critical,  0.164, tolerance = 1e-10)
  testthat::expect_equal(v_rows[[2]]$statistic, 0.0644792434618744,  tolerance = 1e-10)
  testthat::expect_equal(v_rows[[2]]$kappa,     5.502286114918709,   tolerance = 1e-10)
  testthat::expect_equal(v_rows[[3]]$critical,  0.128, tolerance = 1e-10)
  testthat::expect_equal(v_rows[[3]]$statistic, 0.06429295047424154, tolerance = 1e-10)
  testthat::expect_equal(v_rows[[3]]$kappa,     1.7314268317443968,  tolerance = 1e-10)

  # Direct oracle check against `circular` for unsplit data + alpha = 0.05 / 0.1
  res_unsplit <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = df,
    options = list(
      variables          = list("WindDirection"),
      period             = "custom",
      customPeriod       = 360,
      rao                = TRUE,
      raoAlpha           = "0.05",
      rayleigh           = TRUE,
      vonMisesCheck      = TRUE,
      vonMisesCheckAlpha = "0.1"
    )
  )
  jaspNg::expect_valid_document(res_unsplit$document)
  all_circ <- circular::circular(((df$WindDirection %% 360) / 360) * 2 * pi, modulo = "2pi")
  ref_ray <- circular::rayleigh.test(all_circ)
  ref_rao <- circular::rao.spacing.test(all_circ, alpha = 0.05)
  ref_wat <- circular::watson.test(all_circ, alpha = 0.1, dist = "vonmises")
  u2 <- unclass(.find_table(res_unsplit$document, "oneSampleTable")$rows)
  v2 <- unclass(.find_table(res_unsplit$document, "vonMisesCheckTable")$rows)
  testthat::expect_equal(u2[[1]]$statistic, as.numeric(ref_rao$statistic), tolerance = 1e-10)
  testthat::expect_equal(u2[[2]]$statistic, as.numeric(ref_ray$statistic), tolerance = 1e-10)
  testthat::expect_equal(u2[[2]]$p,         as.numeric(ref_ray$p.value),   tolerance = 1e-10)
  testthat::expect_equal(v2[[1]]$statistic, as.numeric(ref_wat$statistic), tolerance = 1e-10)

  # Concentration guard & Rao < 4 observations guard
  df_conc <- data.frame(x = c(1.0, 1.1, 1.2, 1.3, 1.4))
  r_conc <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = df_conc,
    options = list(variables = list("x"), period = "custom", customPeriod = 360, vonMisesCheck = TRUE)
  )
  testthat::expect_true(length(r_conc$document$diagnostics) >= 1L)
  testthat::expect_match(r_conc$document$diagnostics[[1]]$message, "exceeds the tolerance for the concentration")

  df_small <- data.frame(x = c(10, 120, 250))
  r_small <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = df_small,
    options = list(variables = list("x"), period = "custom", customPeriod = 360, rao = TRUE)
  )
  testthat::expect_true(length(r_small$document$diagnostics) >= 1L)
})

testthat::test_that("Layer 1: CircularStatisticsMultipleSampleTests matches circular & Classic snapshots", {
  # 1a. Tie-free synthetic dataset -> deterministic exact parity for BOTH Watson-Williams and Watson-Wheeler
  df_clean <- data.frame(
    angle = c(
      12.1, 18.4, 25.7, 31.2, 39.8, 44.5, 52.3, 58.9, 63.1, 71.6, 77.2, 82.9,
      145.3, 152.8, 161.4, 168.9, 174.2, 182.6, 190.1, 197.5, 204.3, 211.7, 219.4, 226.8
    ),
    grp = factor(rep(c("Beta", "Alpha"), each = 12L), levels = c("Beta", "Alpha"))
  )

  res_clean <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = df_clean,
    options = list(
      dependent      = "angle",
      fixedFactors   = list("grp"),
      period         = "custom",
      customPeriod   = 360,
      watsonWilliams = TRUE,
      watsonWheeler  = TRUE
    )
  )
  jaspNg::expect_valid_document(res_clean$document)
  ow_rows <- unclass(.find_table(res_clean$document, "oneWayAnovaTable")$rows)
  testthat::expect_length(ow_rows, 2L)

  rad_c <- circular::circular(((df_clean$angle %% 360) / 360) * 2 * pi, modulo = "2pi")
  ref_ww  <- suppressWarnings(circular::watson.williams.test(rad_c, df_clean$grp))
  ref_wwh <- suppressWarnings(circular::watson.wheeler.test(rad_c, df_clean$grp))

  testthat::expect_equal(ow_rows[[1]]$f,   as.numeric(ref_ww$statistic),    tolerance = 1e-10)
  testthat::expect_equal(ow_rows[[1]]$p,   as.numeric(ref_ww$p.value),      tolerance = 1e-10)
  testthat::expect_equal(ow_rows[[1]]$df1, as.integer(ref_ww$parameter[1]), tolerance = 0)
  testthat::expect_equal(ow_rows[[1]]$df2, as.integer(ref_ww$parameter[2]), tolerance = 0)
  testthat::expect_null(ow_rows[[1]]$w)

  testthat::expect_equal(ow_rows[[2]]$w,  as.numeric(ref_wwh$statistic), tolerance = 1e-10)
  testthat::expect_equal(ow_rows[[2]]$p,  as.numeric(ref_wwh$p.value),   tolerance = 1e-10)
  testthat::expect_equal(ow_rows[[2]]$df, as.integer(ref_wwh$parameter), tolerance = 0)
  testthat::expect_null(ow_rows[[2]]$f)

  # 1b. ElNino dataset: verify Watson-Williams parity + unequal kappa warning footnote + Watson-Wheeler
  df_el <- .circ_load_elnino()
  res_el <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = df_el,
    options = list(
      dependent      = "WindDirection",
      fixedFactors   = list("Month"),
      period         = "custom",
      customPeriod   = 360,
      watsonWilliams = TRUE,
      watsonWheeler  = TRUE
    )
  )
  jaspNg::expect_valid_document(res_el$document)
  el_tbl <- .find_table(res_el$document, "oneWayAnovaTable")
  el_rad <- circular::circular(((df_el$WindDirection %% 360) / 360) * 2 * pi, modulo = "2pi")
  el_ww_ref <- suppressWarnings(circular::watson.williams.test(el_rad, df_el$Month))
  testthat::expect_equal(unclass(el_tbl$rows)[[1]]$f, as.numeric(el_ww_ref$statistic), tolerance = 1e-10)
  testthat::expect_equal(unclass(el_tbl$rows)[[1]]$p, as.numeric(el_ww_ref$p.value),   tolerance = 1e-10)
  fn_texts <- paste(vapply(unclass(el_tbl$footnotes), `[[`, character(1L), "text"), collapse = " ")
  testthat::expect_match(fn_texts, "Concentration parameters .* not equal")

  # 1c. Harrison-Kanji small-kappa (<= 2) exact Classic snapshot parity (with missing factor rows)
  hk_small_df <- data.frame(
    angle = c(20, 45, 70, 300, 340, 10, 120, 160, 95, 200, 250, 175, 30, 60, 290, 180),
    a     = factor(c("x", "x", "x", "x", "x", "x", "y", "y", "y", "y", "y", "y", "z", "z", NA, NA)),
    b     = factor(c("u", "u", "u", "v", "v", "v", "u", "u", "u", "v", "v", "v", NA, NA, "v", NA))
  )
  res_hk_small <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = hk_small_df,
    options = list(
      dependent     = "angle",
      fixedFactors  = list("a", "b"),
      period        = "custom",
      customPeriod  = 360,
      watsonWheeler = FALSE,
      harrisonKanji = TRUE
    )
  )
  jaspNg::expect_valid_document(res_hk_small$document)
  hk_s_rows <- unclass(.find_table(res_hk_small$document, "twoWayAnovaTable")$rows)
  testthat::expect_length(hk_s_rows, 3L)
  testthat::expect_equal(hk_s_rows[[1]]$chi, 11.597140175383196,    tolerance = 1e-10)
  testthat::expect_equal(hk_s_rows[[1]]$p,    0.003031886979790066, tolerance = 1e-10)
  testthat::expect_equal(hk_s_rows[[1]]$df,  2L)
  testthat::expect_equal(hk_s_rows[[2]]$chi,  7.098713231022592,    tolerance = 1e-10)
  testthat::expect_equal(hk_s_rows[[2]]$p,    0.028743126588302137, tolerance = 1e-10)
  testthat::expect_equal(hk_s_rows[[2]]$df,  2L)
  testthat::expect_equal(hk_s_rows[[3]]$chi,  0.26604676158260987,  tolerance = 1e-10)
  testthat::expect_equal(hk_s_rows[[3]]$p,    0.6059960515621053,   tolerance = 1e-10)
  testthat::expect_equal(hk_s_rows[[3]]$df,  1L)

  # 1d. Harrison-Kanji large-kappa (> 2) branch -> F, df, ss, ms, Residual row
  hk_large_df <- data.frame(
    angle = c(
      85, 88, 92, 95,
      100, 104, 107, 112,
      78, 81, 84, 89,
      96, 99, 103, 108
    ),
    f1 = factor(rep(c("High", "Low"), each = 8L), levels = c("High", "Low")),
    f2 = factor(rep(rep(c("Fast", "Slow"), each = 4L), 2L), levels = c("Fast", "Slow"))
  )
  res_hk_large <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = hk_large_df,
    options = list(
      dependent     = "angle",
      fixedFactors  = list("f1", "f2"),
      period        = "custom",
      customPeriod  = 360,
      watsonWheeler = TRUE,
      harrisonKanji = TRUE
    )
  )
  jaspNg::expect_valid_document(res_hk_large$document)
  hk_l_tbl <- .find_table(res_hk_large$document, "twoWayAnovaTable")
  hk_l_rows <- unclass(hk_l_tbl$rows)
  testthat::expect_length(hk_l_rows, 4L)
  testthat::expect_identical(hk_l_rows[[4]]$fac, "Residual")
  testthat::expect_null(hk_l_rows[[4]]$p)
  testthat::expect_null(hk_l_rows[[4]]$f)
  testthat::expect_true(is.finite(hk_l_rows[[1]]$f) && hk_l_rows[[1]]$f > 0)
  testthat::expect_equal(hk_l_rows[[4]]$df, 12L)
  testthat::expect_match(unclass(hk_l_tbl$footnotes)[[1]]$text, "> 2")

  # Warning when < 10 obs per group for Watson-Wheeler
  ow_l_tbl <- .find_table(res_hk_large$document, "oneWayAnovaTable")
  ow_l_fns <- paste(vapply(unclass(ow_l_tbl$footnotes), `[[`, character(1L), "text"), collapse = " ")
  testthat::expect_match(ow_l_fns, "less than 10 measurements")

  # 1e. Too concentrated data guard (1:100 with period = 1)
  df_bad_conc <- data.frame(
    dependent = as.numeric(1:100),
    factor    = factor(rep(c("A", "B"), 50L))
  )
  r_bad_conc <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = df_bad_conc,
    options = list(
      dependent      = "dependent",
      fixedFactors   = list("factor"),
      period         = "custom",
      customPeriod   = 1,
      watsonWilliams = TRUE
    )
  )
  testthat::expect_true(length(r_bad_conc$document$diagnostics) >= 1L)
  testthat::expect_match(r_bad_conc$document$diagnostics[[1]]$message, "exceeds the tolerance for the concentration")
})

# =============================================================================
# LAYER 2: Step DAG & Local Disk CAS Warm Hits
# =============================================================================

testthat::test_that("Layer 2: jasp_local_disk_cas warm hits on display/alpha/plot toggles and reordering", {
  cas_dir <- tempfile("circular_cas_")
  on.exit(unlink(cas_dir, recursive = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  df <- data.frame(
    v1 = c(10, 22, 35, 48, 60, 72, 85, 95, 110, 125, 140, 155),
    v2 = c(200, 215, 225, 240, 255, 270, 280, 295, 310, 325, 335, 350),
    f1 = factor(rep(c("G1", "G2"), each = 6L)),
    f2 = factor(rep(c("H1", "H2"), times = 6L))
  )

  # 2a. Descriptives: toggle display stats & plot options -> warm hits on descriptives slices!
  r1_cold <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = df,
    options = list(
      variables         = list("v1", "v2"),
      period            = "custom",
      customPeriod      = 360,
      meanDirection     = TRUE,
      standardDeviation = TRUE,
      distributionPlot  = FALSE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r1_cold$stats$misses_persisted, 2L)

  r1_warm <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = df,
    options = list(
      variables                  = list("v2", "v1"),
      period                     = "custom",
      customPeriod               = 360,
      meanDirection              = TRUE,
      meanLength                 = TRUE,
      median                     = TRUE,
      standardDeviation          = TRUE,
      variance                   = TRUE,
      range                      = TRUE,
      distributionPlot           = TRUE,
      distributionPlotPointStack = TRUE,
      distributionPlotMeanVector = TRUE,
      distributionPlotHistogram  = FALSE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r1_warm$stats$hits, 2L)
  testthat::expect_identical(as.integer(r1_warm$stats$misses_persisted), 0L)
  .record_plots(r1_warm)

  # 2b. One-sample tests: toggle raoAlpha & vonMisesCheckAlpha -> 100% warm hits!
  r2_cold <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = df,
    options = list(
      variables          = list("v1"),
      period             = "custom",
      customPeriod       = 360,
      rao                = TRUE,
      raoAlpha           = "0.01",
      rayleigh           = TRUE,
      vonMisesCheck      = TRUE,
      vonMisesCheckAlpha = "0.01"
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r2_cold$stats$misses_persisted, 3L)

  r2_warm <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = df,
    options = list(
      variables          = list("v1"),
      period             = "custom",
      customPeriod       = 360,
      rao                = TRUE,
      raoAlpha           = "0.05",
      rayleigh           = TRUE,
      vonMisesCheck      = TRUE,
      vonMisesCheckAlpha = "0.1"
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r2_warm$stats$hits, 4L)
  testthat::expect_identical(as.integer(r2_warm$stats$misses_persisted), 0L)

  # 2c. Multiple-sample tests: reorder fixedFactors -> 100% warm hits on per-factor steps!
  r3_cold <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = df,
    options = list(
      dependent      = "v1",
      fixedFactors   = list("f1", "f2"),
      period         = "custom",
      customPeriod   = 360,
      watsonWilliams = TRUE,
      watsonWheeler  = TRUE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r3_cold$stats$misses_persisted, 4L)

  r3_warm <- jaspNg::jasp_test_run(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = df,
    options = list(
      dependent      = "v1",
      fixedFactors   = list("f2", "f1"),
      period         = "custom",
      customPeriod   = 360,
      watsonWilliams = FALSE,
      watsonWheeler  = TRUE
    ),
    cache = cas,
    cas_threshold_ms = 0
  )
  testthat::expect_gte(r3_warm$stats$hits, 4L)
  testthat::expect_identical(as.integer(r3_warm$stats$misses_persisted), 0L)
})

# =============================================================================
# LAYER 3: D11 `_end` Encoded Dataset + QML Envelopes + Factor Order + VL6 Gate
# =============================================================================

testthat::test_that("Layer 3: D11 encoded dataset, non-alphabetical & numeric factors, QML envelopes, and VL6 compile", {
  # Non-alphabetical string factor ("Winter", "Autumn", "Spring") + numeric-level factor ("1", "0")
  df_d11 <- stats::setNames(
    data.frame(
      c(
        15, 28, 42, 55, 68, 80,
        130, 148, 162, 175, 190, 205,
        260, 278, 295, 310, 328, 342
      ),
      factor(
        rep(c("Winter", "Autumn", "Spring"), each = 6L),
        levels = c("Winter", "Autumn", "Spring")
      ),
      factor(
        rep(c("1", "0"), times = 9L),
        levels = c("1", "0")
      ),
      check.names = FALSE
    ),
    c("Wind Dir (\u00b0) [obs]", "Season (Order)", "Code 0/1")
  )

  enc_dir <- tempfile("circular_d11_")
  on.exit(unlink(enc_dir, recursive = TRUE), add = TRUE)
  enc <- jaspNg::jasp_make_encoded_dataset(df_d11, enc_dir)
  ds  <- enc$dataset
  tok_wind   <- unname(enc$display_to_token[["Wind Dir (\u00b0) [obs]"]])
  tok_season <- unname(enc$display_to_token[["Season (Order)"]])
  tok_code   <- unname(enc$display_to_token[["Code 0/1"]])

  # Verify D11 tokens really start with `jasp_enc_hex_` and end with `_end`
  testthat::expect_match(tok_wind, "^jasp_enc_hex_.*_end$")
  testthat::expect_match(tok_season, "^jasp_enc_hex_.*_end$")
  testthat::expect_match(tok_code, "^jasp_enc_hex_.*_end$")

  # 3a. Descriptives with QML {types, value} envelopes + non-alphabetical factor + all plot options
  r_d1 <- jaspNg::jasp_run_analysis(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = ds,
    options = list(
      variables = list(types = list("scale"), value = list(tok_wind)),
      splitVariable = list(types = list("nominal"), value = tok_season),
      period = "custom",
      customPeriod = 360,
      meanDirection = TRUE,
      meanLength = TRUE,
      median = TRUE,
      standardDeviation = TRUE,
      variance = TRUE,
      range = TRUE,
      distributionPlot = TRUE,
      distributionPlotPointStack = TRUE,
      distributionPlotMeanVector = TRUE,
      distributionPlotHistogram = TRUE
    )
  )
  jaspNg::expect_valid_document(r_d1$document)
  jaspNg::expect_no_leaked_tokens(r_d1$document, check_ids = TRUE)
  .record_plots(r_d1)

  # Verify non-alphabetical factor order preserved in table columns: Winter, Autumn, Spring
  d1_tbl <- .find_table(r_d1$document, "circularDescriptivesTable")
  col_labels <- vapply(unclass(d1_tbl$columns)[-1L], `[[`, character(1L), "label")
  testthat::expect_identical(col_labels, c("Winter", "Autumn", "Spring"))
  testthat::expect_identical(unclass(d1_tbl$columns)[[2L]]$overtitle, "Wind Dir (\u00b0) [obs]")

  # 3b. Descriptives split by numeric-level factor ("1", "0")
  r_d2 <- jaspNg::jasp_run_analysis(
    jaspCircularNg::CircularStatisticsDescriptives,
    data = ds,
    options = list(
      variables = list(types = list("scale"), value = list(tok_wind)),
      splitVariable = list(types = list("nominal"), value = tok_code),
      period = "custom",
      customPeriod = 360,
      distributionPlot = TRUE,
      distributionPlotMeanVector = TRUE
    )
  )
  jaspNg::expect_valid_document(r_d2$document)
  jaspNg::expect_no_leaked_tokens(r_d2$document, check_ids = TRUE)
  .record_plots(r_d2)
  d2_tbl <- .find_table(r_d2$document, "circularDescriptivesTable")
  testthat::expect_identical(
    vapply(unclass(d2_tbl$columns)[-1L], `[[`, character(1L), "label"),
    c("1", "0")
  )

  # 3c. One-Sample Tests with QML envelopes & D11 tokens
  r_os <- jaspNg::jasp_run_analysis(
    jaspCircularNg::CircularStatisticsOneSampleTests,
    data = ds,
    options = list(
      variables = list(types = list("scale"), value = list(tok_wind)),
      splitVariable = list(types = list("nominal"), value = tok_season),
      period = "custom",
      customPeriod = 360,
      rao = TRUE,
      raoAlpha = "0.05",
      rayleigh = TRUE,
      modifiedRayleigh = TRUE,
      testValue = 90,
      vonMisesCheck = TRUE,
      vonMisesCheckAlpha = "0.05"
    )
  )
  jaspNg::expect_valid_document(r_os$document)
  jaspNg::expect_no_leaked_tokens(r_os$document, check_ids = TRUE)
  os_rows <- unclass(.find_table(r_os$document, "oneSampleTable")$rows)
  testthat::expect_identical(
    unique(vapply(os_rows, `[[`, character(1L), "level")),
    c("Winter", "Autumn", "Spring")
  )

  # 3d. Multiple-Sample Tests (One-Way + Two-Way Harrison-Kanji) with QML envelopes & D11 tokens
  r_ms <- jaspNg::jasp_run_analysis(
    jaspCircularNg::CircularStatisticsMultipleSampleTests,
    data = ds,
    options = list(
      dependent = list(types = list("scale"), value = tok_wind),
      fixedFactors = list(types = list("nominal", "nominal"), value = list(tok_season, tok_code)),
      period = "custom",
      customPeriod = 360,
      watsonWilliams = TRUE,
      watsonWheeler = TRUE,
      harrisonKanji = TRUE
    )
  )
  jaspNg::expect_valid_document(r_ms$document)
  jaspNg::expect_no_leaked_tokens(r_ms$document, check_ids = TRUE)
  ms_hk_rows <- unclass(.find_table(r_ms$document, "twoWayAnovaTable")$rows)
  testthat::expect_identical(ms_hk_rows[[1]]$fac, "Season (Order)")
  testthat::expect_identical(ms_hk_rows[[2]]$fac, "Code 0/1")

  # 3e. Strict Node vega-lite@6.5.0 + vega.parse() compile gate on ALL emitted plots!
  all_plots <- .all_emitted_plots$items
  testthat::expect_gt(length(all_plots), 10L)
  for (p in all_plots) {
    testthat::expect_true(isTRUE(p$selectable), info = paste("Plot missing selectable _row_id:", p$id))
  }

  vl_res <- .circ_compile_vl6_specs(all_plots)
  testthat::expect_gt(vl_res$checked, 5L)
  testthat::expect_identical(vl_res$errs, 0L, info = paste(vl_res$msgs, collapse = "\n"))
  testthat::expect_identical(vl_res$warns, 0L, info = paste(vl_res$msgs, collapse = "\n"))

  # Verify every grouped plot compiles with legends.length >= 1
  grouped_meta <- Filter(function(m) grepl("^plots_grouped", m$id), vl_res$meta)
  testthat::expect_gt(length(grouped_meta), 0L)
  for (gm in grouped_meta) {
    testthat::expect_true(as.integer(gm$legends) >= 1L, info = paste("Grouped plot missing legend:", gm$id))
  }

  # 3f. Assert zero Rplots.pdf leaks
  pkg_root <- .circ_find_pkg_root()
  testthat::expect_false(file.exists(file.path(getwd(), "Rplots.pdf")))
  testthat::expect_false(file.exists(file.path(pkg_root, "Rplots.pdf")))
  testthat::expect_false(file.exists(file.path(pkg_root, "tests", "testthat", "Rplots.pdf")))
})
