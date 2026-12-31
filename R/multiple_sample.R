# `CircularStatisticsMultipleSampleTests` analysis for NEO JASP R NG (`jaspCircularNg`).
# Powered by CRAN `circular` (`watson.williams.test`, `equal.kappa.test`,
# `watson.wheeler.test`, `rho.circular`, `mle.vonmises`) +
# Harrison-Kanji (1988) / Berens (2009) two-way circular ANOVA.

CircularStatisticsMultipleSampleTestsOptions <- jaspNg::jasp_options(
  dependent       = jaspNg::opt_var(default = ""),
  fixed_factors   = jaspNg::opt_vars(default = character(0)),
  period          = jaspNg::opt_enum(c("pi", "pi2", "custom"), default = "pi2"),
  custom_period   = jaspNg::opt_number(default = 360),
  watson_williams = jaspNg::opt_bool(default = FALSE),
  watson_wheeler  = jaspNg::opt_bool(default = TRUE),
  harrison_kanji  = jaspNg::opt_bool(default = FALSE)
)

# Extract complete-case `(rad, circ, fac)` for one-way multi-sample tests.
.circ_extract_clean_factor <- function(view, dep_col, fac_col, period_value) {
  ex <- .circ_extract_columns(view, dep_col, fac_col)
  dep <- ex$values
  fac <- ex$factors[[fac_col]]
  ok <- !is.na(dep) & !is.na(fac)
  rad <- .circ_normalize_angles(dep[ok], period_value)
  list(rad = rad, circ = .circ_as_circular(rad), fac = droplevels(fac[ok]))
}

# Validate one `(dependent, factor)` pair (looping outside step for per-factor CAS).
.validate_multi_factor_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac_col, period_value
) {
  ex <- .circ_extract_columns(view, dep_col, fac_col)
  lvls <- levels(ex$factors[[fac_col]])
  if (length(lvls) < 2L) return(list(error = "factor_levels"))
  if (isTRUE(ex$has_inf)) return(list(error = "infinity"))

  fac_chr <- as.character(ex$factors[[fac_col]])
  jaspNg::jasp_with_sandbox_guards({
    for (lvl in lvls) {
      vals <- ex$values[!is.na(fac_chr) & fac_chr == lvl & !is.na(ex$values)]
      if (length(vals) < 1L) return(list(error = "observations", level = lvl))
      if (.circ_is_zero_variance(vals)) return(list(error = "variance", level = lvl))
      rho <- .circ_rho(.circ_normalize_angles(vals, period_value))
      if (!is.finite(rho) || abs(rho - 1) < .CIRC_CONCENTRATION_TOL) {
        return(list(error = "concentration", level = lvl, rho = rho))
      }
    }
    list(error = NULL, levels = lvls)
  }, suppress_warnings = TRUE)
}

# Watson-Williams parametric one-way circular ANOVA + equal-kappa check.
.compute_watson_williams_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac_col, period_value
) {
  cf <- .circ_extract_clean_factor(view, dep_col, fac_col, period_value)
  jaspNg::jasp_with_sandbox_guards({
    eq_res <- circular::equal.kappa.test(cf$circ, cf$fac)
    ww_res <- circular::watson.williams.test(cf$circ, cf$fac)
    params <- as.numeric(ww_res$parameter)
    list(
      p             = as.numeric(ww_res$p.value)[1L],
      f             = as.numeric(ww_res$statistic)[1L],
      df1           = as.integer(round(params[1L])),
      df2           = as.integer(round(params[2L])),
      equal_kappa_p = as.numeric(eq_res$p.value)[1L],
      kappas_str    = paste(format(as.numeric(eq_res$kappa), digits = 3L), collapse = ", ")
    )
  }, suppress_warnings = TRUE)
}

# Watson-Wheeler non-parametric one-way circular ANOVA.
.compute_watson_wheeler_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac_col, period_value
) {
  cf <- .circ_extract_clean_factor(view, dep_col, fac_col, period_value)
  has_ten <- all(as.integer(table(cf$fac)) >= 10L)
  has_ties <- anyDuplicated(cf$rad) > 0L

  jaspNg::jasp_with_sandbox_guards({
    wwh_res <- circular::watson.wheeler.test(cf$circ, cf$fac)
    list(
      p                 = as.numeric(wwh_res$p.value)[1L],
      w                 = as.numeric(wwh_res$statistic)[1L],
      df                = as.integer(round(as.numeric(wwh_res$parameter)[1L])),
      has_ten_per_group = isTRUE(has_ten),
      has_ties          = isTRUE(has_ties)
    )
  }, suppress_warnings = TRUE)
}

# Harrison-Kanji two-way circular ANOVA (exact Classic `circtestsmultiplesample.R`
# algorithm ported from Berens 2009 CircStat, backed by CRAN `circular`).
.compute_harrison_kanji_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac1_col, fac2_col, period_value
) {
  ex <- .circ_extract_columns(view, dep_col, c(fac1_col, fac2_col))
  dep_all <- ex$values
  f1_all  <- ex$factors[[fac1_col]]
  f2_all  <- ex$factors[[fac2_col]]

  ok <- !is.na(dep_all) & !is.na(f1_all) & !is.na(f2_all)
  if (!any(ok)) return(list(error = "cells_obs"))

  dep_k <- dep_all[ok]
  f1_k  <- droplevels(f1_all[ok])
  f2_k  <- droplevels(f2_all[ok])
  lvls1 <- levels(f1_k)
  lvls2 <- levels(f2_k)
  p <- length(lvls1)
  q <- length(lvls2)
  if (p < 2L || q < 2L) return(list(error = "factor_levels"))

  f1_chr <- as.character(f1_k)
  f2_chr <- as.character(f2_k)
  for (pp in seq_len(p)) {
    for (qq in seq_len(q)) {
      cell_raw <- dep_k[f1_chr == lvls1[pp] & f2_chr == lvls2[qq]]
      if (length(cell_raw) < 2L) return(list(error = "cells_obs"))
      if (.circ_is_zero_variance(cell_raw)) return(list(error = "cells_var"))
    }
  }

  rad <- .circ_normalize_angles(dep_k, period_value)
  n <- length(rad)

  jaspNg::jasp_with_sandbox_guards({
    cn <- matrix(0, nrow = p, ncol = q)
    cr <- matrix(0, nrow = p, ncol = q)
    pr <- numeric(p)
    pn <- numeric(p)
    qr <- numeric(q)
    qn <- numeric(q)

    for (pp in seq_len(p)) {
      for (qq in seq_len(q)) {
        cell_rad <- rad[f1_chr == lvls1[pp] & f2_chr == lvls2[qq]]
        cn[pp, qq] <- length(cell_rad)
        cr[pp, qq] <- cn[pp, qq] * .circ_rho(cell_rad)
      }
      f1_rad <- rad[f1_chr == lvls1[pp]]
      pn[pp] <- length(f1_rad)
      pr[pp] <- pn[pp] * .circ_rho(f1_rad)
    }
    for (qq in seq_len(q)) {
      f2_rad <- rad[f2_chr == lvls2[qq]]
      qn[qq] <- length(f2_rad)
      qr[qq] <- qn[qq] * .circ_rho(f2_rad)
    }

    circ_all <- .circ_as_circular(rad)
    tr <- n * as.numeric(circular::rho.circular(circ_all))[1L]
    kk <- as.numeric(circular::mle.vonmises(circ_all)$kappa)[1L]

    if (is.finite(kk) && kk > 2) {
      eff1 <- sum(pr^2 / rowSums(cn)) - tr^2 / n
      df1  <- p - 1L
      ms1  <- eff1 / df1

      eff2 <- sum(qr^2 / colSums(cn)) - tr^2 / n
      df2  <- q - 1L
      ms2  <- eff2 / df2

      m    <- mean(cn)
      beta <- 1 / (1 - 1 / (5 * kk) - 1 / (10 * kk^2))

      effr <- n - sum(cr^2 / cn)
      dfr  <- p * q * (m - 1)
      msr  <- effr / dfr

      effi <- sum(cr^2 / cn) - sum(qr^2 / qn) - sum(pr^2 / pn) + tr^2 / n
      dfi  <- (p - 1L) * (q - 1L)
      msi  <- effi / dfi

      fi_stat <- msi / msr
      f1_stat <- beta * ms1 / msr
      f2_stat <- beta * ms2 / msr

      list(
        error           = NULL,
        estimated_kappa = kk,
        large_kappa     = TRUE,
        fac1            = list(p = 1 - stats::pf(f1_stat, df1, dfr), df = as.integer(df1), ms = ms1, f = f1_stat, ss = eff1),
        fac2            = list(p = 1 - stats::pf(f2_stat, df2, dfr), df = as.integer(df2), ms = ms2, f = f2_stat, ss = eff2),
        inter           = list(p = 1 - stats::pf(fi_stat, dfi, dfr), df = as.integer(dfi), ms = msi, f = fi_stat, ss = effi),
        residual        = list(df = as.integer(round(dfr)), ms = msr, ss = effr)
      )
    } else {
      rr <- besselI(kk, 1, expon.scaled = TRUE) / besselI(kk, 0, expon.scaled = TRUE)
      f_corr <- 2 / (1 - rr^2)

      chi1  <- f_corr * (sum(pr^2 / pn) - tr^2 / n)
      df1   <- 2L * (p - 1L)
      chi2  <- f_corr * (sum(qr^2 / qn) - tr^2 / n)
      df2   <- 2L * (q - 1L)
      chi_i <- f_corr * (sum(cr^2 / cn) - sum(pr^2 / pn) - sum(qr^2 / qn) + tr^2 / n)
      dfi   <- (p - 1L) * (q - 1L)

      list(
        error           = NULL,
        estimated_kappa = kk,
        large_kappa     = FALSE,
        fac1            = list(p = 1 - stats::pchisq(chi1,  df1), chi = chi1,  df = as.integer(df1)),
        fac2            = list(p = 1 - stats::pchisq(chi2,  df2), chi = chi2,  df = as.integer(df2)),
        inter           = list(p = 1 - stats::pchisq(chi_i, dfi), chi = chi_i, df = as.integer(dfi))
      )
    }
  }, suppress_warnings = TRUE)
}

.multi_one_way_cols <- function(opts) {
  cols <- list(
    jaspNg::jasp_col("fac", "Cases", "string", combine_above = TRUE),
    jaspNg::jasp_col("testName", "Test", "string"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$watson_williams)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("f", "F", "number"),
      jaspNg::jasp_col("df1", "df1", "int"),
      jaspNg::jasp_col("df2", "df2", "int")
    ))
  }
  if (isTRUE(opts$watson_wheeler)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("w", "W", "number"),
      jaspNg::jasp_col("df", "df", "int")
    ))
  }
  cols
}

.multi_two_way_cols <- function(large_kappa) {
  base <- list(
    jaspNg::jasp_col("fac", "Cases", "string"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(large_kappa)) {
    c(base, list(
      jaspNg::jasp_col("f", "F", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("ss", "Sum of Square", "number"),
      jaspNg::jasp_col("ms", "Mean Square", "number")
    ))
  } else {
    c(base, list(
      jaspNg::jasp_col("chi", "\u03c7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int")
    ))
  }
}

#' Circular Multiple-Sample Tests analysis (`jaspCircularNg`).
#' @export
CircularStatisticsMultipleSampleTests <- jaspNg::jasp_analysis(
  "CircularStatisticsMultipleSampleTests",
  options    = CircularStatisticsMultipleSampleTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  dep_col <- .circ_clean_var(opts$dependent)
  fixed_factors <- .circ_clean_vars(opts$fixed_factors)

  want_ww      <- isTRUE(opts$watson_williams)
  want_wwh     <- isTRUE(opts$watson_wheeler)
  want_one_way <- want_ww || want_wwh
  want_hk      <- isTRUE(opts$harrison_kanji)
  ready        <- nzchar(dep_col) && length(fixed_factors) > 0L
  ready_hk     <- nzchar(dep_col) && length(fixed_factors) >= 2L

  one_way_cols <- .multi_one_way_cols(opts)
  one_way_base_fns <- c(
    list(jaspNg::jasp_footnote("note_period", "All statistics are calculated on a normalized period of 2\u03c0.")),
    if (want_wwh) list(jaspNg::jasp_footnote(
      "note_ww_df", "The degrees of freedom of the \u03c7\u00b2-distribution to which W is compared.",
      target = "col", col = "df"
    )),
    list(jaspNg::jasp_footnote("note_citations", sprintf("References: %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR)))
  )

  hk_empty_fns <- list(
    jaspNg::jasp_footnote(
      "note_hk_period",
      "All statistics are calculated on a normalized period of 2\u03c0. Estimated \u03ba is 0 (< 2). The respective routine was run."
    ),
    jaspNg::jasp_footnote(
      "note_hk_citations",
      sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_HARRISON)
    )
  )

  if (!ready) {
    if (want_one_way) report$table("oneWayAnovaTable", "One-way ANOVA", columns = one_way_cols, rows = list(), footnotes = one_way_base_fns)
    if (want_hk) {
      report$table(
        "twoWayAnovaTable", "Two-way ANOVA (Harrison-Kanji Test)",
        columns = .multi_two_way_cols(large_kappa = FALSE), rows = list(), footnotes = hk_empty_fns
      )
    }
    return(report)
  }

  per <- .circ_resolve_period(opts$period, opts$custom_period)
  if (!isTRUE(per$ok)) {
    return(.circ_emit_error(report, "invalid_period", per$message, title = "Invalid Period"))
  }
  period_value <- per$value
  dep_label <- .circ_decode(data, dep_col)

  # Validate each fixed factor (looping outside step for per-factor CAS hits).
  fac_entries <- list()
  for (fac in fixed_factors) {
    jaspNg::jasp_check_cancelled()
    fac_label <- .circ_decode(data, fac)
    sub_view <- data$select(c(dep_col, fac))
    chk <- .validate_multi_factor_slice(sub_view, dep_col, fac, period_value)
    if (!is.null(chk$error)) {
      msg <- switch(
        chk$error,
        factor_levels = sprintf("Factor %s must have at least 2 levels.", fac_label),
        infinity      = sprintf("Dependent variable %s contains infinity values.", dep_label),
        observations  = sprintf("Dependent variable %s has fewer than 1 valid observation in level %s of factor %s.", dep_label, chk$level, fac_label),
        variance      = sprintf("Dependent variable %s has zero variance in level %s of factor %s.", dep_label, chk$level, fac_label),
        concentration = .circ_concentration_error_msg(chk$rho, dep_label, fac_label = fac_label)
      )
      return(.circ_emit_error(report, chk$error, msg))
    }
    fac_entries[[length(fac_entries) + 1L]] <- list(fac = fac, fac_label = fac_label, view = sub_view)
  }

  # Table 1: One-way ANOVA
  if (want_one_way) {
    rows <- list()
    fns <- one_way_base_fns
    make_ow_row <- function(fac_label, test_name, p, f = NULL, df1 = NULL, df2 = NULL, w = NULL, df = NULL) {
      row_obj <- list(fac = fac_label, testName = test_name, p = jaspNg::jasp_cell_num(p))
      if (want_ww) {
        row_obj["f"]   <- list(jaspNg::jasp_cell_num(f))
        row_obj["df1"] <- list(jaspNg::jasp_cell_int(df1))
        row_obj["df2"] <- list(jaspNg::jasp_cell_int(df2))
      }
      if (want_wwh) {
        row_obj["w"]  <- list(jaspNg::jasp_cell_num(w))
        row_obj["df"] <- list(jaspNg::jasp_cell_int(df))
      }
      row_obj
    }

    for (fi in seq_along(fac_entries)) {
      fe <- fac_entries[[fi]]
      if (want_ww) {
        res <- .compute_watson_williams_slice(fe$view, dep_col, fe$fac, period_value)
        rows[[length(rows) + 1L]] <- make_ow_row(fe$fac_label, "Watson-Williams", res$p, f = res$f, df1 = res$df1, df2 = res$df2)
        if (is.finite(res$equal_kappa_p) && res$equal_kappa_p < 0.05) {
          fns[[length(fns) + 1L]] <- jaspNg::jasp_footnote(
            id   = jaspNg::jasp_safe_slug_id("warn_ww_kappa", fe$fac_label, fi),
            text = sprintf(
              "Warning. Concentration parameters (%s) not equal between the groups of factor %s. The Watson-Williams test might not be applicable.",
              res$kappas_str, fe$fac_label
            )
          )
        }
      }
      if (want_wwh) {
        res <- .compute_watson_wheeler_slice(fe$view, dep_col, fe$fac, period_value)
        rows[[length(rows) + 1L]] <- make_ow_row(fe$fac_label, "Watson-Wheeler", res$p, w = res$w, df = res$df)
        if (!isTRUE(res$has_ten_per_group)) {
          fns[[length(fns) + 1L]] <- jaspNg::jasp_footnote(
            id   = jaspNg::jasp_safe_slug_id("warn_ww_n", fe$fac_label, fi),
            text = sprintf(
              "Warning. Some groups of factor %s contain less than 10 measurements. The Watson-Wheeler test might not be applicable.",
              fe$fac_label
            )
          )
        }
      }
    }

    report$table("oneWayAnovaTable", "One-way ANOVA", columns = one_way_cols, rows = rows, footnotes = fns)
  }

  # Table 2: Two-way ANOVA (Harrison-Kanji Test)
  if (want_hk) {
    if (!ready_hk) {
      report$table(
        "twoWayAnovaTable", "Two-way ANOVA (Harrison-Kanji Test)",
        columns = .multi_two_way_cols(large_kappa = FALSE), rows = list(), footnotes = hk_empty_fns
      )
      return(report)
    }

    fac1 <- fixed_factors[1L]
    fac2 <- fixed_factors[2L]
    fac1_label <- .circ_decode(data, fac1)
    fac2_label <- .circ_decode(data, fac2)
    hk <- .compute_harrison_kanji_slice(data$select(c(dep_col, fac1, fac2)), dep_col, fac1, fac2, period_value)

    if (!is.null(hk$error)) {
      err_info <- switch(
        hk$error,
        cells_obs     = list(code = "hk_observations",  msg = "Harrison-Kanji test requires at least 2 complete observations in each cell."),
        cells_var     = list(code = "hk_variance",      msg = "Harrison-Kanji test requires non-zero variance in each cell."),
        factor_levels = list(code = "hk_factor_levels", msg = "Harrison-Kanji test requires at least 2 observed levels for each of the first two factors after removing missing rows.")
      )
      return(.circ_emit_error(report, err_info$code, err_info$msg))
    }

    large_k <- isTRUE(hk$large_kappa)
    hk_fns <- list(
      jaspNg::jasp_footnote(
        "note_hk_period",
        sprintf(
          "All statistics are calculated on a normalized period of 2\u03c0. Estimated \u03ba is %s (%s). The respective routine was run.",
          .circ_format_scalar(round(hk$estimated_kappa, 2L)), if (large_k) "> 2" else "< 2"
        )
      ),
      jaspNg::jasp_footnote(
        "note_hk_citations",
        sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_HARRISON)
      )
    )

    hk_df <- if (large_k) {
      data.frame(
        fac = c(fac1_label, fac2_label, "Interaction", "Residual"),
        p   = c(hk$fac1$p,  hk$fac2$p,  hk$inter$p,    NA_real_),
        f   = c(hk$fac1$f,  hk$fac2$f,  hk$inter$f,    NA_real_),
        df  = as.integer(c(hk$fac1$df, hk$fac2$df, hk$inter$df, hk$residual$df)),
        ss  = c(hk$fac1$ss, hk$fac2$ss, hk$inter$ss,   hk$residual$ss),
        ms  = c(hk$fac1$ms, hk$fac2$ms, hk$inter$ms,   hk$residual$ms),
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(
        fac = c(fac1_label,  fac2_label,  "Interaction"),
        p   = c(hk$fac1$p,   hk$fac2$p,   hk$inter$p),
        chi = c(hk$fac1$chi, hk$fac2$chi, hk$inter$chi),
        df  = as.integer(c(hk$fac1$df, hk$fac2$df, hk$inter$df)),
        stringsAsFactors = FALSE
      )
    }

    report$table(
      "twoWayAnovaTable", "Two-way ANOVA (Harrison-Kanji Test)",
      columns   = .multi_two_way_cols(large_kappa = large_k),
      rows      = jaspNg::jasp_df_to_rows(hk_df),
      footnotes = hk_fns
    )
  }

  report
}
