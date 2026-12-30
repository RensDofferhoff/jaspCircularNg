# `CircularStatisticsMultipleSampleTests` analysis for NEO JASP R NG (`jaspCircularNg`).
# Powered by CRAN `circular` (`watson.williams.test`, `equal.kappa.test`,
# `watson.wheeler.test`, `rho.circular`, `mean.circular`, `mle.vonmises`) +
# Harrison-Kanji (1988) / Berens (2009) two-way circular ANOVA.

CircularStatisticsMultipleSampleTestsOptions <- jaspNg::jasp_options(
  dependent      = jaspNg::opt_var(default = ""),
  fixed_factors  = jaspNg::opt_vars(default = character(0)),
  period         = jaspNg::opt_enum(c("pi", "pi2", "custom"), default = "pi2"),
  custom_period  = jaspNg::opt_number(default = 360),
  watson_williams = jaspNg::opt_bool(default = FALSE),
  watson_wheeler  = jaspNg::opt_bool(default = TRUE),
  harrison_kanji  = jaspNg::opt_bool(default = FALSE)
)

# Extract aligned `(dep_numeric, fac_factor, levels, has_inf)` safely via CRAN bridge.
.extract_dep_and_factor <- function(view, dep_col, fac_col) {
  df <- view$to_data_frame()
  amap <- jaspNg::jasp_alias_map(c(dep_col, fac_col), prefix = "c")
  df_safe <- jaspNg::jasp_rename_to_safe(df, amap)
  dep_safe <- unname(amap$to_safe[[dep_col]])
  fac_safe <- unname(amap$to_safe[[fac_col]])

  dep <- jaspNg::jasp_to_numeric(df_safe[[dep_safe]])
  lvls <- jaspNg::jasp_factor_levels(df_safe[[fac_safe]])
  fac <- jaspNg::jasp_to_factor(df_safe[[fac_safe]], levels = lvls)
  list(
    dep     = dep,
    fac     = fac,
    levels  = lvls,
    has_inf = any(is.infinite(dep))
  )
}

# Validate one `(dependent, factor)` pair (looping outside step for per-factor CAS).
.validate_multi_factor_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac_col, period_value
) {
  ex <- .extract_dep_and_factor(view, dep_col, fac_col)
  if (length(ex$levels) < 2L) {
    return(list(error = "factor_levels"))
  }
  if (isTRUE(ex$has_inf)) {
    return(list(error = "infinity"))
  }
  fac_chr <- as.character(ex$fac)
  for (lvl in ex$levels) {
    keep <- !is.na(fac_chr) & fac_chr == lvl & !is.na(ex$dep)
    vals <- ex$dep[keep]
    if (length(vals) < 1L) {
      return(list(error = "observations", level = lvl))
    }
    if (.circ_is_zero_variance(vals)) {
      return(list(error = "variance", level = lvl))
    }
    rad <- .circ_normalize_angles(vals, period_value)
    rho <- .circ_with_null_device(suppressWarnings(as.numeric(circular::rho.circular(.circ_as_circular(rad)))[1L]))
    if (!is.finite(rho) || abs(rho - 1) < .CIRC_CONCENTRATION_TOL) {
      return(list(error = "concentration", level = lvl, rho = rho))
    }
  }
  list(error = NULL, levels = ex$levels)
}

# Watson-Williams parametric one-way circular ANOVA + equal-kappa check.
.compute_watson_williams_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac_col, period_value
) {
  ex <- .extract_dep_and_factor(view, dep_col, fac_col)
  ok <- !is.na(ex$dep) & !is.na(ex$fac)
  rad <- .circ_normalize_angles(ex$dep[ok], period_value)
  circ <- .circ_as_circular(rad)
  fac_clean <- droplevels(ex$fac[ok])

  .circ_with_null_device({
    eq_res <- suppressWarnings(circular::equal.kappa.test(circ, fac_clean))
    ww_res <- suppressWarnings(circular::watson.williams.test(circ, fac_clean))
    params <- as.numeric(ww_res$parameter)
    list(
      p             = as.numeric(ww_res$p.value)[1L],
      f             = as.numeric(ww_res$statistic)[1L],
      df1           = as.integer(round(params[1L])),
      df2           = as.integer(round(params[2L])),
      equal_kappa_p = as.numeric(eq_res$p.value)[1L],
      kappas_str    = paste(format(as.numeric(eq_res$kappa), digits = 3L), collapse = ", ")
    )
  })
}

# Watson-Wheeler non-parametric one-way circular ANOVA.
.compute_watson_wheeler_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac_col, period_value
) {
  ex <- .extract_dep_and_factor(view, dep_col, fac_col)
  ok <- !is.na(ex$dep) & !is.na(ex$fac)
  rad <- .circ_normalize_angles(ex$dep[ok], period_value)
  circ <- .circ_as_circular(rad)
  fac_clean <- droplevels(ex$fac[ok])

  counts <- as.integer(table(fac_clean))
  has_ten <- all(counts >= 10L)
  has_ties <- anyDuplicated(rad) > 0L

  .circ_with_null_device({
    wwh_res <- suppressWarnings(circular::watson.wheeler.test(circ, fac_clean))
    list(
      p                 = as.numeric(wwh_res$p.value)[1L],
      w                 = as.numeric(wwh_res$statistic)[1L],
      df                = as.integer(round(as.numeric(wwh_res$parameter)[1L])),
      has_ten_per_group = isTRUE(has_ten),
      has_ties          = isTRUE(has_ties)
    )
  })
}

# Harrison-Kanji two-way circular ANOVA (exact Classic `circtestsmultiplesample.R`
# algorithm ported from Berens 2009 CircStat, backed by CRAN `circular`).
.compute_harrison_kanji_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, dep_col, fac1_col, fac2_col, period_value
) {
  df <- view$to_data_frame()
  amap <- jaspNg::jasp_alias_map(c(dep_col, fac1_col, fac2_col), prefix = "c")
  df_safe <- jaspNg::jasp_rename_to_safe(df, amap)
  dep_safe  <- unname(amap$to_safe[[dep_col]])
  fac1_safe <- unname(amap$to_safe[[fac1_col]])
  fac2_safe <- unname(amap$to_safe[[fac2_col]])

  dep_all <- jaspNg::jasp_to_numeric(df_safe[[dep_safe]])
  f1_lvls_full <- jaspNg::jasp_factor_levels(df_safe[[fac1_safe]])
  f2_lvls_full <- jaspNg::jasp_factor_levels(df_safe[[fac2_safe]])
  f1_all <- jaspNg::jasp_to_factor(df_safe[[fac1_safe]], levels = f1_lvls_full)
  f2_all <- jaspNg::jasp_to_factor(df_safe[[fac2_safe]], levels = f2_lvls_full)

  # Exclude rows missing dependent or either factor (matching Classic JASP).
  ok <- !is.na(dep_all) & !is.na(f1_all) & !is.na(f2_all)
  if (!any(ok)) {
    return(list(error = "cells_obs"))
  }

  dep_k <- dep_all[ok]
  f1_k  <- droplevels(f1_all[ok])
  f2_k  <- droplevels(f2_all[ok])
  lvls1 <- levels(f1_k)
  lvls2 <- levels(f2_k)
  p <- length(lvls1)
  q <- length(lvls2)
  if (p < 2L || q < 2L) {
    return(list(error = "factor_levels"))
  }

  # Validate every (f1, f2) cell has >= 2 observations and non-zero variance.
  f1_chr <- as.character(f1_k)
  f2_chr <- as.character(f2_k)
  for (pp in seq_len(p)) {
    for (qq in seq_len(q)) {
      cell_raw <- dep_k[f1_chr == lvls1[pp] & f2_chr == lvls2[qq]]
      if (length(cell_raw) < 2L) {
        return(list(error = "cells_obs"))
      }
      if (.circ_is_zero_variance(cell_raw)) {
        return(list(error = "cells_var"))
      }
    }
  }

  rad <- .circ_normalize_angles(dep_k, period_value)
  n <- length(rad)

  .circ_with_null_device({
    cn <- matrix(0, nrow = p, ncol = q)
    cr <- matrix(0, nrow = p, ncol = q)
    pr <- numeric(p)
    pn <- numeric(p)
    qr <- numeric(q)
    qn <- numeric(q)

    for (pp in seq_len(p)) {
      for (qq in seq_len(q)) {
        cell_rad <- rad[f1_chr == lvls1[pp] & f2_chr == lvls2[qq]]
        r_cell <- suppressWarnings(as.numeric(circular::rho.circular(.circ_as_circular(cell_rad)))[1L])
        cn[pp, qq] <- length(cell_rad)
        cr[pp, qq] <- cn[pp, qq] * r_cell
      }
      f1_rad <- rad[f1_chr == lvls1[pp]]
      pn[pp] <- length(f1_rad)
      pr[pp] <- pn[pp] * suppressWarnings(as.numeric(circular::rho.circular(.circ_as_circular(f1_rad)))[1L])
    }
    for (qq in seq_len(q)) {
      f2_rad <- rad[f2_chr == lvls2[qq]]
      qn[qq] <- length(f2_rad)
      qr[qq] <- qn[qq] * suppressWarnings(as.numeric(circular::rho.circular(.circ_as_circular(f2_rad)))[1L])
    }

    circ_all <- .circ_as_circular(rad)
    tr <- n * suppressWarnings(as.numeric(circular::rho.circular(circ_all))[1L])
    kk <- suppressWarnings(as.numeric(circular::mle.vonmises(circ_all)$kappa)[1L])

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
      p_i     <- 1 - stats::pf(fi_stat, dfi, dfr)

      f1_stat <- beta * ms1 / msr
      p1      <- 1 - stats::pf(f1_stat, df1, dfr)

      f2_stat <- beta * ms2 / msr
      p2      <- 1 - stats::pf(f2_stat, df2, dfr)

      list(
        error           = NULL,
        estimated_kappa = kk,
        large_kappa     = TRUE,
        fac1            = list(p = p1, df = as.integer(df1), ms = ms1, f = f1_stat, ss = eff1),
        fac2            = list(p = p2, df = as.integer(df2), ms = ms2, f = f2_stat, ss = eff2),
        inter           = list(p = p_i, df = as.integer(dfi), ms = msi, f = fi_stat, ss = effi),
        residual        = list(df = as.integer(round(dfr)), ms = msr, ss = effr)
      )
    } else {
      rr <- besselI(kk, 1, expon.scaled = TRUE) / besselI(kk, 0, expon.scaled = TRUE)
      f_corr <- 2 / (1 - rr^2)

      chi1 <- f_corr * (sum(pr^2 / pn) - tr^2 / n)
      df1  <- 2L * (p - 1L)
      p1   <- 1 - stats::pchisq(chi1, df1)

      chi2 <- f_corr * (sum(qr^2 / qn) - tr^2 / n)
      df2  <- 2L * (q - 1L)
      p2   <- 1 - stats::pchisq(chi2, df2)

      chi_i <- f_corr * (sum(cr^2 / cn) - sum(pr^2 / pn) - sum(qr^2 / qn) + tr^2 / n)
      dfi   <- (p - 1L) * (q - 1L)
      p_i   <- 1 - stats::pchisq(chi_i, dfi)

      list(
        error           = NULL,
        estimated_kappa = kk,
        large_kappa     = FALSE,
        fac1            = list(p = p1, chi = chi1, df = as.integer(df1)),
        fac2            = list(p = p2, chi = chi2, df = as.integer(df2)),
        inter           = list(p = p_i, chi = chi_i, df = as.integer(dfi))
      )
    }
  })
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
  cols <- list(
    jaspNg::jasp_col("fac", "Cases", "string"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(large_kappa)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("f", "F", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("ss", "Sum of Square", "number"),
      jaspNg::jasp_col("ms", "Mean Square", "number")
    ))
  } else {
    cols <- c(cols, list(
      jaspNg::jasp_col("chi", "\u03c7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int")
    ))
  }
  cols
}

#' Circular Multiple-Sample Tests analysis (`jaspCircularNg`).
#' @export
CircularStatisticsMultipleSampleTests <- jaspNg::jasp_analysis(
  "CircularStatisticsMultipleSampleTests",
  options    = CircularStatisticsMultipleSampleTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  dep_col <- if (!is.null(opts$dependent) && nzchar(opts$dependent)) {
    as.character(opts$dependent)[1L]
  } else {
    ""
  }
  fixed_factors <- as.character(opts$fixed_factors)
  fixed_factors <- fixed_factors[!is.na(fixed_factors) & nzchar(fixed_factors)]

  want_one_way <- isTRUE(opts$watson_williams) || isTRUE(opts$watson_wheeler)
  want_hk      <- isTRUE(opts$harrison_kanji)
  ready        <- nzchar(dep_col) && length(fixed_factors) > 0L
  ready_hk     <- nzchar(dep_col) && length(fixed_factors) >= 2L

  one_way_cols <- .multi_one_way_cols(opts)
  one_way_base_fns <- list(
    jaspNg::jasp_footnote("note_period", "All statistics are calculated on a normalized period of 2\u03c0.")
  )
  if (isTRUE(opts$watson_wheeler)) {
    one_way_base_fns[[length(one_way_base_fns) + 1L]] <- jaspNg::jasp_footnote(
      "note_ww_df",
      "The degrees of freedom of the \u03c7\u00b2-distribution to which W is compared.",
      target = "col",
      col    = "df"
    )
  }
  one_way_base_fns[[length(one_way_base_fns) + 1L]] <- jaspNg::jasp_footnote(
    "note_citations",
    sprintf("References: %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR)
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
    if (want_one_way) {
      report$table("oneWayAnovaTable", "One-way ANOVA", columns = one_way_cols, rows = list(), footnotes = one_way_base_fns)
    }
    if (want_hk) {
      report$table(
        "twoWayAnovaTable",
        "Two-way ANOVA (Harrison-Kanji Test)",
        columns   = .multi_two_way_cols(large_kappa = FALSE),
        rows      = list(),
        footnotes = hk_empty_fns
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
    if (identical(chk$error, "factor_levels")) {
      return(.circ_emit_error(report, "factor_levels", sprintf("Factor %s must have at least 2 levels.", fac_label)))
    }
    if (identical(chk$error, "infinity")) {
      return(.circ_emit_error(report, "infinity", sprintf("Dependent variable %s contains infinity values.", dep_label)))
    }
    if (identical(chk$error, "observations")) {
      return(.circ_emit_error(
        report, "observations",
        sprintf("Dependent variable %s has fewer than 1 valid observation in level %s of factor %s.", dep_label, chk$level, fac_label)
      ))
    }
    if (identical(chk$error, "variance")) {
      return(.circ_emit_error(
        report, "variance",
        sprintf("Dependent variable %s has zero variance in level %s of factor %s.", dep_label, chk$level, fac_label)
      ))
    }
    if (identical(chk$error, "concentration")) {
      return(.circ_emit_error(
        report, "concentration",
        .circ_concentration_error_msg(chk$rho, dep_label, fac_label = fac_label)
      ))
    }
    fac_entries[[length(fac_entries) + 1L]] <- list(fac = fac, fac_label = fac_label, view = sub_view)
  }

  # Table 1: One-way ANOVA
  if (want_one_way) {
    rows <- list()
    fns <- one_way_base_fns
    for (fi in seq_along(fac_entries)) {
      fe <- fac_entries[[fi]]

      if (isTRUE(opts$watson_williams)) {
        res <- .compute_watson_williams_slice(fe$view, dep_col, fe$fac, period_value)
        row_obj <- list(
          fac      = fe$fac_label,
          testName = "Watson-Williams",
          p        = .circ_cell(res$p),
          f        = .circ_cell(res$f),
          df1      = .circ_cell(res$df1, is_int = TRUE),
          df2      = .circ_cell(res$df2, is_int = TRUE)
        )
        if (isTRUE(opts$watson_wheeler)) {
          row_obj["w"]  <- list(NULL)
          row_obj["df"] <- list(NULL)
        }
        rows[[length(rows) + 1L]] <- row_obj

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

      if (isTRUE(opts$watson_wheeler)) {
        res <- .compute_watson_wheeler_slice(fe$view, dep_col, fe$fac, period_value)
        row_obj <- list(
          fac      = fe$fac_label,
          testName = "Watson-Wheeler",
          p        = .circ_cell(res$p),
          w        = .circ_cell(res$w),
          df       = .circ_cell(res$df, is_int = TRUE)
        )
        if (isTRUE(opts$watson_williams)) {
          row_obj["f"]   <- list(NULL)
          row_obj["df1"] <- list(NULL)
          row_obj["df2"] <- list(NULL)
        }
        rows[[length(rows) + 1L]] <- row_obj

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
        "twoWayAnovaTable",
        "Two-way ANOVA (Harrison-Kanji Test)",
        columns   = .multi_two_way_cols(large_kappa = FALSE),
        rows      = list(),
        footnotes = hk_empty_fns
      )
      return(report)
    }

    fac1 <- fixed_factors[1L]
    fac2 <- fixed_factors[2L]
    fac1_label <- .circ_decode(data, fac1)
    fac2_label <- .circ_decode(data, fac2)
    sub_hk <- data$select(c(dep_col, fac1, fac2))
    hk <- .compute_harrison_kanji_slice(sub_hk, dep_col, fac1, fac2, period_value)

    if (identical(hk$error, "cells_obs")) {
      return(.circ_emit_error(
        report, "hk_observations",
        "Harrison-Kanji test requires at least 2 complete observations in each cell."
      ))
    }
    if (identical(hk$error, "cells_var")) {
      return(.circ_emit_error(
        report, "hk_variance",
        "Harrison-Kanji test requires non-zero variance in each cell."
      ))
    }
    if (identical(hk$error, "factor_levels")) {
      return(.circ_emit_error(
        report, "hk_factor_levels",
        "Harrison-Kanji test requires at least 2 observed levels for each of the first two factors after removing missing rows."
      ))
    }

    kappa <- hk$estimated_kappa
    large_k <- isTRUE(hk$large_kappa)
    cmp_str <- if (large_k) "> 2" else "< 2"
    hk_fns <- list(
      jaspNg::jasp_footnote(
        "note_hk_period",
        sprintf(
          "All statistics are calculated on a normalized period of 2\u03c0. Estimated \u03ba is %s (%s). The respective routine was run.",
          .circ_format_scalar(round(kappa, 2L)), cmp_str
        )
      ),
      jaspNg::jasp_footnote(
        "note_hk_citations",
        sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_HARRISON)
      )
    )

    if (large_k) {
      hk_rows <- list(
        list(fac = fac1_label,    p = .circ_cell(hk$fac1$p),  f = .circ_cell(hk$fac1$f),  df = .circ_cell(hk$fac1$df, TRUE),     ss = .circ_cell(hk$fac1$ss),     ms = .circ_cell(hk$fac1$ms)),
        list(fac = fac2_label,    p = .circ_cell(hk$fac2$p),  f = .circ_cell(hk$fac2$f),  df = .circ_cell(hk$fac2$df, TRUE),     ss = .circ_cell(hk$fac2$ss),     ms = .circ_cell(hk$fac2$ms)),
        list(fac = "Interaction", p = .circ_cell(hk$inter$p), f = .circ_cell(hk$inter$f), df = .circ_cell(hk$inter$df, TRUE),    ss = .circ_cell(hk$inter$ss),    ms = .circ_cell(hk$inter$ms)),
        list(fac = "Residual",    p = NULL,                   f = NULL,                   df = .circ_cell(hk$residual$df, TRUE), ss = .circ_cell(hk$residual$ss), ms = .circ_cell(hk$residual$ms))
      )
    } else {
      hk_rows <- list(
        list(fac = fac1_label,    p = .circ_cell(hk$fac1$p),  chi = .circ_cell(hk$fac1$chi),  df = .circ_cell(hk$fac1$df, TRUE)),
        list(fac = fac2_label,    p = .circ_cell(hk$fac2$p),  chi = .circ_cell(hk$fac2$chi),  df = .circ_cell(hk$fac2$df, TRUE)),
        list(fac = "Interaction", p = .circ_cell(hk$inter$p), chi = .circ_cell(hk$inter$chi), df = .circ_cell(hk$inter$df, TRUE))
      )
    }

    report$table(
      "twoWayAnovaTable",
      "Two-way ANOVA (Harrison-Kanji Test)",
      columns   = .multi_two_way_cols(large_kappa = large_k),
      rows      = hk_rows,
      footnotes = hk_fns
    )
  }

  report
}
