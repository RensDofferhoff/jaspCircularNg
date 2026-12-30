# `CircularStatisticsOneSampleTests` analysis for NEO JASP R NG (`jaspCircularNg`).
# Powered by CRAN `circular` (`rao.spacing.test`, `rayleigh.test`, `watson.test`,
# `mle.vonmises`, `mean.circular`, `rho.circular`) + Fisher (1993) V-test.

CircularStatisticsOneSampleTestsOptions <- jaspNg::jasp_options(
  variables             = jaspNg::opt_vars(default = character(0)),
  split_variable        = jaspNg::opt_var(default = ""),
  period                = jaspNg::opt_enum(c("pi", "pi2", "custom"), default = "pi2"),
  custom_period         = jaspNg::opt_number(default = 360),
  rao                   = jaspNg::opt_bool(default = TRUE),
  rao_alpha             = jaspNg::opt_enum(c("0.001", "0.01", "0.05", "0.1"), default = "0.01"),
  rayleigh              = jaspNg::opt_bool(default = FALSE),
  modified_rayleigh     = jaspNg::opt_bool(default = FALSE),
  test_value            = jaspNg::opt_number(default = 180),
  von_mises_check       = jaspNg::opt_bool(default = FALSE),
  von_mises_check_alpha = jaspNg::opt_enum(c("0.01", "0.05", "0.1"), default = "0.01")
)

# Validate one (variable, optional level) slice for one-sample tests.
.validate_one_sample_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  if (isTRUE(sl$has_inf)) {
    return(list(has_inf = TRUE, n_valid = sl$n_valid, zero_var = TRUE, rho = NA_real_))
  }
  if (sl$n_valid < 1L) {
    return(list(has_inf = FALSE, n_valid = sl$n_valid, zero_var = TRUE, rho = NA_real_))
  }
  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)
  rho <- .circ_with_null_device(suppressWarnings(as.numeric(circular::rho.circular(circ))[1L]))
  list(
    has_inf  = FALSE,
    n_valid  = sl$n_valid,
    zero_var = .circ_is_zero_variance(sl$values),
    rho      = rho
  )
}

# Rao's spacing statistic (alpha-independent inside step so alpha toggles hit CAS!).
.compute_rao_stat_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)
  res <- .circ_with_null_device(suppressWarnings(circular::rao.spacing.test(circ, alpha = 0)))
  list(
    statistic = as.numeric(res$statistic)[1L],
    n         = as.integer(res$n)[1L]
  )
}

# Look up Russell & Levitin (1995) critical value from `circular::rao.table`.
.circ_rao_critical <- function(n, alpha) {
  alpha_num <- as.numeric(alpha)[1L]
  alphas <- c(0.001, 0.01, 0.05, 0.1)
  col_idx <- which.min(abs(alphas - alpha_num))
  counts <- c(
    4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23,
    24, 25, 26, 27, 28, 29, 30, 35, 40, 45, 50, 75, 100, 150, 200, 300, 400,
    500, 600, 700, 800, 900, 1000
  )
  row_idx <- which.min(abs(counts - as.numeric(n)[1L]))
  env <- new.env(parent = emptyenv())
  utils::data("rao.table", package = "circular", envir = env)
  as.numeric(env$rao.table[row_idx, col_idx])[1L]
}

# Rayleigh test of uniformity via `circular::rayleigh.test`.
.compute_rayleigh_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)
  res <- .circ_with_null_device(suppressWarnings(circular::rayleigh.test(circ)))
  list(
    statistic = as.numeric(res$statistic)[1L],
    p         = as.numeric(res$p.value)[1L]
  )
}

# Modified Rayleigh (V) test against `test_value` (Fisher 1993, p. 69, exact Classic parity).
.compute_modified_rayleigh_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, test_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)
  n <- length(rad)
  mu0 <- .circ_normalize_angles(test_value, period_value)

  out <- .circ_with_null_device({
    mean_dir <- suppressWarnings(as.numeric(circular::mean.circular(circ))[1L])
    rho      <- suppressWarnings(as.numeric(circular::rho.circular(circ))[1L])
    r0_bar   <- rho * cos(mean_dir - mu0)
    z0       <- sqrt(2 * n) * r0_bar
    pz       <- stats::pnorm(z0)
    fz       <- stats::dnorm(z0)
    p_val    <- 1 - pz + fz * (
      (3 * z0 - z0^3) / (16 * n) +
        (15 * z0 + 305 * z0^3 - 125 * z0^5 + 9 * z0^7) / (4608 * n^2)
    )
    list(statistic = as.numeric(r0_bar)[1L], p = as.numeric(p_val)[1L])
  })
  out
}

# Von Mises goodness-of-fit via `circular::watson.test` + `circular::mle.vonmises`.
# Alpha-independent inside step so changing `vonMisesCheckAlpha` hits CAS!
.compute_von_mises_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)

  .circ_with_null_device({
    kappa <- suppressWarnings(as.numeric(circular::mle.vonmises(circ, bias = FALSE)$kappa)[1L])
    if (!is.finite(kappa)) {
      return(list(
        error = sprintf(
          "Estimated %s is infinite, could not compute results. Your data is too concentrated to calculate the assumption check.",
          "\u03ba"
        )
      ))
    }
    w_res <- suppressWarnings(circular::watson.test(circ, alpha = 0, dist = "vonmises"))
    list(
      error     = NULL,
      statistic = as.numeric(w_res$statistic)[1L],
      row_idx   = as.integer(w_res$row)[1L],
      kappa     = kappa
    )
  })
}

# Critical values copied verbatim from `circular::print.watson.test` (Lockhart & Stephens 1985).
.circ_von_mises_critical <- function(row_idx, alpha) {
  u2_crits <- cbind(
    c(0, 0.5, 1, 1.5, 2, 4, 100),
    c(0.052, 0.056, 0.066, 0.077, 0.084, 0.093, 0.096),
    c(0.061, 0.066, 0.079, 0.092, 0.101, 0.113, 0.117),
    c(0.081, 0.09,  0.11,  0.128, 0.142, 0.158, 0.164)
  )
  a <- as.numeric(alpha)[1L]
  col_idx <- if (abs(a - 0.1) < 1e-9) {
    2L
  } else if (abs(a - 0.05) < 1e-9) {
    3L
  } else {
    4L
  }
  r <- min(max(as.integer(row_idx)[1L], 1L), nrow(u2_crits))
  as.numeric(u2_crits[r, col_idx])[1L]
}

.one_sample_uniformity_cols <- function(opts, wants_split) {
  cols <- list(jaspNg::jasp_col("variable", "Variable", "string", combine_above = TRUE))
  if (wants_split) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("level", "Level", "string", combine_above = TRUE)
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("testName", "Test", "string")
  if (isTRUE(opts$rayleigh) || isTRUE(opts$modified_rayleigh)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("p", "p", "pvalue")
  }
  if (isTRUE(opts$rao)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("alpha", "\u03b1", "number")
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("criticalValue", "Critical", "number")
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("statistic", "Statistic", "number")
  cols
}

.one_sample_von_mises_cols <- function(wants_split) {
  cols <- list(jaspNg::jasp_col("variable", "Variable", "string", combine_above = TRUE))
  if (wants_split) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("level", "Level", "string", combine_above = TRUE)
  }
  cols <- c(cols, list(
    jaspNg::jasp_col("alpha", "\u03b1", "number"),
    jaspNg::jasp_col("critical", "Critical", "number"),
    jaspNg::jasp_col("statistic", "U\u00b2", "number"),
    jaspNg::jasp_col("kappa", "Est. \u03ba", "number")
  ))
  cols
}

#' Circular One-Sample Tests analysis (`jaspCircularNg`).
#' @export
CircularStatisticsOneSampleTests <- jaspNg::jasp_analysis(
  "CircularStatisticsOneSampleTests",
  options    = CircularStatisticsOneSampleTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  variables <- as.character(opts$variables)
  variables <- variables[!is.na(variables) & nzchar(variables)]
  split_col <- if (!is.null(opts$split_variable) && nzchar(opts$split_variable)) {
    as.character(opts$split_variable)[1L]
  } else {
    ""
  }
  wants_split <- nzchar(split_col)

  need_uniformity <- isTRUE(opts$rao) || isTRUE(opts$rayleigh) || isTRUE(opts$modified_rayleigh)
  need_vm         <- isTRUE(opts$von_mises_check)

  unif_cols <- .one_sample_uniformity_cols(opts, wants_split)
  vm_cols   <- .one_sample_von_mises_cols(wants_split)

  unif_base_fns <- list(
    jaspNg::jasp_footnote("note_period", "All statistics are calculated on a normalized period of 2\u03c0."),
    jaspNg::jasp_footnote(
      "note_citations",
      sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_RAO)
    )
  )
  vm_base_fns <- list(
    jaspNg::jasp_footnote(
      "note_vm_alpha",
      sprintf(
        "The test is run with \u03b1 = %s, so please compare the statistics to the critical value.",
        opts$von_mises_check_alpha
      )
    ),
    jaspNg::jasp_footnote(
      "note_vm_citations",
      sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_LOCKHART)
    )
  )

  if (length(variables) == 0L) {
    if (need_uniformity) {
      report$table("oneSampleTable", "Uniformity Tests", columns = unif_cols, rows = list(), footnotes = unif_base_fns)
    }
    if (need_vm) {
      report$table("vonMisesCheckTable", "Von Mises Assumption Check", columns = vm_cols, rows = list(), footnotes = vm_base_fns)
    }
    return(report)
  }

  per <- .circ_resolve_period(opts$period, opts$custom_period)
  if (!isTRUE(per$ok)) {
    return(.circ_emit_error(report, "invalid_period", per$message, title = "Invalid Period"))
  }
  period_value <- per$value

  split_levels <- character(0)
  if (wants_split) {
    split_df <- data$select(split_col)$to_data_frame()
    split_levels <- jaspNg::jasp_factor_levels(split_df[[split_col]])
    if (length(split_levels) < 1L) {
      return(.circ_emit_error(
        report, "factor_levels",
        sprintf("Factor %s contains fewer than 1 level.", .circ_decode(data, split_col))
      ))
    }
  }

  # Validate each (variable, optional level) slice outside steps.
  slices <- list()
  for (var in variables) {
    jaspNg::jasp_check_cancelled()
    var_label <- .circ_decode(data, var)
    if (wants_split) {
      sub_view <- data$select(c(var, split_col))
      for (lvl in split_levels) {
        jaspNg::jasp_check_cancelled()
        chk <- .validate_one_sample_slice(sub_view, var, period_value, split_col = split_col, level_val = lvl)
        if (isTRUE(chk$has_inf)) {
          return(.circ_emit_error(report, "infinity", sprintf("Variable %s contains infinity values in level %s.", var_label, lvl)))
        }
        if (chk$n_valid < 1L) {
          return(.circ_emit_error(report, "observations", sprintf("Variable %s has fewer than 1 valid observation in level %s.", var_label, lvl)))
        }
        if (isTRUE(opts$rao) && chk$n_valid < 4L) {
          return(.circ_emit_error(report, "observations", sprintf("Rao's spacing test requires at least 4 valid observations for %s in level %s.", var_label, lvl)))
        }
        if (isTRUE(opts$von_mises_check) && isTRUE(chk$zero_var)) {
          return(.circ_emit_error(report, "variance", sprintf("Variable %s has zero variance in level %s.", var_label, lvl)))
        }
        conc_msg <- .circ_concentration_error_msg(chk$rho, var_label, level_label = lvl)
        if (!is.null(conc_msg)) {
          return(.circ_emit_error(report, "concentration", conc_msg))
        }
        slices[[length(slices) + 1L]] <- list(var = var, var_label = var_label, level = lvl, view = sub_view)
      }
    } else {
      sub_view <- data$select(var)
      chk <- .validate_one_sample_slice(sub_view, var, period_value)
      if (isTRUE(chk$has_inf)) {
        return(.circ_emit_error(report, "infinity", sprintf("Variable %s contains infinity values.", var_label)))
      }
      if (chk$n_valid < 1L) {
        return(.circ_emit_error(report, "observations", sprintf("Variable %s has fewer than 1 valid observation.", var_label)))
      }
      if (isTRUE(opts$rao) && chk$n_valid < 4L) {
        return(.circ_emit_error(report, "observations", sprintf("Rao's spacing test requires at least 4 valid observations for %s.", var_label)))
      }
      if (isTRUE(opts$von_mises_check) && isTRUE(chk$zero_var)) {
        return(.circ_emit_error(report, "variance", sprintf("Variable %s has zero variance.", var_label)))
      }
      conc_msg <- .circ_concentration_error_msg(chk$rho, var_label)
      if (!is.null(conc_msg)) {
        return(.circ_emit_error(report, "concentration", conc_msg))
      }
      slices[[length(slices) + 1L]] <- list(var = var, var_label = var_label, level = NULL, view = sub_view)
    }
  }

  # Table 1: Uniformity Tests
  if (need_uniformity) {
    rows <- list()
    fns <- unif_base_fns
    rao_alpha_num <- as.numeric(opts$rao_alpha)
    rao_fn_text <- sprintf(
      "The Rao spacing test was run with \u03b1 = %s, so please compare the statistics to the critical value.",
      opts$rao_alpha
    )
    v_label <- sprintf("V against %s", .circ_format_scalar(opts$test_value))

    for (si in seq_along(slices)) {
      sl <- slices[[si]]
      sc <- if (wants_split) split_col else NULL

      if (isTRUE(opts$rao)) {
        res <- .compute_rao_stat_slice(sl$view, sl$var, period_value, split_col = sc, level_val = sl$level)
        crit <- .circ_rao_critical(res$n, rao_alpha_num)
        row_obj <- list(
          variable      = sl$var_label,
          testName      = "Rao's spacing",
          alpha         = .circ_cell(rao_alpha_num),
          criticalValue = .circ_cell(crit),
          statistic     = .circ_cell(res$statistic)
        )
        if (wants_split) row_obj$level <- sl$level
        if (isTRUE(opts$rayleigh) || isTRUE(opts$modified_rayleigh)) row_obj["p"] <- list(NULL)
        r_idx <- length(rows)
        rows[[r_idx + 1L]] <- row_obj
        fns[[length(fns) + 1L]] <- jaspNg::jasp_footnote(
          id     = jaspNg::jasp_safe_slug_id("fn_rao", paste0(sl$var_label, "_", sl$level %||% ""), si),
          text   = rao_fn_text,
          target = "cell",
          row    = r_idx,
          col    = "testName"
        )
      }

      if (isTRUE(opts$rayleigh)) {
        res <- .compute_rayleigh_slice(sl$view, sl$var, period_value, split_col = sc, level_val = sl$level)
        row_obj <- list(
          variable  = sl$var_label,
          testName  = "Rayleigh",
          p         = .circ_cell(res$p),
          statistic = .circ_cell(res$statistic)
        )
        if (wants_split) row_obj$level <- sl$level
        if (isTRUE(opts$rao)) {
          row_obj["alpha"] <- list(NULL)
          row_obj["criticalValue"] <- list(NULL)
        }
        rows[[length(rows) + 1L]] <- row_obj
      }

      if (isTRUE(opts$modified_rayleigh)) {
        res <- .compute_modified_rayleigh_slice(
          sl$view, sl$var, period_value, opts$test_value, split_col = sc, level_val = sl$level
        )
        row_obj <- list(
          variable  = sl$var_label,
          testName  = v_label,
          p         = .circ_cell(res$p),
          statistic = .circ_cell(res$statistic)
        )
        if (wants_split) row_obj$level <- sl$level
        if (isTRUE(opts$rao)) {
          row_obj["alpha"] <- list(NULL)
          row_obj["criticalValue"] <- list(NULL)
        }
        rows[[length(rows) + 1L]] <- row_obj
      }
    }

    report$table("oneSampleTable", "Uniformity Tests", columns = unif_cols, rows = rows, footnotes = fns)
  }

  # Table 2: Von Mises Assumption Check
  if (need_vm) {
    vm_rows <- list()
    vm_fns <- vm_base_fns
    vm_alpha_num <- as.numeric(opts$von_mises_check_alpha)

    for (si in seq_along(slices)) {
      sl <- slices[[si]]
      sc <- if (wants_split) split_col else NULL
      res <- .compute_von_mises_slice(sl$view, sl$var, period_value, split_col = sc, level_val = sl$level)
      if (!is.null(res$error)) {
        return(.circ_emit_error(report, "von_mises_kappa", res$error))
      }
      crit <- .circ_von_mises_critical(res$row_idx, vm_alpha_num)
      row_obj <- list(
        variable  = sl$var_label,
        alpha     = .circ_cell(vm_alpha_num),
        critical  = .circ_cell(crit),
        statistic = .circ_cell(res$statistic),
        kappa     = .circ_cell(res$kappa)
      )
      if (wants_split) row_obj$level <- sl$level
      r_idx <- length(vm_rows)
      vm_rows[[r_idx + 1L]] <- row_obj
      if (is.finite(res$kappa) && res$kappa < 1.0) {
        vm_fns[[length(vm_fns) + 1L]] <- jaspNg::jasp_footnote(
          id     = jaspNg::jasp_safe_slug_id("fn_kappa", paste0(sl$var_label, "_", sl$level %||% ""), si),
          text   = "Do not trust a significant result where \u03ba is small (< 1). The data could rather be uniform.",
          target = "cell",
          row    = r_idx,
          col    = "kappa"
        )
      }
    }

    report$table("vonMisesCheckTable", "Von Mises Assumption Check", columns = vm_cols, rows = vm_rows, footnotes = vm_fns)
  }

  report
}
