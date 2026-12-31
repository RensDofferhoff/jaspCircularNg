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

.CIRC_RAO_CACHE  <- new.env(parent = emptyenv())
.CIRC_RAO_COUNTS <- c(4:30, seq(35, 50, 5), 75, 100, 150, seq(200, 1000, 100))

# Load & memoize Russell & Levitin (1995) `rao.table` from `circular` (base R only).
.circ_rao_table <- function() {
  if (is.null(.CIRC_RAO_CACHE$rao_table)) {
    env <- new.env(parent = emptyenv())
    rda <- system.file("data", "rao.table.rda", package = "circular")
    if (nzchar(rda) && file.exists(rda)) {
      load(rda, envir = env)
    } else {
      env$rao.table <- get("rao.table", envir = asNamespace("circular"))
    }
    .CIRC_RAO_CACHE$rao_table <- env$rao.table
  }
  .CIRC_RAO_CACHE$rao_table
}

# Look up Russell & Levitin (1995) critical value from `circular`'s `rao.table`.
.circ_rao_critical <- function(n, alpha) {
  col_idx <- which.min(abs(c(0.001, 0.01, 0.05, 0.1) - as.numeric(alpha)[1L]))
  row_idx <- which.min(abs(.CIRC_RAO_COUNTS - as.numeric(n)[1L]))
  as.numeric(.circ_rao_table()[row_idx, col_idx])[1L]
}

# Critical values copied verbatim from `circular::print.watson.test` (Lockhart & Stephens 1985).
.CIRC_VM_CRITS <- cbind(
  c(0.052, 0.056, 0.066, 0.077, 0.084, 0.093, 0.096),
  c(0.061, 0.066, 0.079, 0.092, 0.101, 0.113, 0.117),
  c(0.081, 0.090, 0.110, 0.128, 0.142, 0.158, 0.164)
)

.circ_von_mises_critical <- function(row_idx, alpha) {
  col_idx <- which.min(abs(c(0.1, 0.05, 0.01) - as.numeric(alpha)[1L]))
  r <- min(max(as.integer(row_idx)[1L], 1L), nrow(.CIRC_VM_CRITS))
  as.numeric(.CIRC_VM_CRITS[r, col_idx])[1L]
}

# Validate one (variable, optional level) slice for one-sample tests.
.validate_one_sample_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  if (isTRUE(sl$has_inf) || sl$n_valid < 1L) {
    return(list(has_inf = isTRUE(sl$has_inf), n_valid = sl$n_valid, zero_var = TRUE, rho = NA_real_))
  }
  rad <- .circ_normalize_angles(sl$values, period_value)
  rho <- jaspNg::jasp_with_sandbox_guards(.circ_rho(rad), suppress_warnings = TRUE)
  list(has_inf = FALSE, n_valid = sl$n_valid, zero_var = .circ_is_zero_variance(sl$values), rho = rho)
}

# Rao's spacing statistic (alpha-independent inside step so alpha toggles hit CAS!).
.compute_rao_stat_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sc <- .circ_slice_circular(view, var_col, period_value, split_col = split_col, level_val = level_val)
  res <- jaspNg::jasp_with_sandbox_guards(circular::rao.spacing.test(sc$circ, alpha = 0), suppress_warnings = TRUE)
  list(statistic = as.numeric(res$statistic)[1L], n = as.integer(res$n)[1L])
}

# Rayleigh test of uniformity via `circular::rayleigh.test`.
.compute_rayleigh_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sc <- .circ_slice_circular(view, var_col, period_value, split_col = split_col, level_val = level_val)
  res <- jaspNg::jasp_with_sandbox_guards(circular::rayleigh.test(sc$circ), suppress_warnings = TRUE)
  list(statistic = as.numeric(res$statistic)[1L], p = as.numeric(res$p.value)[1L])
}

# Modified Rayleigh (V) test against `test_value` (Fisher 1993, p. 69, exact Classic parity).
.compute_modified_rayleigh_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, test_value, split_col = NULL, level_val = NULL
) {
  sc <- .circ_slice_circular(view, var_col, period_value, split_col = split_col, level_val = level_val)
  mu0 <- .circ_normalize_angles(test_value, period_value)
  jaspNg::jasp_with_sandbox_guards({
    mean_dir <- as.numeric(circular::mean.circular(sc$circ))[1L]
    rho      <- as.numeric(circular::rho.circular(sc$circ))[1L]
    r0_bar   <- rho * cos(mean_dir - mu0)
    z0       <- sqrt(2 * sc$n) * r0_bar
    p_val    <- 1 - stats::pnorm(z0) + stats::dnorm(z0) * (
      (3 * z0 - z0^3) / (16 * sc$n) +
        (15 * z0 + 305 * z0^3 - 125 * z0^5 + 9 * z0^7) / (4608 * sc$n^2)
    )
    list(statistic = as.numeric(r0_bar)[1L], p = as.numeric(p_val)[1L])
  }, suppress_warnings = TRUE)
}

# Von Mises goodness-of-fit via `circular::watson.test` + `circular::mle.vonmises`.
# Alpha-independent inside step so changing `vonMisesCheckAlpha` hits CAS!
.compute_von_mises_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sc <- .circ_slice_circular(view, var_col, period_value, split_col = split_col, level_val = level_val)
  jaspNg::jasp_with_sandbox_guards({
    kappa <- as.numeric(circular::mle.vonmises(sc$circ, bias = FALSE)$kappa)[1L]
    if (!is.finite(kappa)) {
      return(list(
        error = sprintf(
          "Estimated %s is infinite, could not compute results. Your data is too concentrated to calculate the assumption check.",
          "\u03ba"
        )
      ))
    }
    w_res <- circular::watson.test(sc$circ, alpha = 0, dist = "vonmises")
    list(error = NULL, statistic = as.numeric(w_res$statistic)[1L], row_idx = as.integer(w_res$row)[1L], kappa = kappa)
  }, suppress_warnings = TRUE)
}

.one_sample_uniformity_cols <- function(opts, wants_split) {
  cols <- list(jaspNg::jasp_col("variable", "Variable", "string", combine_above = TRUE))
  if (wants_split) cols <- c(cols, list(jaspNg::jasp_col("level", "Level", "string", combine_above = TRUE)))
  cols <- c(cols, list(jaspNg::jasp_col("testName", "Test", "string")))
  if (isTRUE(opts$rayleigh) || isTRUE(opts$modified_rayleigh)) {
    cols <- c(cols, list(jaspNg::jasp_col("p", "p", "pvalue")))
  }
  if (isTRUE(opts$rao)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("alpha", "\u03b1", "number"),
      jaspNg::jasp_col("criticalValue", "Critical", "number")
    ))
  }
  c(cols, list(jaspNg::jasp_col("statistic", "Statistic", "number")))
}

.one_sample_von_mises_cols <- function(wants_split) {
  cols <- list(jaspNg::jasp_col("variable", "Variable", "string", combine_above = TRUE))
  if (wants_split) cols <- c(cols, list(jaspNg::jasp_col("level", "Level", "string", combine_above = TRUE)))
  c(cols, list(
    jaspNg::jasp_col("alpha", "\u03b1", "number"),
    jaspNg::jasp_col("critical", "Critical", "number"),
    jaspNg::jasp_col("statistic", "U\u00b2", "number"),
    jaspNg::jasp_col("kappa", "Est. \u03ba", "number")
  ))
}

#' Circular One-Sample Tests analysis (`jaspCircularNg`).
#' @export
CircularStatisticsOneSampleTests <- jaspNg::jasp_analysis(
  "CircularStatisticsOneSampleTests",
  options    = CircularStatisticsOneSampleTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  variables <- .circ_clean_vars(opts$variables)
  split_col <- .circ_clean_var(opts$split_variable)
  wants_split <- nzchar(split_col)

  need_uniformity <- isTRUE(opts$rao) || isTRUE(opts$rayleigh) || isTRUE(opts$modified_rayleigh)
  need_vm         <- isTRUE(opts$von_mises_check)
  unif_cols       <- .one_sample_uniformity_cols(opts, wants_split)
  vm_cols         <- .one_sample_von_mises_cols(wants_split)

  unif_base_fns <- list(
    jaspNg::jasp_footnote("note_period", "All statistics are calculated on a normalized period of 2\u03c0."),
    jaspNg::jasp_footnote("note_citations", sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_RAO))
  )
  vm_base_fns <- list(
    jaspNg::jasp_footnote(
      "note_vm_alpha",
      sprintf("The test is run with \u03b1 = %s, so please compare the statistics to the critical value.", opts$von_mises_check_alpha)
    ),
    jaspNg::jasp_footnote("note_vm_citations", sprintf("References: %s %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR, .CIRC_CITATION_LOCKHART))
  )

  if (length(variables) == 0L) {
    if (need_uniformity) report$table("oneSampleTable", "Uniformity Tests", columns = unif_cols, rows = list(), footnotes = unif_base_fns)
    if (need_vm)         report$table("vonMisesCheckTable", "Von Mises Assumption Check", columns = vm_cols, rows = list(), footnotes = vm_base_fns)
    return(report)
  }

  per <- .circ_resolve_period(opts$period, opts$custom_period)
  if (!isTRUE(per$ok)) {
    return(.circ_emit_error(report, "invalid_period", per$message, title = "Invalid Period"))
  }
  period_value <- per$value

  split_levels <- character(0)
  if (wants_split) {
    split_levels <- .circ_split_levels(data, split_col)
    if (length(split_levels) < 1L) {
      return(.circ_emit_error(report, "factor_levels", sprintf("Factor %s contains fewer than 1 level.", .circ_decode(data, split_col))))
    }
  }

  # Validate each (variable, optional level) slice outside steps.
  slices <- list()
  sc_arg <- if (wants_split) split_col else NULL
  lvl_iter <- if (wants_split) as.list(split_levels) else list(NULL)
  for (var in variables) {
    jaspNg::jasp_check_cancelled()
    var_label <- .circ_decode(data, var)
    sub_view <- data$select(if (wants_split) c(var, split_col) else var)
    for (lvl in lvl_iter) {
      jaspNg::jasp_check_cancelled()
      chk <- .validate_one_sample_slice(sub_view, var, period_value, split_col = sc_arg, level_val = lvl)
      suffix <- if (is.null(lvl)) "." else sprintf(" in level %s.", lvl)
      if (isTRUE(chk$has_inf)) {
        return(.circ_emit_error(report, "infinity", sprintf("Variable %s contains infinity values%s", var_label, suffix)))
      }
      if (chk$n_valid < 1L) {
        return(.circ_emit_error(report, "observations", sprintf("Variable %s has fewer than 1 valid observation%s", var_label, suffix)))
      }
      if (isTRUE(opts$rao) && chk$n_valid < 4L) {
        return(.circ_emit_error(report, "observations", sprintf("Rao's spacing test requires at least 4 valid observations for %s%s", var_label, suffix)))
      }
      if (isTRUE(opts$von_mises_check) && isTRUE(chk$zero_var)) {
        return(.circ_emit_error(report, "variance", sprintf("Variable %s has zero variance%s", var_label, suffix)))
      }
      conc_msg <- .circ_concentration_error_msg(chk$rho, var_label, level_label = lvl)
      if (!is.null(conc_msg)) return(.circ_emit_error(report, "concentration", conc_msg))
      slices[[length(slices) + 1L]] <- list(var = var, var_label = var_label, level = lvl, view = sub_view)
    }
  }

  # Table 1: Uniformity Tests
  if (need_uniformity) {
    rows <- list()
    fns <- unif_base_fns
    has_p <- isTRUE(opts$rayleigh) || isTRUE(opts$modified_rayleigh)
    has_rao <- isTRUE(opts$rao)
    rao_alpha_num <- as.numeric(opts$rao_alpha)
    rao_fn_text <- sprintf(
      "The Rao spacing test was run with \u03b1 = %s, so please compare the statistics to the critical value.",
      opts$rao_alpha
    )
    v_label <- sprintf("V against %s", .circ_format_scalar(opts$test_value))

    make_unif_row <- function(sl, test_name, stat, p = NULL, alpha = NULL, crit = NULL) {
      row_obj <- list(variable = sl$var_label)
      if (wants_split) row_obj$level <- sl$level
      row_obj$testName <- test_name
      if (has_p) row_obj["p"] <- list(jaspNg::jasp_cell_num(p))
      if (has_rao) {
        row_obj["alpha"] <- list(jaspNg::jasp_cell_num(alpha))
        row_obj["criticalValue"] <- list(jaspNg::jasp_cell_num(crit))
      }
      row_obj["statistic"] <- list(jaspNg::jasp_cell_num(stat))
      row_obj
    }

    for (si in seq_along(slices)) {
      sl <- slices[[si]]
      if (has_rao) {
        res <- .compute_rao_stat_slice(sl$view, sl$var, period_value, split_col = sc_arg, level_val = sl$level)
        r_idx <- length(rows)
        rows[[r_idx + 1L]] <- make_unif_row(
          sl, "Rao's spacing", res$statistic, alpha = rao_alpha_num, crit = .circ_rao_critical(res$n, rao_alpha_num)
        )
        fns[[length(fns) + 1L]] <- jaspNg::jasp_footnote(
          id = jaspNg::jasp_safe_slug_id("fn_rao", paste0(sl$var_label, "_", sl$level %||% ""), si),
          text = rao_fn_text, target = "cell", row = r_idx, col = "testName"
        )
      }
      if (isTRUE(opts$rayleigh)) {
        res <- .compute_rayleigh_slice(sl$view, sl$var, period_value, split_col = sc_arg, level_val = sl$level)
        rows[[length(rows) + 1L]] <- make_unif_row(sl, "Rayleigh", res$statistic, p = res$p)
      }
      if (isTRUE(opts$modified_rayleigh)) {
        res <- .compute_modified_rayleigh_slice(
          sl$view, sl$var, period_value, opts$test_value, split_col = sc_arg, level_val = sl$level
        )
        rows[[length(rows) + 1L]] <- make_unif_row(sl, v_label, res$statistic, p = res$p)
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
      res <- .compute_von_mises_slice(sl$view, sl$var, period_value, split_col = sc_arg, level_val = sl$level)
      if (!is.null(res$error)) return(.circ_emit_error(report, "von_mises_kappa", res$error))

      row_obj <- list(
        variable  = sl$var_label,
        alpha     = jaspNg::jasp_cell_num(vm_alpha_num),
        critical  = jaspNg::jasp_cell_num(.circ_von_mises_critical(res$row_idx, vm_alpha_num)),
        statistic = jaspNg::jasp_cell_num(res$statistic),
        kappa     = jaspNg::jasp_cell_num(res$kappa)
      )
      if (wants_split) row_obj$level <- sl$level
      r_idx <- length(vm_rows)
      vm_rows[[r_idx + 1L]] <- row_obj
      if (is.finite(res$kappa) && res$kappa < 1.0) {
        vm_fns[[length(vm_fns) + 1L]] <- jaspNg::jasp_footnote(
          id     = jaspNg::jasp_safe_slug_id("fn_kappa", paste0(sl$var_label, "_", sl$level %||% ""), si),
          text   = "Do not trust a significant result where \u03ba is small (< 1). The data could rather be uniform.",
          target = "cell", row = r_idx, col = "kappa"
        )
      }
    }

    report$table("vonMisesCheckTable", "Von Mises Assumption Check", columns = vm_cols, rows = vm_rows, footnotes = vm_fns)
  }

  report
}
