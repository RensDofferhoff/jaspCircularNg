# `CircularStatisticsDescriptives` analysis for NEO JASP R NG (`jaspCircularNg`).
# Powered by CRAN `circular`, per-(variable, level) BLAKE3 CAS step caching,
# D11 `_end` token safety, preserved factor ordering, and theme-free VL6 plots.

CircularStatisticsDescriptivesOptions <- jaspNg::jasp_options(
  variables                     = jaspNg::opt_vars(default = character(0)),
  split_variable                = jaspNg::opt_var(default = ""),
  period                        = jaspNg::opt_enum(c("pi", "pi2", "custom"), default = "pi2"),
  custom_period                 = jaspNg::opt_number(default = 360),
  distribution_plot             = jaspNg::opt_bool(default = FALSE),
  distribution_plot_point_stack = jaspNg::opt_bool(default = FALSE),
  distribution_plot_mean_vector = jaspNg::opt_bool(default = FALSE),
  distribution_plot_histogram   = jaspNg::opt_bool(default = FALSE),
  mean_direction                = jaspNg::opt_bool(default = TRUE),
  mean_length                   = jaspNg::opt_bool(default = FALSE),
  median                        = jaspNg::opt_bool(default = FALSE),
  standard_deviation            = jaspNg::opt_bool(default = TRUE),
  variance                      = jaspNg::opt_bool(default = FALSE),
  range                         = jaspNg::opt_bool(default = FALSE)
)

.CIRC_DESCR_STATS <- list(
  list(opt = NULL,                 key = "n_valid",        label = "Valid",                 is_int = TRUE,  orig_scale = FALSE),
  list(opt = NULL,                 key = "n_missing",      label = "Missing",               is_int = TRUE,  orig_scale = FALSE),
  list(opt = "mean_direction",     key = "mean_direction", label = "Mean Direction",        is_int = FALSE, orig_scale = TRUE),
  list(opt = "mean_length",        key = "mean_length",    label = "Mean Resultant Length", is_int = FALSE, orig_scale = FALSE),
  list(opt = "median",             key = "median",         label = "Median",                is_int = FALSE, orig_scale = TRUE),
  list(opt = "standard_deviation", key = "std_dev",        label = "Standard Deviation",    is_int = FALSE, orig_scale = FALSE),
  list(opt = "variance",           key = "variance",       label = "Variance",              is_int = FALSE, orig_scale = FALSE),
  list(opt = "range",              key = "range",          label = "Range",                 is_int = FALSE, orig_scale = TRUE)
)

# Per-variable (and optional per-level) circular descriptives step.
# Computes all 6 descriptives unconditionally so toggling display or plot options
# hits CAS in <1 ms without recomputing `circular` statistics.
.compute_circ_descriptives_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val, include_row_id = TRUE)
  if (isTRUE(sl$has_inf)) {
    return(list(error_code = "infinity", n_valid = sl$n_valid, n_missing = sl$n_missing))
  }
  if (sl$n_valid < 1L) {
    return(list(error_code = "observations", n_valid = sl$n_valid, n_missing = sl$n_missing))
  }

  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)

  stats_res <- jaspNg::jasp_with_sandbox_guards({
    mean_rad <- as.numeric(circular::mean.circular(circ))[1L]
    med_obj  <- circular::median.circular(circ)
    med_attr <- attr(med_obj, "medians")
    med_rad  <- if (!is.null(med_attr) && length(med_attr) > 0L && any(is.finite(med_attr))) {
      min(as.numeric(med_attr)[is.finite(med_attr)])
    } else {
      as.numeric(med_obj)[1L]
    }
    list(
      mean_rad       = mean_rad,
      mean_direction = .circ_convert_back_period(mean_rad, period_value),
      mean_length    = as.numeric(circular::rho.circular(circ))[1L],
      median         = .circ_convert_back_period(med_rad, period_value),
      std_dev        = as.numeric(circular::sd.circular(circ))[1L],
      variance       = as.numeric(circular::var.circular(circ))[1L],
      range          = .circ_convert_back_period(as.numeric(circular::range.circular(circ))[1L], period_value)
    )
  }, suppress_warnings = TRUE)

  c(
    list(error_code = NULL, n_valid = sl$n_valid, n_missing = sl$n_missing),
    stats_res,
    list(values = sl$values, rad = rad, row_ids = sl$row_ids)
  )
}

# Separate cached step for circular KDE ring so non-plot / non-histogram runs pay 0 KDE cost.
.compute_circ_kde_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  if (isTRUE(sl$has_inf) || sl$n_valid < 3L) return(NULL)
  .circ_compute_kde(.circ_normalize_angles(sl$values, period_value), n_grid = 180L)
}

#' Circular Descriptives analysis (`jaspCircularNg`).
#' @export
CircularStatisticsDescriptives <- jaspNg::jasp_analysis(
  "CircularStatisticsDescriptives",
  options    = CircularStatisticsDescriptivesOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  variables <- .circ_clean_vars(opts$variables)
  split_col <- .circ_clean_var(opts$split_variable)
  wants_split <- nzchar(split_col)

  base_fns <- list(
    jaspNg::jasp_footnote("note_period", "If not stated otherwise, all values are calculated on a normalized period of 2\u03c0."),
    jaspNg::jasp_footnote("note_citations", sprintf("References: %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR))
  )

  if (length(variables) == 0L) {
    report$table(
      "circularDescriptivesTable", "Circular Descriptives",
      columns = list(jaspNg::jasp_col("statistic", "", "string")), rows = list(), footnotes = base_fns
    )
    return(report)
  }

  per <- .circ_resolve_period(opts$period, opts$custom_period)
  if (!isTRUE(per$ok)) {
    return(.circ_emit_error(report, "invalid_period", per$message, title = "Invalid Period"))
  }
  period_value <- per$value
  period_mode  <- per$mode

  split_levels <- character(0)
  split_label <- ""
  if (wants_split) {
    split_label <- .circ_decode(data, split_col)
    split_levels <- .circ_split_levels(data, split_col)
    if (length(split_levels) < 1L) {
      return(.circ_emit_error(report, "factor_levels", sprintf("Factor %s contains fewer than 1 level.", split_label)))
    }
  }

  # Loop OUTSIDE `jasp_step()` for per-(variable, level) BLAKE3 CAS hits.
  computed <- list()
  sc_arg <- if (wants_split) split_col else NULL
  lvl_iter <- if (wants_split) as.list(split_levels) else list(NULL)
  for (var in variables) {
    jaspNg::jasp_check_cancelled()
    var_label <- .circ_decode(data, var)
    sub_view <- data$select(if (wants_split) c(var, split_col) else var)
    for (lvl in lvl_iter) {
      jaspNg::jasp_check_cancelled()
      res <- .compute_circ_descriptives_slice(sub_view, var, period_value, split_col = sc_arg, level_val = lvl)
      suffix <- if (is.null(lvl)) "." else sprintf(" in level %s.", lvl)
      if (identical(res$error_code, "infinity")) {
        return(.circ_emit_error(report, "infinity", sprintf("Variable %s contains infinity values%s", var_label, suffix)))
      }
      if (identical(res$error_code, "observations")) {
        return(.circ_emit_error(report, "observations", sprintf("Variable %s has fewer than 1 valid observation%s", var_label, suffix)))
      }
      computed[[length(computed) + 1L]] <- list(
        var = var, var_label = var_label, level = lvl, view = sub_view, res = res
      )
    }
  }

  # Transposed APA table (statistics as rows, variable/level as columns with overtitle when split).
  col_keys <- paste0("c_", seq_along(computed))
  table_cols <- c(
    list(jaspNg::jasp_col("statistic", "", "string")),
    lapply(seq_along(computed), function(i) {
      it <- computed[[i]]
      if (wants_split) {
        jaspNg::jasp_col(col_keys[i], it$level, "number", overtitle = it$var_label)
      } else {
        jaspNg::jasp_col(col_keys[i], it$var_label, "number")
      }
    })
  )

  stat_defs <- Filter(function(s) is.null(s$opt) || isTRUE(opts[[s$opt]]), .CIRC_DESCR_STATS)
  rows <- vector("list", length(stat_defs))
  table_fns <- base_fns

  for (r_idx in seq_along(stat_defs)) {
    sd <- stat_defs[[r_idx]]
    cell_fn <- if (isTRUE(sd$is_int)) jaspNg::jasp_cell_int else jaspNg::jasp_cell_num
    row_obj <- list(statistic = sd$label)
    for (ci in seq_along(computed)) {
      row_obj[[col_keys[ci]]] <- cell_fn(computed[[ci]]$res[[sd$key]])
    }
    rows[[r_idx]] <- row_obj
    if (!identical(period_mode, "pi2") && isTRUE(sd$orig_scale)) {
      table_fns[[length(table_fns) + 1L]] <- jaspNg::jasp_footnote(
        id = paste0("fn_orig_", sd$key), text = "Value is shown with respect to the original period.",
        target = "cell", row = r_idx - 1L, col = "statistic"
      )
    }
  }

  report$table("circularDescriptivesTable", "Circular Descriptives", columns = table_cols, rows = rows, footnotes = table_fns)

  # Optional distribution plots (theme-free native Vega-Lite v6 Cartesian projection).
  if (isTRUE(opts$distribution_plot)) {
    want_kde <- isTRUE(opts$distribution_plot_histogram)
    make_dist_plot <- function(item, var_label, kde) {
      .build_circular_distribution_plot(
        raw_values       = item$values,
        rad_values       = item$rad,
        row_ids          = item$row_ids,
        period_value     = period_value,
        period_mode      = period_mode,
        mean_rad         = item$mean_rad,
        mean_length      = item$mean_length,
        var_label        = var_label,
        stack_points     = isTRUE(opts$distribution_plot_point_stack),
        show_mean_vector = isTRUE(opts$distribution_plot_mean_vector),
        show_histogram   = want_kde,
        kde              = kde,
        size             = 320L
      )
    }

    .circ_add_section(report, "plots", "Circular Descriptives Plots", function(p_sec) {
      if (wants_split) {
        for (vi in seq_along(variables)) {
          var <- variables[vi]
          var_label <- .circ_decode(data, var)
          var_sec_id <- jaspNg::jasp_safe_slug_id("plots_var", var_label, vi)

          lvl_items <- list()
          for (it in computed) {
            if (identical(it$var, var)) {
              kd <- if (want_kde) .compute_circ_kde_slice(it$view, var, period_value, split_col = split_col, level_val = it$level) else NULL
              lvl_items[[it$level]] <- c(it$res, list(kde = kd))
            }
          }

          .circ_add_section(p_sec, var_sec_id, var_label, function(v_sec) {
            grp_spec <- .build_circular_grouped_plot(
              level_items      = lvl_items,
              group_order      = split_levels,
              period_value     = period_value,
              period_mode      = period_mode,
              var_label        = var_label,
              group_label      = split_label,
              stack_points     = isTRUE(opts$distribution_plot_point_stack),
              show_mean_vector = isTRUE(opts$distribution_plot_mean_vector),
              show_density     = want_kde,
              size             = 340L
            )
            v_sec$plot(
              id            = jaspNg::jasp_safe_slug_id("plots_grouped", var_label, vi),
              title         = sprintf("Combined (%s)", split_label),
              spec_or_chart = grp_spec,
              width         = 380L,
              height        = 340L
            )

            for (li in seq_along(split_levels)) {
              lvl <- split_levels[li]
              item <- lvl_items[[lvl]]
              v_sec$plot(
                id            = jaspNg::jasp_safe_slug_id("plots_dist", paste0(var_label, "_", li, "_", lvl), vi),
                title         = lvl,
                spec_or_chart = make_dist_plot(item, var_label, item$kde),
                width         = 320L,
                height        = 320L
              )
            }
          })
        }
      } else {
        for (vi in seq_along(computed)) {
          it <- computed[[vi]]
          kd <- if (want_kde) .compute_circ_kde_slice(it$view, it$var, period_value) else NULL
          p_sec$plot(
            id            = jaspNg::jasp_safe_slug_id("plots_dist", it$var_label, vi),
            title         = it$var_label,
            spec_or_chart = make_dist_plot(it$res, it$var_label, kd),
            width         = 320L,
            height        = 320L
          )
        }
      }
    })
  }

  report
}
