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

# Per-variable (and optional per-level) circular descriptives step.
# Computes all 6 descriptives unconditionally so toggling display or plot options
# hits CAS in <1 ms without recomputing `circular` statistics.
.compute_circ_descriptives_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  if (isTRUE(sl$has_inf)) {
    return(list(error_code = "infinity", n_valid = sl$n_valid, n_missing = sl$n_missing))
  }
  if (sl$n_valid < 1L) {
    return(list(error_code = "observations", n_valid = sl$n_valid, n_missing = sl$n_missing))
  }

  rad <- .circ_normalize_angles(sl$values, period_value)
  circ <- .circ_as_circular(rad)

  stats_res <- .circ_with_null_device({
    mean_rad <- suppressWarnings(as.numeric(circular::mean.circular(circ))[1L])
    mean_len <- suppressWarnings(as.numeric(circular::rho.circular(circ))[1L])
    med_obj  <- suppressWarnings(circular::median.circular(circ))
    med_attr <- attr(med_obj, "medians")
    med_rad  <- if (!is.null(med_attr) && length(med_attr) > 0L && any(is.finite(med_attr))) {
      min(as.numeric(med_attr)[is.finite(med_attr)])
    } else {
      as.numeric(med_obj)[1L]
    }
    std_dev  <- suppressWarnings(as.numeric(circular::sd.circular(circ))[1L])
    var_val  <- suppressWarnings(as.numeric(circular::var.circular(circ))[1L])
    rng_rad  <- suppressWarnings(as.numeric(circular::range.circular(circ))[1L])
    list(
      mean_rad       = mean_rad,
      mean_direction = .circ_convert_back_period(mean_rad, period_value),
      mean_length    = mean_len,
      median         = .circ_convert_back_period(med_rad, period_value),
      std_dev        = std_dev,
      variance       = var_val,
      range          = .circ_convert_back_period(rng_rad, period_value)
    )
  })

  list(
    error_code     = NULL,
    n_valid        = sl$n_valid,
    n_missing      = sl$n_missing,
    mean_rad       = stats_res$mean_rad,
    mean_direction = stats_res$mean_direction,
    mean_length    = stats_res$mean_length,
    median         = stats_res$median,
    std_dev        = stats_res$std_dev,
    variance       = stats_res$variance,
    range          = stats_res$range,
    values         = sl$values,
    rad            = rad,
    row_ids        = sl$row_ids
  )
}

# Separate cached step for circular KDE ring so non-plot / non-histogram runs pay 0 KDE cost.
.compute_circ_kde_slice <- jaspNg::jasp_step(cache = "auto") %jasp% function(
  view, var_col, period_value, split_col = NULL, level_val = NULL
) {
  sl <- .circ_extract_slice(view, var_col, split_col = split_col, level_val = level_val)
  if (isTRUE(sl$has_inf) || sl$n_valid < 3L) return(NULL)
  rad <- .circ_normalize_angles(sl$values, period_value)
  .circ_compute_kde(rad, n_grid = 180L)
}

.circ_descr_stat_defs <- function(opts) {
  defs <- list(
    list(key = "n_valid",   label = "Valid",   is_int = TRUE,  orig_scale = FALSE),
    list(key = "n_missing", label = "Missing", is_int = TRUE,  orig_scale = FALSE)
  )
  if (isTRUE(opts$mean_direction)) {
    defs[[length(defs) + 1L]] <- list(key = "mean_direction", label = "Mean Direction", is_int = FALSE, orig_scale = TRUE)
  }
  if (isTRUE(opts$mean_length)) {
    defs[[length(defs) + 1L]] <- list(key = "mean_length", label = "Mean Resultant Length", is_int = FALSE, orig_scale = FALSE)
  }
  if (isTRUE(opts$median)) {
    defs[[length(defs) + 1L]] <- list(key = "median", label = "Median", is_int = FALSE, orig_scale = TRUE)
  }
  if (isTRUE(opts$standard_deviation)) {
    defs[[length(defs) + 1L]] <- list(key = "std_dev", label = "Standard Deviation", is_int = FALSE, orig_scale = FALSE)
  }
  if (isTRUE(opts$variance)) {
    defs[[length(defs) + 1L]] <- list(key = "variance", label = "Variance", is_int = FALSE, orig_scale = FALSE)
  }
  if (isTRUE(opts$range)) {
    defs[[length(defs) + 1L]] <- list(key = "range", label = "Range", is_int = FALSE, orig_scale = TRUE)
  }
  defs
}

#' Circular Descriptives analysis (`jaspCircularNg`).
#' @export
CircularStatisticsDescriptives <- jaspNg::jasp_analysis(
  "CircularStatisticsDescriptives",
  options    = CircularStatisticsDescriptivesOptions,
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

  base_fns <- list(
    jaspNg::jasp_footnote(
      "note_period",
      "If not stated otherwise, all values are calculated on a normalized period of 2\u03c0."
    ),
    jaspNg::jasp_footnote(
      "note_citations",
      sprintf("References: %s %s", .CIRC_CITATION_MODULE, .CIRC_CITATION_CIRCULAR)
    )
  )

  if (length(variables) == 0L) {
    empty_cols <- list(jaspNg::jasp_col("statistic", "", "string"))
    report$table(
      "circularDescriptivesTable",
      "Circular Descriptives",
      columns   = empty_cols,
      rows      = list(),
      footnotes = base_fns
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
    split_df <- data$select(split_col)$to_data_frame()
    split_levels <- jaspNg::jasp_factor_levels(split_df[[split_col]])
    if (length(split_levels) < 1L) {
      return(.circ_emit_error(
        report,
        "factor_levels",
        sprintf("Factor %s contains fewer than 1 level.", split_label)
      ))
    }
  }

  # Loop OUTSIDE `jasp_step()` for per-(variable, level) BLAKE3 CAS hits.
  computed <- list()
  for (var in variables) {
    jaspNg::jasp_check_cancelled()
    var_label <- .circ_decode(data, var)
    if (wants_split) {
      sub_view <- data$select(c(var, split_col))
      for (lvl in split_levels) {
        jaspNg::jasp_check_cancelled()
        res <- .compute_circ_descriptives_slice(
          sub_view, var, period_value, split_col = split_col, level_val = lvl
        )
        if (identical(res$error_code, "infinity")) {
          return(.circ_emit_error(
            report, "infinity",
            sprintf("Variable %s contains infinity values in level %s.", var_label, lvl)
          ))
        }
        if (identical(res$error_code, "observations")) {
          return(.circ_emit_error(
            report, "observations",
            sprintf("Variable %s has fewer than 1 valid observation in level %s.", var_label, lvl)
          ))
        }
        computed[[length(computed) + 1L]] <- list(
          var       = var,
          var_label = var_label,
          level     = lvl,
          view      = sub_view,
          res       = res
        )
      }
    } else {
      sub_view <- data$select(var)
      res <- .compute_circ_descriptives_slice(sub_view, var, period_value)
      if (identical(res$error_code, "infinity")) {
        return(.circ_emit_error(
          report, "infinity",
          sprintf("Variable %s contains infinity values.", var_label)
        ))
      }
      if (identical(res$error_code, "observations")) {
        return(.circ_emit_error(
          report, "observations",
          sprintf("Variable %s has fewer than 1 valid observation.", var_label)
        ))
      }
      computed[[length(computed) + 1L]] <- list(
        var       = var,
        var_label = var_label,
        level     = NULL,
        view      = sub_view,
        res       = res
      )
    }
  }

  # Transposed APA table (statistics as rows, variable/level as columns with overtitle when split).
  table_cols <- list(jaspNg::jasp_col("statistic", "", "string"))
  col_keys <- character(length(computed))
  for (i in seq_along(computed)) {
    it <- computed[[i]]
    ckey <- paste0("c_", i)
    col_keys[i] <- ckey
    if (wants_split) {
      table_cols[[length(table_cols) + 1L]] <- jaspNg::jasp_col(
        ckey, it$level, "number", overtitle = it$var_label
      )
    } else {
      table_cols[[length(table_cols) + 1L]] <- jaspNg::jasp_col(
        ckey, it$var_label, "number"
      )
    }
  }

  stat_defs <- .circ_descr_stat_defs(opts)
  rows <- vector("list", length(stat_defs))
  table_fns <- base_fns

  for (r_idx in seq_along(stat_defs)) {
    sd <- stat_defs[[r_idx]]
    row_obj <- list(statistic = sd$label)
    for (ci in seq_along(computed)) {
      row_obj[[col_keys[ci]]] <- .circ_cell(computed[[ci]]$res[[sd$key]], is_int = sd$is_int)
    }
    rows[[r_idx]] <- row_obj
    if (!identical(period_mode, "pi2") && isTRUE(sd$orig_scale)) {
      table_fns[[length(table_fns) + 1L]] <- jaspNg::jasp_footnote(
        id     = paste0("fn_orig_", sd$key),
        text   = "Value is shown with respect to the original period.",
        target = "cell",
        row    = r_idx - 1L,
        col    = "statistic"
      )
    }
  }

  report$table(
    "circularDescriptivesTable",
    "Circular Descriptives",
    columns   = table_cols,
    rows      = rows,
    footnotes = table_fns
  )

  # Optional distribution plots (theme-free native Vega-Lite v6 Cartesian projection).
  if (isTRUE(opts$distribution_plot)) {
    want_kde <- isTRUE(opts$distribution_plot_histogram)
    .circ_add_section(report, "plots", "Circular Descriptives Plots", function(p_sec) {
      if (wants_split) {
        for (vi in seq_along(variables)) {
          var <- variables[vi]
          var_label <- .circ_decode(data, var)
          var_sec_id <- jaspNg::jasp_safe_slug_id("plots_var", var_label, vi)

          # Collect per-level items for this variable in preserved `split_levels` order.
          lvl_items <- list()
          for (it in computed) {
            if (identical(it$var, var)) {
              kd <- if (want_kde) {
                .compute_circ_kde_slice(it$view, var, period_value, split_col = split_col, level_val = it$level)
              } else {
                NULL
              }
              lvl_items[[it$level]] <- c(it$res, list(kde = kd))
            }
          }

          .circ_add_section(p_sec, var_sec_id, var_label, function(v_sec) {
            # Combined grouped circular overlay with shared color legend (`legends.length >= 1`).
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

            # Individual per-level distribution plots (matching Classic JASP).
            for (li in seq_along(split_levels)) {
              lvl <- split_levels[li]
              item <- lvl_items[[lvl]]
              spec <- .build_circular_distribution_plot(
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
                show_histogram   = isTRUE(opts$distribution_plot_histogram),
                kde              = item$kde,
                size             = 320L
              )
              v_sec$plot(
                id            = jaspNg::jasp_safe_slug_id("plots_dist", paste0(var_label, "_", li, "_", lvl), vi),
                title         = lvl,
                spec_or_chart = spec,
                width         = 320L,
                height        = 320L
              )
            }
          })
        }
      } else {
        for (vi in seq_along(computed)) {
          it <- computed[[vi]]
          kd <- if (want_kde) {
            .compute_circ_kde_slice(it$view, it$var, period_value)
          } else {
            NULL
          }
          spec <- .build_circular_distribution_plot(
            raw_values       = it$res$values,
            rad_values       = it$res$rad,
            row_ids          = it$res$row_ids,
            period_value     = period_value,
            period_mode      = period_mode,
            mean_rad         = it$res$mean_rad,
            mean_length      = it$res$mean_length,
            var_label        = it$var_label,
            stack_points     = isTRUE(opts$distribution_plot_point_stack),
            show_mean_vector = isTRUE(opts$distribution_plot_mean_vector),
            show_histogram   = isTRUE(opts$distribution_plot_histogram),
            kde              = kd,
            size             = 320L
          )
          p_sec$plot(
            id            = jaspNg::jasp_safe_slug_id("plots_dist", it$var_label, vi),
            title         = it$var_label,
            spec_or_chart = spec,
            width         = 320L,
            height        = 320L
          )
        }
      }
    })
  }

  report
}
