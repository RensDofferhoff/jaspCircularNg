# Shared helpers for `jaspCircularNg`:
# period resolution, angle normalization, CRAN `circular` safe guards,
# D11-safe data extraction via `jaspNg` CRAN bridge, and report helpers.

.CIRC_CONCENTRATION_TOL <- 1e-3

`%||%` <- function(a, b) if (is.null(a)) b else a

.CIRC_CITATION_MODULE   <- "Aaron Bahde and Philipp Berens (2019). University of Tuebingen."
.CIRC_CITATION_CIRCULAR <- "Ulric Lund and Claudio Agostinelli (2017). Circular (Version 0.4-93): Circular Statistics [R Package]."
.CIRC_CITATION_RAO      <- "Gerald Russell and Daniel Levitin (2007). An Extended Table of Probability Values for Raos Spacing Test."
.CIRC_CITATION_LOCKHART <- "R. A. Lockhart and M. A. Stephens (1985). Tests of Fit for the Von Mises Distribution."
.CIRC_CITATION_HARRISON <- "D. Harrison, G.K Kanji and R. J. Gadsden (2016). Analysis of Variance for Circular Data."

# Execute an expression with a null graphics device so CRAN `circular` or
# `graphics::hist` helpers can never leak an `Rplots.pdf` file.
.circ_with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

# Resolve QML `(period, customPeriod)` into a positive finite numeric period.
.circ_resolve_period <- function(period, custom_period) {
  p <- as.character(period)[1L]
  if (is.na(p) || !nzchar(p)) p <- "pi2"
  if (identical(p, "pi"))  return(list(ok = TRUE, value = pi, mode = "pi"))
  if (identical(p, "pi2")) return(list(ok = TRUE, value = 2 * pi, mode = "pi2"))
  val <- suppressWarnings(as.numeric(custom_period)[1L])
  if (is.na(val) || !is.finite(val) || val <= 0) {
    return(list(
      ok      = FALSE,
      value   = NA_real_,
      mode    = "custom",
      message = sprintf("Period must be a finite positive number, got %s.", as.character(custom_period)[1L])
    ))
  }
  list(ok = TRUE, value = val, mode = "custom")
}

# Normalize raw values on `[0, period)` to radians on `[0, 2*pi)`.
.circ_normalize_angles <- function(x, period) {
  vals <- as.numeric(x)
  frac <- if (!isTRUE(period == 1)) {
    (vals %% period) / period
  } else {
    vals %% 1
  }
  (frac * 2 * pi) %% (2 * pi)
}

# Build a canonical `circular` object on `[0, 2*pi)` radians (counter-clockwise, zero = 0).
.circ_as_circular <- function(rad) {
  circular::circular(
    as.numeric(rad),
    type     = "angles",
    units    = "radians",
    template = "none",
    modulo   = "2pi",
    zero     = 0,
    rotation = "counter"
  )
}

# Convert a radian measure on `[0, 2*pi)` back to the original period scale.
.circ_convert_back_period <- function(val, period) {
  v <- as.numeric(val)[1L]
  if (is.na(v) || !is.finite(v)) return(v)
  (v / (2 * pi)) * period
}

# Ensure a circular angle is mapped to positive `[0, 2*pi)`.
.circ_convert_back_2pi <- function(circular_obj) {
  v <- as.numeric(circular_obj)[1L]
  if (is.na(v) || !is.finite(v)) return(v)
  (v + 2 * pi) %% (2 * pi)
}

# Decode a column storage token (including D11 `_end` tokens) to user display label.
.circ_decode <- function(data, col) {
  if (is.null(col) || !nzchar(col)) return("")
  data$display_name(col)
}

# Format a scalar numeric cleanly without trailing zeros (e.g. `180` -> `"180"`).
.circ_format_scalar <- function(x) {
  v <- as.numeric(x)[1L]
  if (is.na(v)) return("NA")
  if (!is.finite(v)) return(if (v > 0) "Inf" else "-Inf")
  format(v, trim = TRUE, scientific = FALSE, digits = 6L)
}

# Check whether a numeric vector has zero variance (< 2 distinct values).
.circ_is_zero_variance <- function(x) {
  if (length(x) < 2L) return(TRUE)
  all(x == x[1L])
}

# Extract a single variable (optionally filtered to one split level) using the
# `jaspNg` CRAN bridge so raw D11 tokens are isolated and factor order is preserved.
.circ_extract_slice <- function(view, var_col, split_col = NULL, level_val = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  has_split <- !is.null(split_col) && nzchar(split_col) && !is.null(level_val)
  cols <- if (has_split) c(var_col, split_col) else var_col

  amap <- jaspNg::jasp_alias_map(cols, prefix = "c")
  df_safe <- jaspNg::jasp_rename_to_safe(df, amap)
  var_safe <- unname(amap$to_safe[[var_col]])

  rids <- if ("__row_id" %in% names(df_safe)) {
    as.integer(df_safe[["__row_id"]])
  } else {
    seq_len(nrow(df_safe))
  }

  raw_vals <- jaspNg::jasp_to_numeric(df_safe[[var_safe]])

  if (has_split) {
    split_safe <- unname(amap$to_safe[[split_col]])
    lvls <- jaspNg::jasp_factor_levels(df_safe[[split_safe]])
    fac <- jaspNg::jasp_to_factor(df_safe[[split_safe]], levels = lvls)
    fac_chr <- as.character(fac)
    keep_lvl <- !is.na(fac_chr) & fac_chr == as.character(level_val)[1L]
    raw_vals <- raw_vals[keep_lvl]
    rids <- rids[keep_lvl]
  }

  is_miss <- is.na(raw_vals)
  has_inf <- any(is.infinite(raw_vals))
  valid_mask <- !is_miss

  list(
    values    = as.numeric(raw_vals[valid_mask]),
    row_ids   = as.integer(rids[valid_mask]),
    n_valid   = as.integer(sum(valid_mask)),
    n_missing = as.integer(sum(is_miss)),
    has_inf   = isTRUE(has_inf)
  )
}

# Classic concentration guard (mean resultant length too close to 1).
.circ_concentration_error_msg <- function(rho, var_label, level_label = NULL, fac_label = NULL) {
  if (!is.finite(rho) || abs(rho - 1) < .CIRC_CONCENTRATION_TOL) {
    if (!is.null(fac_label) && nzchar(fac_label)) {
      return(sprintf(
        "The data of the dependent variable %s grouped on factor %s exceeds the tolerance for the concentration. The data shows almost zero variance. Did you maybe specify the wrong period?",
        var_label, fac_label
      ))
    }
    if (!is.null(level_label) && nzchar(level_label)) {
      return(sprintf(
        "The data of the variable %s on level %s exceeds the tolerance for the concentration. The data shows almost zero variance. Did you maybe specify the wrong period?",
        var_label, level_label
      ))
    }
    return(sprintf(
      "The data of the variable %s exceeds the tolerance for the concentration. The data shows almost zero variance. Did you maybe specify the wrong period?",
      var_label
    ))
  }
  NULL
}

# Compute circular kernel density estimate via `circular::density.circular`
# safely inside a null graphics device.
.circ_compute_kde <- function(rad, n_grid = 180L) {
  rad <- as.numeric(rad)
  rad <- rad[is.finite(rad)]
  if (length(rad) < 3L || .circ_is_zero_variance(rad)) {
    return(NULL)
  }
  .circ_with_null_device({
    circ <- .circ_as_circular(rad)
    bw <- tryCatch(
      suppressWarnings(as.numeric(circular::bw.nrd.circular(circ))[1L]),
      error = function(e) NA_real_
    )
    if (!is.finite(bw) || bw <= 0) {
      bw <- 5.0
    }
    bw <- min(max(bw, 1.5), 100.0)
    z_grid <- .circ_as_circular(seq(0, 2 * pi, length.out = as.integer(n_grid)))
    dens <- tryCatch(
      suppressWarnings(circular::density.circular(
        circ,
        z      = z_grid,
        bw     = bw,
        kernel = "vonmises"
      )),
      error = function(e) NULL
    )
    if (is.null(dens)) return(NULL)
    y <- as.numeric(dens$y)
    if (length(y) != as.integer(n_grid) || !all(is.finite(y)) || max(y) <= 0) {
      return(NULL)
    }
    list(
      theta   = seq(0, 2 * pi, length.out = as.integer(n_grid)),
      density = y,
      bw      = bw
    )
  })
}

# Record a structured diagnostic + user-visible error callout on `report`.
.circ_emit_error <- function(report, code, message, title = "Error") {
  report$diagnose("error", code, message)
  report$callout(
    id      = jaspNg::jasp_safe_slug_id("error", code),
    content = message,
    level   = "error",
    title   = title
  )
  report
}

# Add a nested section built with a child `jasp_report()` sharing `output_dir`.
.circ_add_section <- function(report, id, title, builder_fn, collapsed_by_default = FALSE) {
  sub <- jaspNg::jasp_report(output_dir = report$.default_output_dir)
  builder_fn(sub)
  if (length(sub$.nodes) > 0L) {
    report$section(
      id                   = jaspNg::jasp_slug_id(id),
      title                = title,
      children             = sub$.nodes,
      collapsed_by_default = isTRUE(collapsed_by_default)
    )
  }
  invisible(NULL)
}

# Normalize cell value for `report$table()` (keeps NULL as blank, NaN/Inf safe).
.circ_cell <- function(val, is_int = FALSE) {
  if (is.null(val) || length(val) == 0L) return(NULL)
  v <- val[1L]
  if (is.na(v) && !is.nan(v)) return(NULL)
  if (isTRUE(is_int)) {
    if (!is.finite(v)) return(as.numeric(v))
    return(as.integer(round(v)))
  }
  as.numeric(v)
}
