# Native theme-free Vega-Lite v6 Cartesian circular plots via `jaspGraphsNg`.
# Pure Cartesian projection (lazy `data.frame`s for automatic >3,000-row Arrow
# sidecars, `_row_id` point brushing, `vl_text()` compass labels, `clip = TRUE`
# everywhere, shared color legend via `jg_discrete_color_scale()` on grouped plots).

.CIRC_RING_POINTS <- 121L
.CIRC_STACK_BINS  <- 99L
.CIRC_HIST_BINS   <- 20L
.CIRC_STACK_STEP  <- 0.075

# Polar `(theta, r)` -> Cartesian `(x, y)` with 0 at 12 o'clock clockwise.
.circ_polar_to_xy <- function(theta, r) {
  list(x = r * sin(theta), y = r * cos(theta))
}

# Format cardinal compass labels (`0°`/`90°`/`180°`/`270°`, radians, or custom period).
.circ_compass_labels <- function(period_value, period_mode = "pi2") {
  if (identical(period_mode, "pi2")) return(c("0", "\u03c0/2", "\u03c0", "3\u03c0/2"))
  if (identical(period_mode, "pi"))  return(c("0", "\u03c0/4", "\u03c0/2", "3\u03c0/4"))
  if (abs(period_value - 360) < 1e-9) return(c("0\u00b0", "90\u00b0", "180\u00b0", "270\u00b0"))
  fmt_tick <- function(v) {
    if (abs(v) < 1e-12) return("0")
    r <- round(v, 2L)
    if (abs(r - round(r)) < 1e-9) return(as.character(as.integer(round(r))))
    format(r, trim = TRUE, scientific = FALSE)
  }
  vapply(c(0, 0.25, 0.5, 0.75) * period_value, fmt_tick, character(1L))
}

# Stack points radially across 99 angular bins (matching Classic `circdescriptives.R`).
.circ_stack_coords <- function(rad, base_r = 1.0, step = .CIRC_STACK_STEP) {
  n <- length(rad)
  if (n == 0L) return(list(theta = numeric(0), r = numeric(0)))
  edges <- seq(0, 2 * pi, length.out = .CIRC_STACK_BINS + 1L)
  mids <- 0.5 * (edges[-length(edges)] + edges[-1L])
  bin_idx <- pmin(pmax(findInterval(rad, edges, all.inside = TRUE), 1L), .CIRC_STACK_BINS)
  radii <- rep(base_r, n)
  counts <- integer(.CIRC_STACK_BINS)
  for (i in seq_len(n)) {
    b <- bin_idx[i]
    radii[i] <- base_r + counts[b] * step
    counts[b] <- counts[b] + 1L
  }
  list(theta = mids[bin_idx], r = radii)
}

# Build Cartesian encodings, unit-circle reference ring (`r = 0.95`), and 4 cardinal ticks.
.circ_canvas <- function(max_r) {
  label_r <- max_r + 0.16
  lim <- label_r + 0.18
  sc <- jaspGraphsNg::vl_scale(domain = c(-lim, lim), nice = FALSE)
  x_enc <- jaspGraphsNg::vl_q("x", scale = sc, axis = NULL)
  y_enc <- jaspGraphsNg::vl_q("y", scale = sc, axis = NULL)

  ring_xy <- .circ_polar_to_xy(seq(0, 2 * pi, length.out = .CIRC_RING_POINTS), rep(0.95, .CIRC_RING_POINTS))
  ring_df <- data.frame(x = ring_xy$x, y = ring_xy$y, pt = seq_len(.CIRC_RING_POINTS), stringsAsFactors = FALSE)
  ring_layer <- jaspGraphsNg::vl_chart(ring_df) |>
    jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = 1.0, opacity = 0.7) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("pt"))

  angles <- c(0, 0.5 * pi, pi, 1.5 * pi)
  sa <- sin(angles)
  ca <- cos(angles)
  ticks_df <- data.frame(
    x  = c(rep(0, 4L), 0.91 * sa),
    y  = c(rep(0, 4L), 0.91 * ca),
    x2 = c(0.10 * sa, 0.95 * sa),
    y2 = c(0.10 * ca, 0.95 * ca),
    stringsAsFactors = FALSE
  )
  ticks_layer <- jaspGraphsNg::vl_chart(ticks_df) |>
    jaspGraphsNg::vl_mark_rule(clip = TRUE, strokeWidth = 1.0, opacity = 0.7) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = y_enc,
      x2 = jaspGraphsNg::vl_field("x2"),
      y2 = jaspGraphsNg::vl_field("y2")
    )

  list(x = x_enc, y = y_enc, label_r = label_r, base_layers = list(ring_layer, ticks_layer))
}

# Build compass text label layer (using `vl_text()`) and assemble VL6 spec.
.circ_finish_plot <- function(layers, canvas, period_value, period_mode, size, grouped = FALSE) {
  lr <- canvas$label_r
  labels_df <- data.frame(
    x     = c(0, lr, 0, -lr),
    y     = c(lr, 0, -lr, 0),
    label = .circ_compass_labels(period_value, period_mode),
    stringsAsFactors = FALSE
  )
  compass_layer <- jaspGraphsNg::vl_chart(labels_df) |>
    jaspGraphsNg::vl_mark_text(
      clip       = TRUE,
      fontSize   = 12,
      fontWeight = "bold",
      align      = "center",
      baseline   = "middle"
    ) |>
    jaspGraphsNg::vl_encode(x = canvas$x, y = canvas$y, text = jaspGraphsNg::vl_text("label"))

  spec <- jaspGraphsNg::vl_layer(c(canvas$base_layers, layers, list(compass_layer)))
  if (isTRUE(grouped)) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec |>
    jaspGraphsNg::vl_properties(
      width  = as.integer(size),
      height = as.integer(size),
      view   = list(strokeWidth = 0)
    )
}

# 20-bin circular rose histogram layer (`sqrt(cnt / max_cnt) * 0.90`, pure base R binning).
.circ_hist_layer <- function(rad, x_enc, y_enc) {
  if (length(rad) == 0L) return(NULL)
  edges <- seq(0, 2 * pi, length.out = .CIRC_HIST_BINS + 1L)
  counts <- tabulate(
    findInterval(rad, edges, rightmost.closed = TRUE, left.open = TRUE),
    nbins = .CIRC_HIST_BINS
  )
  max_cnt <- max(counts)
  if (max_cnt <= 0L) return(NULL)

  arc_steps <- 8L
  nonzero <- which(counts > 0L)
  hist_df <- do.call(rbind, lapply(nonzero, function(b) {
    h <- sqrt(counts[b] / max_cnt) * 0.90
    arc_xy <- .circ_polar_to_xy(seq(edges[b], edges[b + 1L], length.out = arc_steps), rep(h, arc_steps))
    data.frame(
      x   = c(0, arc_xy$x, 0),
      y   = c(0, arc_xy$y, 0),
      bin = paste0("b", b),
      pt  = seq.int(0L, arc_steps + 1L),
      stringsAsFactors = FALSE
    )
  }))

  jaspGraphsNg::vl_chart(hist_df) |>
    jaspGraphsNg::vl_mark_line(
      clip        = TRUE,
      filled      = TRUE,
      fillOpacity = 0.14,
      strokeDash  = c(4, 3),
      strokeWidth = 1.0
    ) |>
    jaspGraphsNg::vl_encode(
      x      = x_enc,
      y      = y_enc,
      detail = jaspGraphsNg::vl_n("bin"),
      order  = jaspGraphsNg::vl_q("pt")
    )
}

# Circular KDE ring layer (single or multi-group).
.circ_kde_layer <- function(kde_df, x_enc, y_enc, col_enc = NULL, stroke_width = 1.6) {
  if (is.null(kde_df) || nrow(kde_df) == 0L) return(NULL)
  jaspGraphsNg::vl_chart(kde_df) |>
    jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = stroke_width, opacity = 0.85) |>
    jaspGraphsNg::vl_encode(
      x      = x_enc,
      y      = y_enc,
      color  = col_enc,
      detail = if (!is.null(col_enc)) jaspGraphsNg::vl_n("group") else NULL,
      order  = jaspGraphsNg::vl_q("pt")
    )
}

# Selectable observation dots layer with `_row_id` brushing (single or multi-group).
.circ_points_layer <- function(pts_df, x_enc, y_enc, var_label, col_enc = NULL, group_label = NULL) {
  if (is.null(pts_df) || nrow(pts_df) == 0L) return(NULL)
  is_grp <- !is.null(col_enc)
  tips <- list(
    jaspGraphsNg::vl_tooltip("value:Q", title = var_label, format = ".3f"),
    jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row", format = "d")
  )
  if (is_grp) tips <- c(list(jaspGraphsNg::vl_tooltip("group:N", title = group_label)), tips)

  jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = x_enc,
      y       = y_enc,
      color   = col_enc,
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.90, 0.25),
      size    = jaspGraphsNg::vl_cond("jasp_select", if (is_grp) 46 else 48, if (is_grp) 28 else 30),
      tooltip = tips
    ) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
}

# Build mean resultant vector shaft & closed arrowhead coordinate frames.
.circ_arrow_frames <- function(mean_rad, mean_length, group = NULL) {
  if (!is.finite(mean_rad) || !is.finite(mean_length) || mean_length <= 1e-6) return(NULL)
  tip_r <- min(mean_length, 1.0) * 0.95
  head_len <- min(max(0.08, mean_length * 0.14), tip_r * 0.45)
  head_w <- head_len * 0.48
  ux <- sin(mean_rad)
  uy <- cos(mean_rad)
  nx <- cos(mean_rad)
  ny <- -sin(mean_rad)
  shaft_end_r <- max(0, tip_r - 0.75 * head_len)
  base_x <- (tip_r - head_len) * ux
  base_y <- (tip_r - head_len) * uy

  shaft_df <- data.frame(x = c(0, shaft_end_r * ux), y = c(0, shaft_end_r * uy), pt = c(0L, 1L), stringsAsFactors = FALSE)
  head_df <- data.frame(
    x  = c(tip_r * ux, base_x + head_w * nx, base_x - head_w * nx, tip_r * ux),
    y  = c(tip_r * uy, base_y + head_w * ny, base_y - head_w * ny, tip_r * uy),
    pt = c(0L, 1L, 2L, 3L),
    stringsAsFactors = FALSE
  )
  if (!is.null(group)) {
    shaft_df$group <- as.character(group)[1L]
    head_df$group  <- as.character(group)[1L]
  }
  list(shaft = shaft_df, head = head_df)
}

# Mean resultant vector shaft + arrowhead layers (single or multi-group).
.circ_arrow_layers <- function(shaft_df, head_df, x_enc, y_enc, col_enc = NULL, stroke_width = 2.5) {
  if (is.null(shaft_df) || nrow(shaft_df) == 0L) return(list())
  det_enc <- if (!is.null(col_enc)) jaspGraphsNg::vl_n("group") else NULL
  list(
    jaspGraphsNg::vl_chart(shaft_df) |>
      jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = stroke_width) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, detail = det_enc, order = jaspGraphsNg::vl_q("pt")),
    jaspGraphsNg::vl_chart(head_df) |>
      jaspGraphsNg::vl_mark_line(clip = TRUE, filled = TRUE, fillOpacity = 1.0, strokeWidth = 0.5) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, detail = det_enc, order = jaspGraphsNg::vl_q("pt"))
  )
}

# Project (and optionally stack) finite observations into a Cartesian point frame.
.circ_points_frame <- function(raw_values, rad_values, row_ids, base_r = 1.0,
                               stack_points = FALSE, stack_step = .CIRC_STACK_STEP, group = NULL) {
  ok <- is.finite(raw_values) & is.finite(rad_values)
  orig <- as.numeric(raw_values[ok])
  rad  <- as.numeric(rad_values[ok])
  if (length(rad) == 0L) return(list(df = NULL, rad = numeric(0), max_r = base_r))
  rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else seq_along(rad)

  if (isTRUE(stack_points)) {
    sc <- .circ_stack_coords(rad, base_r = base_r, step = stack_step)
    plot_rad <- sc$theta
    radii <- sc$r
  } else {
    plot_rad <- rad
    radii <- rep(base_r, length(rad))
  }
  pxy <- .circ_polar_to_xy(plot_rad, radii)
  df <- data.frame(
    x = pxy$x, y = pxy$y, value = orig, `_row_id` = rids,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if (!is.null(group)) df$group <- rep(as.character(group)[1L], length(orig))
  list(df = df, rad = rad, max_r = max(radii))
}

# Single-series circular distribution plot.
.build_circular_distribution_plot <- function(raw_values,
                                              rad_values,
                                              row_ids,
                                              period_value,
                                              period_mode = "pi2",
                                              mean_rad = NA_real_,
                                              mean_length = NA_real_,
                                              var_label = "Angle",
                                              stack_points = FALSE,
                                              show_mean_vector = FALSE,
                                              show_histogram = FALSE,
                                              kde = NULL,
                                              size = 320L) {
  pf <- .circ_points_frame(raw_values, rad_values, row_ids, base_r = 1.0, stack_points = stack_points)
  canvas <- .circ_canvas(pf$max_r)
  hist_layer <- if (isTRUE(show_histogram)) .circ_hist_layer(pf$rad, canvas$x, canvas$y) else NULL

  kde_layer <- NULL
  if (isTRUE(show_histogram) && !is.null(kde) && length(kde$theta) >= 3L && max(kde$density) > 0) {
    kde_xy <- .circ_polar_to_xy(kde$theta, (kde$density / max(kde$density)) * 0.90)
    kde_df <- data.frame(x = kde_xy$x, y = kde_xy$y, pt = seq_along(kde$theta), stringsAsFactors = FALSE)
    kde_layer <- .circ_kde_layer(kde_df, canvas$x, canvas$y, stroke_width = 1.6)
  }

  pts_layer <- .circ_points_layer(pf$df, canvas$x, canvas$y, var_label)

  arrow_layers <- list()
  if (isTRUE(show_mean_vector)) {
    arr <- .circ_arrow_frames(mean_rad, mean_length)
    if (!is.null(arr)) {
      arrow_layers <- .circ_arrow_layers(arr$shaft, arr$head, canvas$x, canvas$y, stroke_width = 2.5)
    }
  }

  .circ_finish_plot(
    c(list(hist_layer, kde_layer, pts_layer), arrow_layers),
    canvas, period_value, period_mode, size = size, grouped = FALSE
  )
}

# Multi-series grouped circular plot when splitting by a factor:
# preserves non-alphabetical `group_order`, renders shared color legend via
# `jg_discrete_color_scale()`, supports `_row_id` selection, mean vectors, and KDE rings.
.build_circular_grouped_plot <- function(level_items,
                                         group_order,
                                         period_value,
                                         period_mode = "pi2",
                                         var_label = "Angle",
                                         group_label = "Group",
                                         stack_points = FALSE,
                                         show_mean_vector = FALSE,
                                         show_density = FALSE,
                                         size = 340L) {
  col_enc <- jaspGraphsNg::vl_n(
    "group",
    title  = group_label,
    sort   = as.list(group_order),
    scale  = jaspGraphsNg::jg_discrete_color_scale(group_order),
    legend = jaspGraphsNg::vl_legend(title = group_label)
  )

  pts_chunks <- list()
  max_r <- 1.0
  for (gi in seq_along(group_order)) {
    lvl <- group_order[gi]
    item <- level_items[[lvl]]
    if (is.null(item)) next
    pf <- .circ_points_frame(
      item$values, item$rad, item$row_ids,
      base_r = 1.0 + (gi - 1L) * 0.06,
      stack_points = stack_points,
      stack_step = .CIRC_STACK_STEP * 0.85,
      group = lvl
    )
    if (is.null(pf$df)) next
    max_r <- max(max_r, pf$max_r)
    pts_chunks[[length(pts_chunks) + 1L]] <- pf$df
  }

  canvas <- .circ_canvas(max_r)

  kde_layer <- NULL
  if (isTRUE(show_density)) {
    max_dens <- max(c(0, vapply(group_order, function(lvl) {
      kd <- level_items[[lvl]]$kde
      if (!is.null(kd) && length(kd$density) > 0L) max(kd$density) else 0
    }, numeric(1L))))
    if (max_dens > 0) {
      kde_chunks <- Filter(Negate(is.null), lapply(group_order, function(lvl) {
        kd <- level_items[[lvl]]$kde
        if (is.null(kd) || length(kd$theta) < 3L) return(NULL)
        xy <- .circ_polar_to_xy(kd$theta, (kd$density / max_dens) * 0.90)
        data.frame(x = xy$x, y = xy$y, group = rep(lvl, length(kd$theta)), pt = seq_along(kd$theta), stringsAsFactors = FALSE)
      }))
      if (length(kde_chunks) > 0L) {
        kde_layer <- .circ_kde_layer(do.call(rbind, kde_chunks), canvas$x, canvas$y, col_enc = col_enc, stroke_width = 1.8)
      }
    }
  }

  pts_layer <- if (length(pts_chunks) > 0L) {
    .circ_points_layer(do.call(rbind, pts_chunks), canvas$x, canvas$y, var_label, col_enc = col_enc, group_label = group_label)
  } else {
    NULL
  }

  arrow_layers <- list()
  if (isTRUE(show_mean_vector)) {
    arrs <- Filter(Negate(is.null), lapply(group_order, function(lvl) {
      item <- level_items[[lvl]]
      if (is.null(item)) return(NULL)
      .circ_arrow_frames(item$mean_rad, item$mean_length, group = lvl)
    }))
    if (length(arrs) > 0L) {
      arrow_layers <- .circ_arrow_layers(
        do.call(rbind, lapply(arrs, `[[`, "shaft")),
        do.call(rbind, lapply(arrs, `[[`, "head")),
        canvas$x, canvas$y, col_enc = col_enc, stroke_width = 2.4
      )
    }
  }

  .circ_finish_plot(
    c(list(kde_layer, pts_layer), arrow_layers),
    canvas, period_value, period_mode, size = size, grouped = TRUE
  )
}
