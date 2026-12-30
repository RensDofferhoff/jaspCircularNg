# Native theme-free Vega-Lite v6 Cartesian circular plots via `jaspGraphsNg`.
# Pure Cartesian projection (lazy `data.frame`s for automatic >3,000-row Arrow
# sidecars, `_row_id` point brushing, `vl_text()` compass labels, `clip = TRUE`
# everywhere, shared color legend on grouped plots with `legends.length >= 1`).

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
  if (identical(period_mode, "pi2")) {
    return(c("0", "\u03c0/2", "\u03c0", "3\u03c0/2"))
  }
  if (identical(period_mode, "pi")) {
    return(c("0", "\u03c0/4", "\u03c0/2", "3\u03c0/4"))
  }
  if (abs(period_value - 360) < 1e-9) {
    return(c("0\u00b0", "90\u00b0", "180\u00b0", "270\u00b0"))
  }
  fmt_tick <- function(v) {
    if (abs(v) < 1e-12) return("0")
    r <- round(v, 2L)
    if (abs(r - round(r)) < 1e-9) return(as.character(as.integer(round(r))))
    format(r, trim = TRUE, scientific = FALSE)
  }
  c(
    fmt_tick(0),
    fmt_tick(period_value / 4),
    fmt_tick(period_value / 2),
    fmt_tick(3 * period_value / 4)
  )
}

# Stack points radially across 99 angular bins (matching Classic `circdescriptives.R`).
.circ_stack_coords <- function(rad, base_r = 1.0, step = .CIRC_STACK_STEP) {
  n <- length(rad)
  if (n == 0L) return(list(theta = numeric(0), r = numeric(0)))
  edges <- seq(0, 2 * pi, length.out = .CIRC_STACK_BINS + 1L)
  mids <- 0.5 * (edges[-length(edges)] + edges[-1L])
  bin_idx <- findInterval(rad, edges, all.inside = TRUE)
  bin_idx <- pmin(pmax(bin_idx, 1L), .CIRC_STACK_BINS)
  plot_rad <- mids[bin_idx]
  radii <- rep(base_r, n)
  counts <- integer(.CIRC_STACK_BINS)
  for (i in seq_len(n)) {
    b <- bin_idx[i]
    radii[i] <- base_r + counts[b] * step
    counts[b] <- counts[b] + 1L
  }
  list(theta = plot_rad, r = radii)
}

# Build unit-circle reference ring (`r = 0.95`) + 4 cardinal ticks layers.
.circ_base_ring_and_ticks <- function(x_enc, y_enc) {
  ring_theta <- seq(0, 2 * pi, length.out = .CIRC_RING_POINTS)
  ring_xy <- .circ_polar_to_xy(ring_theta, rep(0.95, .CIRC_RING_POINTS))
  ring_df <- data.frame(
    x  = ring_xy$x,
    y  = ring_xy$y,
    pt = seq_len(.CIRC_RING_POINTS),
    stringsAsFactors = FALSE
  )
  ring_layer <- jaspGraphsNg::vl_chart(ring_df) |>
    jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = 1.0, opacity = 0.7) |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = y_enc,
      order = jaspGraphsNg::vl_q("pt")
    )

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

  list(ring_layer, ticks_layer)
}

# Build compass text label layer (using `vl_text()`).
.circ_compass_layer <- function(x_enc, y_enc, label_r, period_value, period_mode) {
  lbls <- .circ_compass_labels(period_value, period_mode)
  labels_df <- data.frame(
    x     = c(0, label_r, 0, -label_r),
    y     = c(label_r, 0, -label_r, 0),
    label = lbls,
    stringsAsFactors = FALSE
  )
  jaspGraphsNg::vl_chart(labels_df) |>
    jaspGraphsNg::vl_mark_text(
      clip       = TRUE,
      fontSize   = 12,
      fontWeight = "bold",
      align      = "center",
      baseline   = "middle"
    ) |>
    jaspGraphsNg::vl_encode(
      x    = x_enc,
      y    = y_enc,
      text = jaspGraphsNg::vl_text("label")
    )
}

# Build mean resultant vector shaft & closed arrowhead coordinate frames.
.circ_arrow_frames <- function(mean_rad, mean_length, group = NULL) {
  if (!is.finite(mean_rad) || !is.finite(mean_length) || mean_length <= 1e-6) {
    return(NULL)
  }
  tip_r <- min(mean_length, 1.0) * 0.95
  head_len <- min(max(0.08, mean_length * 0.14), tip_r * 0.45)
  head_w <- head_len * 0.48
  ux <- sin(mean_rad)
  uy <- cos(mean_rad)
  nx <- cos(mean_rad)
  ny <- -sin(mean_rad)
  shaft_end_r <- max(0, tip_r - 0.75 * head_len)

  shaft_df <- data.frame(
    x  = c(0, shaft_end_r * ux),
    y  = c(0, shaft_end_r * uy),
    pt = c(0L, 1L),
    stringsAsFactors = FALSE
  )

  base_x <- (tip_r - head_len) * ux
  base_y <- (tip_r - head_len) * uy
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

# Single-series circular distribution plot (unit ring, ticks, compass labels,
# optional 20-bin rose histogram + circular KDE ring, `_row_id` selectable points,
# optional mean resultant vector arrow).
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
  ok <- is.finite(raw_values) & is.finite(rad_values)
  orig <- as.numeric(raw_values[ok])
  rad  <- as.numeric(rad_values[ok])
  rids <- if (!is.null(row_ids)) as.integer(row_ids[ok]) else seq_along(rad)

  if (isTRUE(stack_points) && length(rad) > 0L) {
    sc <- .circ_stack_coords(rad, base_r = 1.0, step = .CIRC_STACK_STEP)
    plot_rad <- sc$theta
    radii <- sc$r
  } else {
    plot_rad <- rad
    radii <- rep(1.0, length(rad))
  }

  max_r <- if (length(radii) > 0L) max(radii) else 1.0
  label_r <- max_r + 0.16
  lim <- label_r + 0.18

  x_scale <- jaspGraphsNg::vl_scale(domain = c(-lim, lim), nice = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(-lim, lim), nice = FALSE)
  x_enc <- jaspGraphsNg::vl_q("x", scale = x_scale, axis = NULL)
  y_enc <- jaspGraphsNg::vl_q("y", scale = y_scale, axis = NULL)

  layers <- .circ_base_ring_and_ticks(x_enc, y_enc)

  # Optional 20-bin circular rose histogram (`sqrt(cnt / max_cnt) * 0.90`, Classic parity)
  # plus smooth circular KDE ring (`circular::density.circular`) when available.
  if (isTRUE(show_histogram) && length(rad) > 0L) {
    edges <- seq(0, 2 * pi, length.out = .CIRC_HIST_BINS + 1L)
    h_obj <- .circ_with_null_device(
      graphics::hist(rad, breaks = edges, plot = FALSE, include.lowest = TRUE, right = TRUE)
    )
    counts <- h_obj$counts
    max_cnt <- max(counts)
    if (max_cnt > 0L) {
      arc_steps <- 8L
      wedge_chunks <- list()
      for (b in seq_len(.CIRC_HIST_BINS)) {
        cnt <- counts[b]
        if (cnt <= 0L) next
        h <- sqrt(cnt / max_cnt) * 0.90
        arc_th <- seq(edges[b], edges[b + 1L], length.out = arc_steps)
        arc_xy <- .circ_polar_to_xy(arc_th, rep(h, arc_steps))
        wedge_chunks[[length(wedge_chunks) + 1L]] <- data.frame(
          x   = c(0, arc_xy$x, 0),
          y   = c(0, arc_xy$y, 0),
          bin = paste0("b", b),
          pt  = seq.int(0L, arc_steps + 1L),
          stringsAsFactors = FALSE
        )
      }
      if (length(wedge_chunks) > 0L) {
        hist_df <- do.call(rbind, wedge_chunks)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(hist_df) |>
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
    }

    if (!is.null(kde) && length(kde$theta) >= 3L && max(kde$density) > 0) {
      kde_r <- (kde$density / max(kde$density)) * 0.90
      kde_xy <- .circ_polar_to_xy(kde$theta, kde_r)
      kde_df <- data.frame(
        x  = kde_xy$x,
        y  = kde_xy$y,
        pt = seq_along(kde$theta),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(kde_df) |>
        jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = 1.6, opacity = 0.85) |>
        jaspGraphsNg::vl_encode(
          x     = x_enc,
          y     = y_enc,
          order = jaspGraphsNg::vl_q("pt")
        )
    }
  }

  # Observation points with `_row_id` selection for NEO Results UI brushing.
  if (length(rad) > 0L) {
    pxy <- .circ_polar_to_xy(plot_rad, radii)
    pts_df <- data.frame(
      x         = pxy$x,
      y         = pxy$y,
      value     = orig,
      `_row_id` = rids,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        opacity = jaspGraphsNg::vl_cond("jasp_select", 0.90, 0.25),
        size    = jaspGraphsNg::vl_cond("jasp_select", 48, 30),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("value:Q", title = var_label, format = ".3f"),
          jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row", format = "d")
        )
      ) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
  }

  # Optional mean resultant vector (shaft + closed arrowhead).
  if (isTRUE(show_mean_vector)) {
    arrow <- .circ_arrow_frames(mean_rad, mean_length)
    if (!is.null(arrow)) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(arrow$shaft) |>
        jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = 2.5) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("pt"))

      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(arrow$head) |>
        jaspGraphsNg::vl_mark_line(clip = TRUE, filled = TRUE, fillOpacity = 1.0, strokeWidth = 0.5) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("pt"))
    }
  }

  # Cardinal compass labels (`vl_text()`).
  layers[[length(layers) + 1L]] <- .circ_compass_layer(
    x_enc, y_enc, label_r, period_value, period_mode
  )

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(
      width  = as.integer(size),
      height = as.integer(size),
      view   = list(strokeWidth = 0)
    )
}

# Multi-series grouped circular plot when splitting by a factor:
# preserves non-alphabetical `group_order`, renders shared color legend
# (`legends.length >= 1`), uses `as.list()` for 1-element `vl_scale()`,
# supports `_row_id` selection, optional mean vectors, and optional circular KDE rings.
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
  n_grp <- length(group_order)
  pal <- jaspGraphsNg::jg_resolve_discrete_palette("colorblind", max(1L, n_grp))
  pal <- pal[seq_len(max(1L, n_grp))]

  # Use `as.list()` so even a 1-level factor emits JSON arrays for `domain`, `range`, `sort`.
  col_scale <- jaspGraphsNg::vl_scale(
    domain = as.list(group_order),
    range  = as.list(pal)
  )
  col_enc <- jaspGraphsNg::vl_n(
    "group",
    title  = group_label,
    sort   = as.list(group_order),
    scale  = col_scale,
    legend = jaspGraphsNg::vl_legend(title = group_label)
  )

  # Build observation coordinates across all groups (concentric or per-group stacked rings).
  pts_chunks <- list()
  max_r <- 1.0
  for (gi in seq_along(group_order)) {
    lvl <- group_order[gi]
    item <- level_items[[lvl]]
    if (is.null(item)) next
    ok <- is.finite(item$values) & is.finite(item$rad)
    orig <- as.numeric(item$values[ok])
    rad  <- as.numeric(item$rad[ok])
    rids <- if (!is.null(item$row_ids)) as.integer(item$row_ids[ok]) else seq_along(rad)
    if (length(rad) == 0L) next

    ring_base <- 1.0 + (gi - 1L) * 0.06
    if (isTRUE(stack_points)) {
      sc <- .circ_stack_coords(rad, base_r = ring_base, step = .CIRC_STACK_STEP * 0.85)
      plot_rad <- sc$theta
      radii <- sc$r
    } else {
      plot_rad <- rad
      radii <- rep(ring_base, length(rad))
    }
    if (length(radii) > 0L) max_r <- max(max_r, max(radii))
    pxy <- .circ_polar_to_xy(plot_rad, radii)
    pts_chunks[[length(pts_chunks) + 1L]] <- data.frame(
      x         = pxy$x,
      y         = pxy$y,
      value     = orig,
      group     = rep(lvl, length(orig)),
      `_row_id` = rids,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  label_r <- max_r + 0.16
  lim <- label_r + 0.18
  x_scale <- jaspGraphsNg::vl_scale(domain = c(-lim, lim), nice = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(-lim, lim), nice = FALSE)
  x_enc <- jaspGraphsNg::vl_q("x", scale = x_scale, axis = NULL)
  y_enc <- jaspGraphsNg::vl_q("y", scale = y_scale, axis = NULL)

  layers <- .circ_base_ring_and_ticks(x_enc, y_enc)

  # Optional per-group circular kernel density rings (`circular::density.circular`).
  if (isTRUE(show_density)) {
    max_dens <- 0
    for (lvl in group_order) {
      kd <- level_items[[lvl]]$kde
      if (!is.null(kd) && length(kd$density) > 0L) {
        max_dens <- max(max_dens, max(kd$density))
      }
    }
    if (max_dens > 0) {
      kde_chunks <- list()
      for (lvl in group_order) {
        kd <- level_items[[lvl]]$kde
        if (is.null(kd) || length(kd$theta) < 3L) next
        r_vec <- (kd$density / max_dens) * 0.90
        xy <- .circ_polar_to_xy(kd$theta, r_vec)
        kde_chunks[[length(kde_chunks) + 1L]] <- data.frame(
          x     = xy$x,
          y     = xy$y,
          group = rep(lvl, length(kd$theta)),
          pt    = seq_along(kd$theta),
          stringsAsFactors = FALSE
        )
      }
      if (length(kde_chunks) > 0L) {
        kde_df <- do.call(rbind, kde_chunks)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(kde_df) |>
          jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = 1.8, opacity = 0.85) |>
          jaspGraphsNg::vl_encode(
            x      = x_enc,
            y      = y_enc,
            color  = col_enc,
            detail = jaspGraphsNg::vl_n("group"),
            order  = jaspGraphsNg::vl_q("pt")
          )
      }
    }
  }

  # Observation dots with `_row_id` selection + shared color legend.
  if (length(pts_chunks) > 0L) {
    pts_df <- do.call(rbind, pts_chunks)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pts_df) |>
      jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        color   = col_enc,
        opacity = jaspGraphsNg::vl_cond("jasp_select", 0.90, 0.25),
        size    = jaspGraphsNg::vl_cond("jasp_select", 46, 28),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("group:N", title = group_label),
          jaspGraphsNg::vl_tooltip("value:Q", title = var_label, format = ".3f"),
          jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row", format = "d")
        )
      ) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
  }

  # Optional per-group mean resultant vectors colored by group.
  if (isTRUE(show_mean_vector)) {
    shaft_chunks <- list()
    head_chunks <- list()
    for (lvl in group_order) {
      item <- level_items[[lvl]]
      if (is.null(item)) next
      arr <- .circ_arrow_frames(item$mean_rad, item$mean_length, group = lvl)
      if (!is.null(arr)) {
        shaft_chunks[[length(shaft_chunks) + 1L]] <- arr$shaft
        head_chunks[[length(head_chunks) + 1L]] <- arr$head
      }
    }
    if (length(shaft_chunks) > 0L) {
      shaft_df <- do.call(rbind, shaft_chunks)
      head_df  <- do.call(rbind, head_chunks)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(shaft_df) |>
        jaspGraphsNg::vl_mark_line(clip = TRUE, strokeWidth = 2.4) |>
        jaspGraphsNg::vl_encode(
          x      = x_enc,
          y      = y_enc,
          color  = col_enc,
          detail = jaspGraphsNg::vl_n("group"),
          order  = jaspGraphsNg::vl_q("pt")
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(head_df) |>
        jaspGraphsNg::vl_mark_line(clip = TRUE, filled = TRUE, fillOpacity = 1.0, strokeWidth = 0.5) |>
        jaspGraphsNg::vl_encode(
          x      = x_enc,
          y      = y_enc,
          color  = col_enc,
          detail = jaspGraphsNg::vl_n("group"),
          order  = jaspGraphsNg::vl_q("pt")
        )
    }
  }

  # Cardinal compass labels.
  layers[[length(layers) + 1L]] <- .circ_compass_layer(
    x_enc, y_enc, label_r, period_value, period_mode
  )

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(
      width  = as.integer(size),
      height = as.integer(size),
      view   = list(strokeWidth = 0)
    )
}
