# Heat maps of the SMI across versions of the index (thresholds, graded
# versions), one heat map per role.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

heat_negative <- "#4D4D4D"
heat_zero     <- "#F5F5F5"

# Black or white text, whichever has the larger contrast with the colour of
# the cell (relative luminance).
contrast_text_colour <- function(fill_hex) {
  lin <- function(v) { v <- v / 255; ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4) }
  rgb <- grDevices::col2rgb(fill_hex)
  lum <- 0.2126 * lin(rgb[1, ]) + 0.7152 * lin(rgb[2, ]) + 0.0722 * lin(rgb[3, ])
  ifelse(1.05 / (lum + 0.05) > (lum + 0.05) / 0.05, "white", "black")
}

# Heat map of one measure, regions in columns and versions in rows.
#
# stats:          one row per version, region and role, with the columns
#                 row_label (factor; the first level is the bottom row),
#                 role, roi, significance, and the column named in `column`.
# column:         name of the column that is drawn.
# upper:          upper end of the colour scale (extended when a value is
#                 larger).
# legend, digits: title of the colour bar and decimals of the cell text.
# reference_row:  level of row_label that is framed, and by whose mean the
#                 regions of a role are ordered (highest on the left).
# x_label, y_label: axis titles.
plot_smi_heatmap <- function(stats, column, upper, legend, digits, reference_row,
                             x_label = "Region", y_label = NULL) {
  d <- stats
  d$value <- d[[column]]
  stopifnot(reference_row %in% levels(d$row_label))
  limits <- c(min(0, min(d$value)), max(upper, max(d$value)))
  row_levels <- levels(d$row_label)

  one_role <- function(current_role) {
    dr <- d[d$role == current_role, ]
    roi_levels <- dr %>%
      filter(row_label == reference_row) %>%
      arrange(desc(mean)) %>%
      pull(roi) %>%
      as.character()
    pal <- scales::div_gradient_pal(heat_negative, heat_zero, role_colours[[current_role]], "Lab")
    dr <- dr %>%
      mutate(x = factor(as.character(roi), levels = roi_levels),
             # a value that rounds to zero is printed without a minus sign
             label = sub("^-(0\\.0+)$", "\\1", formatC(value, format = "f", digits = digits)),
             stars = significance_stars(significance),
             text_colour = contrast_text_colour(
               pal(scales::rescale_mid(value, to = c(0, 1), from = limits, mid = 0))))
    reference_position <- which(row_levels == reference_row)
    ggplot(dr, aes(x = x, y = row_label, fill = value)) +
      geom_tile(colour = "white", linewidth = 0.8) +
      geom_text(aes(label = label, colour = text_colour), size = 3.3,
                position = position_nudge(y = -0.10)) +
      geom_text(aes(label = stars, colour = text_colour), size = 4.6, fontface = "bold",
                position = position_nudge(y = 0.20)) +
      annotate("rect", xmin = 0.5, xmax = length(roi_levels) + 0.5,
               ymin = reference_position - 0.5, ymax = reference_position + 0.5,
               fill = NA, colour = "gray10", linewidth = 0.7) +
      scale_fill_gradient2(low = heat_negative, mid = heat_zero, high = role_colours[[current_role]],
                           midpoint = 0, limits = limits, name = legend,
                           guide = guide_colourbar(barheight = grid::unit(4.5, "cm"))) +
      scale_colour_identity() +
      scale_x_discrete(position = "top", expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0)) +
      labs(title = role_labels[[current_role]], x = x_label, y = y_label) +
      theme_minimal(base_size = 11) +
      theme(panel.grid = element_blank(),
            plot.title = element_text(face = "bold", size = 13),
            axis.text.x = element_text(size = 10, colour = "gray10"),
            axis.text.y = element_text(size = 9, colour = "gray10"),
            axis.title = element_text(size = 9.5))
  }
  patchwork::wrap_plots(one_role("parent"), one_role("child"), nrow = 1)
}
