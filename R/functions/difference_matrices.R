# Figure of the mean intra-brain difference matrices.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# One panel per seed region: the mean difference of the intra-brain
# coherence between the windows of high and of low inter-brain synchrony
# of the seed, for every pair of regions. The row and the column of the
# seed region are framed. Values beyond the colour limits are drawn in the
# colour of the limit.
#
# difference_table: rows of one role (columns seed_roi, roi_1, roi_2,
#                   mean_difference).
# colour:           colour of positive values.
plot_difference_matrices <- function(difference_table, colour, limit = 0.15) {
  n <- length(roi_order)
  d <- difference_table %>%
    mutate(seed_roi = factor(seed_roi, levels = roi_order),
           x = match(roi_2, roi_order),
           y = match(roi_1, roi_order))
  stopifnot(!anyNA(d$seed_roi), !anyNA(d$x), !anyNA(d$y), nrow(d) == n^3)

  seed_position <- data.frame(seed_roi = factor(roi_order, levels = roi_order), k = seq_len(n))

  ggplot(d, aes(x = x, y = y)) +
    geom_tile(aes(fill = mean_difference), colour = "gray85", linewidth = 0.2) +
    geom_rect(data = seed_position, inherit.aes = FALSE,
              aes(xmin = 0.5, xmax = n + 0.5, ymin = k - 0.5, ymax = k + 0.5),
              fill = NA, colour = "black", linewidth = 0.9) +
    geom_rect(data = seed_position, inherit.aes = FALSE,
              aes(xmin = k - 0.5, xmax = k + 0.5, ymin = 0.5, ymax = n + 0.5),
              fill = NA, colour = "black", linewidth = 0.9) +
    facet_wrap(~ seed_roi, nrow = 1) +
    scale_x_continuous(breaks = seq_len(n), labels = roi_order, expand = c(0, 0)) +
    scale_y_reverse(breaks = seq_len(n), labels = roi_order, expand = c(0, 0)) +
    scale_fill_gradient2(low = "gray30", mid = "white", high = colour, midpoint = 0,
                         limits = c(-limit, limit), oob = scales::squish,
                         name = "Difference") +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank(),
          strip.text = element_text(face = "bold", size = 12))
}
