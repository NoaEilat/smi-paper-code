# Test of the SMI against its null distribution under circular time
# shifts, and the figures of the test.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

shuffle_x_range <- c(-0.1, 0.2)   # range of the SMI axis of the histograms
shuffle_n_bins  <- 100            # number of bins over that range
alpha_level     <- 0.05

# Colour by type of region and marker by hemisphere, for the figure of the
# p-values.
region_colours <- c(lDLPFC = "#0072B2", rDLPFC = "#0072B2", lIFG = "#D55E00", rIFG = "#D55E00",
                    lIPL = "#CC79A7", rIPL = "#CC79A7", mPFC = "#E69F00")
region_shapes  <- c(lDLPFC = 21, rDLPFC = 24, lIFG = 21, rIFG = 24, lIPL = 21, rIPL = 24, mPFC = 22)
region_legend_order <- c("lDLPFC", "rDLPFC", "lIFG", "rIFG", "lIPL", "rIPL", "mPFC")

# Permutation test per region and role.
#   observed value  mean of the SMI across dyads
#   p               share of the null values that are not below the observed value
#   p_fdr           Benjamini-Hochberg correction across all tests of the table
#
# smi_table:  one row per dyad, role and region (columns role, roi, smi).
# null_table: one row per shift, role and region (columns shift_index,
#             role, roi, mean_smi).
shuffle_tests <- function(smi_table, null_table) {
  observed <- smi_table %>%
    group_by(role, roi) %>%
    summarise(n_dyads_observed = n(), observed_mean_smi = mean(smi), .groups = "drop")
  null_table %>%
    inner_join(observed, by = c("role", "roi")) %>%
    group_by(role, roi, n_dyads_observed, observed_mean_smi) %>%
    summarise(n_null = n(),
              n_null_at_or_above_observed = sum(mean_smi >= observed_mean_smi),
              p = 1 - sum(mean_smi < observed_mean_smi) / n(),
              .groups = "drop") %>%
    mutate(role = factor(role, levels = roles), roi = factor(roi, levels = roi_order)) %>%
    arrange(role, roi) %>%
    mutate(n_tests_corrected = n(),
           p_fdr = p.adjust(p, method = "BH"),
           significant_fdr = p_fdr < alpha_level)
}

# Bins of the null values of every region and role. Bins are closed on the
# left; the last bin includes its right edge. Values outside the range are
# in no bin. probability = count / number of all null values.
shuffle_histogram_table <- function(null_table) {
  breaks <- seq(shuffle_x_range[1], shuffle_x_range[2], length.out = shuffle_n_bins + 1)
  null_table %>%
    group_by(role, roi) %>%
    group_modify(function(d, key) {
      inside <- d$mean_smi >= breaks[1] & d$mean_smi <= breaks[length(breaks)]
      bin <- findInterval(d$mean_smi[inside], breaks, rightmost.closed = TRUE)
      counts <- tabulate(bin, nbins = length(breaks) - 1)
      data.frame(bin_low = breaks[-length(breaks)], bin_high = breaks[-1],
                 bin_mid = (breaks[-length(breaks)] + breaks[-1]) / 2,
                 count = counts, probability = counts / nrow(d),
                 n_null_outside_range = sum(!inside))
    }) %>%
    ungroup()
}

# Title of a panel: region name over the FDR-corrected p-value. A p-value
# of exactly 0 is printed as below the smallest value the null can give.
shuffle_panel_label <- function(roi, p_fdr, n_null) {
  if (p_fdr == 0) {
    sprintf('atop(bold("%s"), italic(p)[FDR] < "%s")', roi, sprintf("%.3f", 1 / n_null))
  } else {
    sprintf('atop(bold("%s"), italic(p)[FDR] == "%s")', roi, sprintf("%.3f", p_fdr))
  }
}

# One row of panels for one role: null distribution, observed mean
# (vertical line), and an asterisk where the FDR-corrected p is below .05.
plot_shuffle_histograms <- function(histogram_table, tests, current_role) {
  t_role <- tests[tests$role == current_role, ]
  t_role <- t_role[order(match(as.character(t_role$roi), roi_order)), ]
  h_role <- histogram_table[histogram_table$role == current_role, ]
  panel <- vapply(seq_len(nrow(t_role)), function(i)
    shuffle_panel_label(as.character(t_role$roi[i]), t_role$p_fdr[i], t_role$n_null[i]), character(1))
  t_role$panel <- factor(panel, levels = panel)
  h_role$panel <- factor(panel[match(as.character(h_role$roi), as.character(t_role$roi))], levels = panel)
  y_top  <- max(h_role$probability)
  colour <- role_colours[[current_role]]
  bin_width <- h_role$bin_high[1] - h_role$bin_low[1]

  ggplot(h_role, aes(x = bin_mid, y = probability)) +
    geom_col(width = bin_width, fill = colour, alpha = 0.35, colour = NA) +
    geom_vline(data = t_role, aes(xintercept = observed_mean_smi), colour = colour, linewidth = 0.9) +
    geom_point(data = t_role[t_role$significant_fdr, , drop = FALSE],
               aes(x = observed_mean_smi, y = y_top * 1.08), shape = 8, size = 2.6, stroke = 0.9,
               colour = colour) +
    facet_wrap(~ panel, nrow = 1, labeller = label_parsed) +
    scale_x_continuous(breaks = c(-0.1, 0, 0.1, 0.2), labels = c("-0.1", "0", "0.1", "0.2")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(xlim = shuffle_x_range, ylim = c(0, y_top * 1.14)) +
    labs(x = "Shuffle SMI", y = "Probability") +
    theme_classic(base_size = 12) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 12, colour = "black"),
          axis.text = element_text(colour = "black"),
          panel.spacing.x = grid::unit(1.1, "lines"),
          plot.tag = element_text(face = "bold", size = 16))
}

# Parents (A) above children (B).
plot_shuffle_figure <- function(histogram_table, tests) {
  patchwork::wrap_plots(plot_shuffle_histograms(histogram_table, tests, "parent"),
                        plot_shuffle_histograms(histogram_table, tests, "child"), ncol = 1) +
    patchwork::plot_annotation(tag_levels = "A")
}

# Uncorrected p against FDR-corrected p: one point per region, one panel
# per role, one row of panels per signal, dotted lines at .05.
plot_shuffle_p_values <- function(tests_all_signals) {
  d <- tests_all_signals %>%
    mutate(signal = factor(signal, levels = signals),
           roi = factor(as.character(roi), levels = region_legend_order),
           role_label = factor(role_labels[as.character(role)], levels = unname(role_labels[roles])))
  axis_breaks <- c(0.05, 0.25, 0.5, 0.75, 1)
  ggplot(d, aes(x = p, y = p_fdr, fill = roi, shape = roi)) +
    geom_hline(yintercept = alpha_level, linetype = "dotted", colour = "grey35", linewidth = 0.5) +
    geom_vline(xintercept = alpha_level, linetype = "dotted", colour = "grey35", linewidth = 0.5) +
    geom_point(size = 3.4, colour = "white", stroke = 0.6) +
    facet_grid(signal ~ role_label, axes = "all", axis.labels = "margins") +
    scale_fill_manual(values = region_colours, breaks = region_legend_order, name = "Region", drop = FALSE) +
    scale_shape_manual(values = region_shapes, breaks = region_legend_order, name = "Region", drop = FALSE) +
    scale_x_continuous(breaks = axis_breaks, labels = sprintf("%.2f", axis_breaks), expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = axis_breaks, labels = sprintf("%.2f", axis_breaks), expand = expansion(mult = 0)) +
    coord_fixed(xlim = c(-0.04, 1.04), ylim = c(-0.04, 1.04)) +
    labs(x = expression("Uncorrected " * italic(p)), y = expression("Corrected " * italic(p)[FDR])) +
    theme_classic(base_size = 12) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 12, face = "bold", colour = "black"),
          axis.text = element_text(colour = "black"),
          panel.spacing.x = grid::unit(1.6, "lines"),
          panel.spacing.y = grid::unit(1.4, "lines"),
          strip.text.y = element_text(angle = 0, hjust = 0),
          legend.key.height = grid::unit(1.1, "lines"))
}
