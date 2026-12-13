# Graded versions of the SMI: tests against zero for every version, heat
# maps, and the agreement of the continuous version with the SMI across dyads.
#
# Reads   output/smi_graded_<signal>.csv (MATLAB step 7)
# Writes  output/stats/smi_graded_tests_<signal>.csv
#         output/stats/smi_graded_correlations_<signal>.csv
#         output/figures/smi_graded_mean_<signal>      heat map of the mean
#         output/figures/smi_graded_hedges_g_<signal>  heat map of Hedges g
#         output/figures/smi_continuous_vs_dichotomous_<signal>
#
# Run from the R folder:  Rscript 06_smi_graded.R

source("config.R")
source(file.path("functions", "smi_tests.R"))
source(file.path("functions", "heatmaps.R"))

signal <- sensitivity_signal
graded <- read_output(sprintf("smi_graded_%s.csv", signal))
stopifnot(setequal(unique(graded$version), names(graded_version_labels)))

# ---- Tests against zero for every version -----------------------------------
# The tests of a version are corrected across the tests of that version only.
tests <- bind_rows(lapply(names(graded_version_labels), function(v) {
  cbind(version = v, label = graded_version_labels[[v]],
        as.data.frame(smi_tests_against_zero(graded[graded$version == v, ])),
        stringsAsFactors = FALSE)
}))
write.csv(tests, file.path(stats_dir, sprintf("smi_graded_tests_%s.csv", signal)), row.names = FALSE)

# Heat maps: one row per version, the dichotomous SMI on the top row.
tests$row_label <- factor(tests$label, levels = rev(unname(graded_version_labels)))
reference_row <- graded_version_labels[["dichotomous"]]
heat_height <- 1.0 + 0.5 * length(graded_version_labels)
save_figure(plot_smi_heatmap(tests, "mean", upper = 0.25, legend = "Mean SMI", digits = 3,
                             reference_row = reference_row, y_label = "Version of the index"),
            sprintf("smi_graded_mean_%s", signal), 14, heat_height)
save_figure(plot_smi_heatmap(tests, "hedges_g", upper = 1, legend = "Hedges g", digits = 2,
                             reference_row = reference_row, y_label = "Version of the index"),
            sprintf("smi_graded_hedges_g_%s", signal), 14, heat_height)

# ---- Continuous version against the dichotomous SMI, per dyad ----------------
wide <- merge(
  graded[graded$version == "dichotomous", c("dyad_id", "role", "roi", "smi")],
  graded[graded$version == "continuous", c("dyad_id", "role", "roi", "smi")],
  by = c("dyad_id", "role", "roi"), suffixes = c("_dichotomous", "_continuous")) %>%
  mutate(role = factor(role, levels = roles), roi = factor(roi, levels = roi_order))

correlations <- wide %>%
  group_by(role, roi) %>%
  summarise(n_dyads = n(),
            pearson_r = cor(smi_dichotomous, smi_continuous, method = "pearson"),
            spearman_rho = cor(smi_dichotomous, smi_continuous, method = "spearman"),
            .groups = "drop")
write.csv(correlations, file.path(stats_dir, sprintf("smi_graded_correlations_%s.csv", signal)),
          row.names = FALSE)

lim <- range(c(wide$smi_dichotomous, wide$smi_continuous))
lim <- lim + c(-1, 1) * 0.07 * diff(lim)
breaks <- pretty(lim, n = 4)
breaks <- breaks[breaks > lim[1] & breaks < lim[2]]
correlations$text <- paste0("r = ", sub("^0", "", formatC(correlations$pearson_r, format = "f", digits = 2)))

scatter <- ggplot(wide, aes(x = smi_dichotomous, y = smi_continuous)) +
  geom_hline(yintercept = 0, colour = "gray82", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "gray82", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = 0, colour = "gray40", linewidth = 0.35, linetype = "dashed") +
  geom_point(aes(fill = role), shape = 21, colour = "white", stroke = 0.3, size = 2.1, alpha = 0.9) +
  geom_text(data = correlations, aes(label = text), x = lim[1] + 0.05 * diff(lim),
            y = lim[2] - 0.05 * diff(lim), hjust = 0, vjust = 1, size = 3.3, colour = "gray15",
            inherit.aes = FALSE) +
  facet_grid(role ~ roi, labeller = labeller(role = as_labeller(role_labels))) +
  scale_fill_manual(values = role_colours, guide = "none") +
  scale_x_continuous(breaks = breaks) +
  scale_y_continuous(breaks = breaks) +
  coord_fixed(xlim = lim, ylim = lim, expand = FALSE) +
  labs(x = "Dichotomous SMI", y = "Continuous SMI") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "gray94", linewidth = 0.3),
        panel.border = element_rect(colour = "gray80", fill = NA, linewidth = 0.3),
        panel.spacing = grid::unit(0.7, "lines"),
        axis.text = element_text(size = 7.5, colour = "gray30"),
        axis.title = element_text(size = 10),
        strip.text = element_text(face = "bold", size = 10.5))
save_figure(scatter, sprintf("smi_continuous_vs_dichotomous_%s", signal), 14, 4.8)

cat(sprintf("%s: %d versions tested\n", signal, length(graded_version_labels)))
