# SMI with alternative thresholds of inter-brain synchrony: tests against
# zero at every pair of thresholds, heat maps, and the number of trials
# behind the low and the high set.
#
# Reads   output/smi_by_threshold_<signal>.csv            (MATLAB step 6)
#         output/trials_per_set_by_threshold_<signal>.csv (MATLAB step 6)
# Writes  output/stats/smi_by_threshold_tests_<signal>.csv
#         output/stats/trials_per_set_summary_<signal>.csv
#         output/figures/smi_by_threshold_mean_<signal>      heat map of the mean SMI
#         output/figures/smi_by_threshold_hedges_g_<signal>  heat map of Hedges g
#         output/figures/trials_per_set_by_threshold_<signal>
#
# Run from the R folder:  Rscript 05_smi_by_threshold.R

source("config.R")
source(file.path("functions", "smi_tests.R"))
source(file.path("functions", "heatmaps.R"))

signal <- sensitivity_signal

# ---- Tests against zero at every pair of thresholds -------------------------
# The tests of a pair of thresholds are corrected across the tests of that
# pair only, exactly as the SMI itself is tested.
smi_table <- read_output(sprintf("smi_by_threshold_%s.csv", signal))
pairs <- unique(smi_table[, c("q_low", "q_high")])
pairs <- pairs[order(pairs$q_low), ]

tests <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
  one <- smi_table[smi_table$q_low == pairs$q_low[i] & smi_table$q_high == pairs$q_high[i], ]
  cbind(q_low = pairs$q_low[i], q_high = pairs$q_high[i],
        percent_per_set = round(100 * pairs$q_low[i]),
        as.data.frame(smi_tests_against_zero(one)))
}))
write.csv(tests, file.path(stats_dir, sprintf("smi_by_threshold_tests_%s.csv", signal)),
          row.names = FALSE)

# Heat maps: one row per pair of thresholds (the largest sets on the top
# row); the row of the thresholds of the SMI is framed.
percents <- sort(unique(tests$percent_per_set))
tests$row_label <- factor(tests$percent_per_set, levels = percents)
reference_row <- as.character(round(100 * smi_q_low))
y_label <- "Windows in the low and in the high set (% of the windows of a dyad)"
heat_height <- 1.0 + 0.5 * length(percents)

save_figure(plot_smi_heatmap(tests, "mean", upper = 0.25, legend = "Mean SMI", digits = 3,
                             reference_row = reference_row, y_label = y_label),
            sprintf("smi_by_threshold_mean_%s", signal), 14, heat_height)
save_figure(plot_smi_heatmap(tests, "hedges_g", upper = 1, legend = "Hedges g", digits = 2,
                             reference_row = reference_row, y_label = y_label),
            sprintf("smi_by_threshold_hedges_g_%s", signal), 14, heat_height)

# ---- Trials behind the low and the high set ----------------------------------
# Per dyad and pair of thresholds: the median, over regions and over the two
# sets, of the number of trials that contribute windows to a set, as a
# percentage of the trials of the dyad. Then the mean and SEM across dyads.
trials <- read_output(sprintf("trials_per_set_by_threshold_%s.csv", signal))
trials_per_dyad <- trials %>%
  group_by(q_low, q_high, dyad_id) %>%
  summarise(median_n_trials = median(c(n_trials_in_low_set, n_trials_in_high_set)),
            n_trials = unique(n_trials),
            .groups = "drop") %>%
  mutate(percent_of_trials = 100 * median_n_trials / n_trials)
trials_summary <- trials_per_dyad %>%
  group_by(q_low, q_high) %>%
  summarise(n_dyads = n(),
            mean_median_n_trials = mean(median_n_trials),
            se_median_n_trials = sd(median_n_trials) / sqrt(n_dyads),
            mean_percent_of_trials = mean(percent_of_trials),
            se_percent_of_trials = sd(percent_of_trials) / sqrt(n_dyads),
            .groups = "drop") %>%
  mutate(percent_per_set = round(100 * q_low)) %>%
  arrange(percent_per_set)
write.csv(trials_summary, file.path(stats_dir, sprintf("trials_per_set_summary_%s.csv", signal)),
          row.names = FALSE)

trials_plotted <- trials_summary[trials_summary$percent_per_set %in% trials_figure_percents, ]
trials_figure <- ggplot(trials_plotted, aes(x = percent_per_set, y = mean_percent_of_trials)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 50, fill = "gray50", alpha = 0.18) +
  geom_ribbon(aes(ymin = mean_percent_of_trials - se_percent_of_trials,
                  ymax = mean_percent_of_trials + se_percent_of_trials),
              fill = "gray25", alpha = 0.35) +
  geom_line(colour = "black", linewidth = 0.9) +
  geom_point(colour = "black", size = 2) +
  scale_x_continuous(breaks = trials_figure_percents) +
  scale_y_continuous(breaks = seq(0, 100, 25), labels = function(v) paste0(v, "%"),
                     limits = c(0, 100), expand = c(0, 0)) +
  labs(x = "High vs. Low IBS threshold", y = "Median % of Trials") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.margin = margin(12, 12, 6, 6))
save_figure(trials_figure, sprintf("trials_per_set_by_threshold_%s", signal), 6.5, 4.5)

cat(sprintf("%s: %d pairs of thresholds tested\n", signal, nrow(pairs)))
