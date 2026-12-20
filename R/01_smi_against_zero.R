# SMI against zero: one-sample t-tests per region and role, FDR correction,
# effect sizes and figures, for HbO and HbR.
#
# Reads   output/smi_<signal>.csv (MATLAB step 2)
# Writes  output/stats/smi_against_zero_<signal>.csv
#         output/figures/smi_mean_sem_<signal>     mean with SEM, points
#         output/figures/smi_mean_sem_bars_<signal> mean with SEM, bars
#         output/figures/smi_hedges_g_<signal>      Hedges g
#
# Run from the R folder:  Rscript 01_smi_against_zero.R

source("config.R")
source(file.path("functions", "smi_tests.R"))

for (signal in signals) {
  smi_table <- read_output(sprintf("smi_%s.csv", signal))
  stats <- smi_tests_against_zero(smi_table)

  write.csv(stats, file.path(stats_dir, sprintf("smi_against_zero_%s.csv", signal)),
            row.names = FALSE)

  save_figure(plot_smi_mean_sem_points(stats), sprintf("smi_mean_sem_%s", signal), 10, 7)
  save_figure(plot_smi_mean_sem_bars(stats), sprintf("smi_mean_sem_bars_%s", signal), 10, 6)
  save_figure(plot_smi_hedges_g_bars(stats), sprintf("smi_hedges_g_%s", signal), 10, 6)

  cat(sprintf("%s: %d tests, %d with FDR-corrected p < .05\n", signal, nrow(stats),
              sum(stats$p_fdr < 0.05)))
}
