# SMI against its null distribution under circular time shifts: p-values
# with FDR correction, and figures, for HbO and HbR.
#
# Reads   output/smi_<signal>.csv              (MATLAB step 2; observed SMI)
#         output/smi_shuffle_null_<signal>.csv (MATLAB step 3; null)
# Writes  output/stats/smi_shuffle_tests_<signal>.csv
#         output/stats/smi_shuffle_histograms_<signal>.csv
#         output/figures/smi_shuffle_<signal>   null distributions with the observed means
#         output/figures/smi_shuffle_p_values   uncorrected against corrected p, all signals
#
# Run from the R folder:  Rscript 02_smi_shuffle.R

source("config.R")
source(file.path("functions", "shuffle_tests.R"))

all_tests <- list()
for (signal in signals) {
  smi_table  <- read_output(sprintf("smi_%s.csv", signal))
  null_table <- read_output(sprintf("smi_shuffle_null_%s.csv", signal))

  tests <- shuffle_tests(smi_table, null_table)
  histograms <- shuffle_histogram_table(null_table)

  write.csv(tests, file.path(stats_dir, sprintf("smi_shuffle_tests_%s.csv", signal)), row.names = FALSE)
  write.csv(histograms, file.path(stats_dir, sprintf("smi_shuffle_histograms_%s.csv", signal)),
            row.names = FALSE)
  save_figure(plot_shuffle_figure(histograms, tests), sprintf("smi_shuffle_%s", signal), 16, 6.4)

  all_tests[[signal]] <- cbind(signal = signal, as.data.frame(tests), stringsAsFactors = FALSE)
  cat(sprintf("%s: %d tests against %d shifts, %d with FDR-corrected p < .05\n", signal,
              nrow(tests), tests$n_null[1], sum(tests$significant_fdr)))
}

save_figure(plot_shuffle_p_values(bind_rows(all_tests)), "smi_shuffle_p_values", 8.5, 7.5)
