# Specificity analysis for the seeds with a significant SMI: repeated-
# measures ANOVA over the target regions, tests against zero, contrasts of
# the seed region against the other regions, and figure; for HbO and HbR.
#
# The seeds of a signal are the combinations of role and region whose SMI
# differs from zero after FDR correction (output of 01_smi_against_zero.R).
#
# Reads   output/specificity_<signal>.csv             (MATLAB step 4)
#         output/stats/smi_against_zero_<signal>.csv  (01_smi_against_zero.R)
# Writes  output/stats/specificity_anova_<signal>.csv
#         output/stats/specificity_tests_against_zero_<signal>.csv
#         output/stats/specificity_contrasts_<signal>.csv
#         output/figures/specificity_<signal>
#
# Run from the R folder:  Rscript 03_specificity.R

source("config.R")
source(file.path("functions", "specificity_tests.R"))

for (signal in signals) {
  smi_tests_file <- file.path(stats_dir, sprintf("smi_against_zero_%s.csv", signal))
  if (!file.exists(smi_tests_file)) stop("Run 01_smi_against_zero.R first.")
  smi_tests <- read.csv(smi_tests_file, stringsAsFactors = FALSE)
  seeds <- smi_tests[smi_tests$p_fdr < 0.05, c("role", "roi")]
  if (nrow(seeds) == 0) {
    cat(sprintf("%s: no region with a significant SMI, no specificity analysis\n", signal))
    next
  }

  scores <- read_output(sprintf("specificity_%s.csv", signal))
  statistics <- specificity_statistics(scores, seeds)

  write.csv(statistics$anova, file.path(stats_dir, sprintf("specificity_anova_%s.csv", signal)),
            row.names = FALSE)
  write.csv(statistics$zero_tests,
            file.path(stats_dir, sprintf("specificity_tests_against_zero_%s.csv", signal)),
            row.names = FALSE)
  write.csv(statistics$contrasts, file.path(stats_dir, sprintf("specificity_contrasts_%s.csv", signal)),
            row.names = FALSE)

  # The figure shows the seeds with a significant ANOVA; all seeds if none is.
  seeds_to_draw <- statistics$significant_seeds
  if (length(seeds_to_draw) == 0) seeds_to_draw <- statistics$anova$seed
  save_figure(plot_specificity(statistics, seeds_to_draw), sprintf("specificity_%s", signal),
              5.5 * length(seeds_to_draw), 6)

  cat(sprintf("%s: %d seeds (%s); ANOVA significant after FDR for: %s; dyads left out by the outlier rule: %d\n",
              signal, nrow(seeds), paste(statistics$anova$seed, collapse = ", "),
              paste(statistics$significant_seeds, collapse = ", "), nrow(statistics$dropped)))
}
