# SMI in the two blocks of trials: paired comparison per region and role,
# repeated-measures ANOVA per role, and figure.
#
# Reads   output/smi_by_block_<signal>.csv (MATLAB step 8)
# Writes  output/stats/smi_by_block_paired_tests_<signal>.csv
#         output/stats/smi_by_block_rm_anova_<signal>.csv
#         output/figures/smi_by_block_<signal>
#
# Run from the R folder:  Rscript 07_smi_by_block.R

source("config.R")
source(file.path("functions", "block_tests.R"))

signal <- sensitivity_signal
block_table <- read_output(sprintf("smi_by_block_%s.csv", signal))
stopifnot(setequal(unique(block_table$block), blocks))

paired_tests <- block_paired_tests(block_table)
rm_anova     <- block_rm_anova(block_table)

write.csv(paired_tests, file.path(stats_dir, sprintf("smi_by_block_paired_tests_%s.csv", signal)),
          row.names = FALSE)
write.csv(rm_anova, file.path(stats_dir, sprintf("smi_by_block_rm_anova_%s.csv", signal)),
          row.names = FALSE)

save_figure(plot_smi_by_block(block_table), sprintf("smi_by_block_%s", signal), 11, 6)

cat(sprintf("%s: %d paired tests, %d with FDR-corrected p < .05\n", signal, nrow(paired_tests),
            sum(paired_tests$p_fdr < 0.05)))
