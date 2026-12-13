# Mean intra-brain difference matrices per seed region: figure for parents
# and for children.
#
# Reads   output/intra_brain_difference_<signal>.csv (MATLAB step 9)
# Writes  output/figures/intra_brain_difference_parents_<signal>
#         output/figures/intra_brain_difference_children_<signal>
#
# Run from the R folder:  Rscript 08_intra_brain_difference.R

source("config.R")
source(file.path("functions", "difference_matrices.R"))

signal <- sensitivity_signal
difference_table <- read_output(sprintf("intra_brain_difference_%s.csv", signal))

for (current_role in roles) {
  figure <- plot_difference_matrices(difference_table[difference_table$role == current_role, ],
                                     role_colours[[current_role]])
  save_figure(figure, sprintf("intra_brain_difference_%s_%s",
                              c(parent = "parents", child = "children")[[current_role]], signal),
              20, 3.8)
}
cat(sprintf("%s: difference matrices drawn for %d roles\n", signal, length(roles)))
