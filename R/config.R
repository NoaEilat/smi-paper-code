# Paths and settings shared by the R scripts.
#
# Run the scripts from this folder (the working directory is the R folder),
# after the MATLAB steps have written their tables to the output folder.

# Folder with the tables written by the MATLAB steps. Change this line if
# the MATLAB output folder was moved in config/local_paths.m.
output_dir  <- file.path("..", "output")
stats_dir   <- file.path(output_dir, "stats")
figures_dir <- file.path(output_dir, "figures")

signals   <- c("HbO", "HbR")
roles     <- c("parent", "child")
roi_order <- c("lDLPFC", "lIFG", "lIPL", "mPFC", "rIPL", "rIFG", "rDLPFC")

role_colours <- c(parent = "#6E00B3", child = "#33B3A6")
role_labels  <- c(parent = "Parents", child = "Children")

# Behavioral measures (MATLAB step 5) and their names in the figures.
behavior_measures <- c(mean_directional_alignment = "Mean Directional Alignment",
                       alignment_stability = "Alignment Stability")

# Bootstrap of the regression coefficients: number of resamples and seed of
# the random numbers.
bootstrap_n_resamples <- 1000
bootstrap_seed        <- 20261203

# Signal of the sensitivity analyses (MATLAB steps 6 to 8).
sensitivity_signal <- "HbO"

# Lower quantile level of the SMI (as in config/smi_config.m). It marks the
# row of the thresholds of the SMI in the heat maps of the thresholds.
smi_q_low <- 0.33

# Versions of the graded SMI (MATLAB step 7) in the order of the rows of
# the heat maps, from the top, with their labels.
graded_version_labels <- c(dichotomous = "Dichotomous", bins_5 = "5 bins", bins_7 = "7 bins",
                           bins_10 = "10 bins", bins_20 = "20 bins",
                           continuous = "1 window per bin")

# Thresholds shown in the figure of the trials behind each set, as the
# percentage of the windows of a dyad in each set.
trials_figure_percents <- seq(20, 50, by = 5)

# Blocks of trials (MATLAB step 8), in the order in which they were run.
# The difference between blocks is the second minus the first.
blocks <- c("spontaneous", "intentional")

# A colour mixed with white (weight between 0 and 1): a lighter tint.
lighter <- function(colour, weight) {
  a <- grDevices::col2rgb(colour)[, 1]
  grDevices::rgb(t(round(a * (1 - weight) + 255 * weight)), maxColorValue = 255)
}

for (d in c(stats_dir, figures_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# Read a table written by a MATLAB step.
read_output <- function(file_name) {
  path <- file.path(output_dir, file_name)
  if (!file.exists(path)) {
    stop("File not found: ", path, ". Run the MATLAB step that writes it first.")
  }
  read.csv(path, stringsAsFactors = FALSE)
}

# Save a figure as PNG and PDF.
save_figure <- function(plot, name, width, height) {
  ggplot2::ggsave(file.path(figures_dir, paste0(name, ".png")), plot,
                  width = width, height = height, dpi = 300)
  ggplot2::ggsave(file.path(figures_dir, paste0(name, ".pdf")), plot,
                  width = width, height = height)
}
