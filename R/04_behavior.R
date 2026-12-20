# SMI and behavior: does the SMI of the seed regions predict the movement
# coordination of the dyad? Forward stepwise regression for each
# behavioral measure, with cross-validation, bootstrap and assumption
# checks, and scatter plots; for HbO and HbR.
#
# The candidate predictors of a signal are the SMI of the seeds whose
# specificity ANOVA is significant after FDR correction (output of
# 03_specificity.R).
#
# Reads   output/behavior_per_dyad.csv              (MATLAB step 5)
#         output/smi_<signal>.csv                   (MATLAB step 2)
#         output/stats/specificity_anova_<signal>.csv (03_specificity.R)
# Writes  output/stats/behavior_correlations_<signal>.csv
#         output/stats/behavior_models_<signal>.csv
#         output/stats/behavior_coefficients_<signal>.csv
#         output/figures/behavior_<measure>_<signal>
#
# Run from the R folder:  Rscript 04_behavior.R

source("config.R")
source(file.path("functions", "behavior_regression.R"))

behavior <- read_output("behavior_per_dyad.csv")

for (signal in signals) {
  anova_file <- file.path(stats_dir, sprintf("specificity_anova_%s.csv", signal))
  if (!file.exists(anova_file)) {
    cat(sprintf("%s: no specificity analysis, no behavior analysis\n", signal))
    next
  }
  anova <- read.csv(anova_file, stringsAsFactors = FALSE)
  predictors <- anova$seed[anova$p_fdr_across_seeds < 0.05]
  predictors <- predictors[order(match(sub("_.*", "", predictors), roles))]
  if (length(predictors) == 0) {
    cat(sprintf("%s: no seed with a significant specificity ANOVA, no behavior analysis\n", signal))
    next
  }

  # One row per dyad: the behavioral measures and the SMI of the seeds.
  smi <- read_output(sprintf("smi_%s.csv", signal))
  data <- behavior[order(behavior$dyad_id), c("dyad_id", names(behavior_measures))]
  for (predictor in predictors) {
    parts <- strsplit(predictor, "_", fixed = TRUE)[[1]]
    one <- smi[smi$role == parts[1] & smi$roi == parts[2], c("dyad_id", "smi")]
    data[[predictor]] <- one$smi[match(data$dyad_id, one$dyad_id)]
  }
  stopifnot(!anyNA(data))

  # The seed is set once per signal; the bootstrap of the measures follows
  # in the order of behavior_measures.
  set.seed(bootstrap_seed)
  results <- lapply(names(behavior_measures), function(target) {
    behavior_regression(data, target, predictors, bootstrap_n_resamples)
  })
  names(results) <- names(behavior_measures)

  write.csv(bind_rows(lapply(results, `[[`, "univariate")),
            file.path(stats_dir, sprintf("behavior_correlations_%s.csv", signal)), row.names = FALSE)
  write.csv(bind_rows(lapply(results, `[[`, "model")),
            file.path(stats_dir, sprintf("behavior_models_%s.csv", signal)), row.names = FALSE)
  coefficients <- bind_rows(lapply(results, `[[`, "coefficients"))
  write.csv(coefficients, file.path(stats_dir, sprintf("behavior_coefficients_%s.csv", signal)),
            row.names = FALSE)

  for (target in names(behavior_measures)) {
    save_figure(plot_behavior_scatter(data, target, predictors, results[[target]]),
                sprintf("behavior_%s_%s", target, signal), 6 * length(predictors), 5)
  }

  for (target in names(behavior_measures)) {
    cat(sprintf("%s, %s: selected %s\n", signal, behavior_measures[[target]],
                if (length(results[[target]]$selected) > 0)
                  paste(predictor_label(results[[target]]$selected), collapse = ", ") else "no predictor"))
  }
}
