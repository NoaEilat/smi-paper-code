# Specificity analysis: is the modulation by the inter-brain synchrony of a
# seed region specific to the seed region itself?

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# Order of the target regions in the figure.
specificity_roi_order <- c("rDLPFC", "rIFG", "rIPL", "mPFC", "lIPL", "lIFG", "lDLPFC")

# All statistics of the specificity analysis for a set of seeds.
#
# scores: one row per dyad, role, seed region and target region
#         (columns dyad_id, role, seed_roi, target_roi, score).
# seeds:  data frame with the columns role and roi: the seeds to analyze.
#
# For every seed, the scores of the participant with the role of the seed
# are used. Steps:
#   1. Outliers: a score is flagged when it lies more than 1.5 interquartile
#      ranges outside the quartiles of its seed and target region. A dyad
#      with more than 3 flagged scores in a seed is left out of that seed.
#   2. Repeated-measures ANOVA over the target regions, per seed, with
#      Greenhouse-Geisser correction and generalized eta squared; FDR
#      correction (Benjamini-Hochberg) across the seeds.
#   3. Test of every target region against zero, FDR-corrected within the seed.
#   4. For seeds with a significant ANOVA: paired contrasts of the seed
#      region against every other region, with the paired Hedges g,
#      FDR-corrected within the seed.
specificity_statistics <- function(scores, seeds) {
  long <- bind_rows(lapply(seq_len(nrow(seeds)), function(i) {
    scores %>%
      filter(role == seeds$role[i], seed_roi == seeds$roi[i]) %>%
      mutate(seed = paste(seeds$role[i], seeds$roi[i], sep = "_"))
  })) %>%
    select(seed, role, seed_roi, dyad_id, target_roi, score)

  # 1. Outliers
  flagged <- long %>%
    group_by(seed, target_roi) %>%
    mutate(is_outlier = rstatix::is_outlier(score)) %>%
    ungroup()
  dropped <- flagged %>%
    group_by(seed, dyad_id) %>%
    summarise(n_flagged = sum(is_outlier), .groups = "drop") %>%
    filter(n_flagged > 3)
  clean <- flagged %>%
    anti_join(dropped, by = c("seed", "dyad_id")) %>%
    select(-is_outlier) %>%
    group_by(seed, dyad_id) %>%
    filter(n_distinct(target_roi) == length(roi_order)) %>%
    ungroup()

  # 2. Repeated-measures ANOVA per seed
  anova <- clean %>%
    mutate(dyad_id = factor(dyad_id)) %>%
    group_by(seed) %>%
    rstatix::anova_test(dv = score, wid = dyad_id, within = target_roi, effect.size = "ges") %>%
    rstatix::get_anova_table(correction = "GG") %>%
    ungroup() %>%
    as.data.frame() %>%
    filter(Effect == "target_roi") %>%
    mutate(p_fdr_across_seeds = p.adjust(p, method = "BH")) %>%
    left_join(clean %>% group_by(seed) %>% summarise(n_dyads = n_distinct(dyad_id), .groups = "drop"),
              by = "seed") %>%
    select(seed, n_dyads, df_num = DFn, df_den = DFd, f = F, p, ges, p_fdr_across_seeds)
  significant_seeds <- anova$seed[anova$p_fdr_across_seeds < 0.05]

  # 3. Tests against zero
  zero_tests <- clean %>%
    group_by(seed, target_roi) %>%
    summarise(mean = mean(score),
              se = sd(score) / sqrt(n()),
              t = mean(score) / (sd(score) / sqrt(n())),
              df = n() - 1,
              p = 2 * pt(abs(t), df, lower.tail = FALSE),
              .groups = "drop") %>%
    group_by(seed) %>%
    mutate(p_fdr = p.adjust(p, method = "BH")) %>%
    ungroup() %>%
    mutate(is_seed_roi = target_roi == sub(".*_", "", seed))

  # 4. Contrasts of the seed region against the other regions
  contrasts <- bind_rows(lapply(significant_seeds, function(current_seed) {
    seed_roi <- sub(".*_", "", current_seed)
    wide <- clean %>%
      filter(seed == current_seed) %>%
      select(dyad_id, target_roi, score) %>%
      pivot_wider(names_from = target_roi, values_from = score)
    others <- setdiff(roi_order, seed_roi)
    bind_rows(lapply(others, function(other) {
      t_res <- t.test(wide[[seed_roi]] - wide[[other]], mu = 0)
      g_res <- effsize::cohen.d(wide[[seed_roi]], wide[[other]], paired = TRUE, within = TRUE,
                                hedges.correction = TRUE)
      data.frame(seed = current_seed, seed_roi = seed_roi, other_roi = other,
                 t = unname(t_res$statistic), df = unname(t_res$parameter), p = t_res$p.value,
                 hedges_g = unname(g_res$estimate), g_ci_low = unname(g_res$conf.int[1]),
                 g_ci_high = unname(g_res$conf.int[2]), stringsAsFactors = FALSE)
    })) %>%
      mutate(p_fdr = p.adjust(p, method = "BH"))
  }))

  list(clean = clean, dropped = dropped, anova = anova, significant_seeds = significant_seeds,
       zero_tests = zero_tests, contrasts = contrasts)
}

# Mean specificity score with SEM per target region, one panel per seed.
# The seed region is drawn in the full role colour, the other regions in a
# lighter tone. Brackets mark the contrasts with FDR-corrected p < .05.
plot_specificity <- function(statistics, seeds_to_draw) {
  means <- statistics$clean %>%
    filter(seed %in% seeds_to_draw) %>%
    group_by(seed, role, target_roi) %>%
    summarise(mean = mean(score), se = sd(score) / sqrt(n()), .groups = "drop") %>%
    mutate(is_seed_roi = target_roi == sub(".*_", "", seed),
           target_roi = factor(target_roi, levels = specificity_roi_order),
           fill_group = paste(ifelse(is_seed_roi, "seed", "other"), role, sep = "_"))

  strip_label <- function(seed_names) {
    sapply(seed_names, function(s) {
      parts <- strsplit(s, "_", fixed = TRUE)[[1]]
      paste0(parts[2], " SMI Specificity Measure Per Intra-Brain ROI\n(", parts[1], ")")
    })
  }

  figure <- ggplot(means, aes(target_roi, mean, fill = fill_group)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
    facet_wrap(~ seed, scales = "free_x", labeller = labeller(seed = strip_label)) +
    scale_fill_manual(
      values = c(seed_child = role_colours[["child"]],
                 other_child = scales::alpha(role_colours[["child"]], 0.35),
                 seed_parent = role_colours[["parent"]],
                 other_parent = scales::alpha(role_colours[["parent"]], 0.35)),
      labels = c(seed_child = "Seed ROI (child)", other_child = "Other ROI (child)",
                 seed_parent = "Seed ROI (parent)", other_parent = "Other ROI (parent)"),
      breaks = c("seed_child", "other_child", "seed_parent", "other_parent"),
      name = NULL) +
    labs(x = "Target Region of Interest", y = "SMI Specificity Measure") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "top", legend.text = element_text(size = 9),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(face = "bold"))

  brackets <- statistics$contrasts
  if (!is.null(brackets) && nrow(brackets) > 0) {
    brackets <- brackets %>%
      filter(seed %in% seeds_to_draw, p_fdr < 0.05) %>%
      mutate(group1 = seed_roi, group2 = other_roi,
             label = case_when(p_fdr < 0.001 ~ "***", p_fdr < 0.01 ~ "**", TRUE ~ "*")) %>%
      left_join(means %>% group_by(seed) %>% summarise(top = max(mean + se), .groups = "drop"),
                by = "seed") %>%
      group_by(seed) %>%
      mutate(y.position = top + 0.1 * top + (row_number() - 1) * 0.12 * top) %>%
      ungroup()
    if (nrow(brackets) > 0) {
      figure <- figure +
        ggpubr::stat_pvalue_manual(brackets, xmin = "group1", xmax = "group2", label = "label",
                                   y.position = "y.position", tip.length = 0.01,
                                   bracket.size = 0.5, inherit.aes = FALSE)
    }
  }
  figure
}
