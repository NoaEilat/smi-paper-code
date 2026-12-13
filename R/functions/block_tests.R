# Comparison of the SMI between two blocks of trials, and its figure.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# Paired t-tests between the two blocks, one per role and region, with FDR
# correction (Benjamini-Hochberg) across all tests and the paired Hedges g.
# The difference is the second block minus the first.
#
# block_table: one row per block, dyad, role and region
#              (columns block, dyad_id, role, roi, smi).
block_paired_tests <- function(block_table) {
  wide <- block_table %>%
    select(dyad_id, role, roi, block, smi) %>%
    pivot_wider(names_from = block, values_from = smi) %>%
    rename(first = all_of(blocks[1]), second = all_of(blocks[2])) %>%
    mutate(difference = second - first)
  stopifnot(all(is.finite(wide$difference)))

  # Paired Hedges g: the mean difference in units of the between-dyad
  # standard deviation, with the small-sample correction.
  paired_g <- function(second, first) {
    res <- effsize::cohen.d(second, first, paired = TRUE, within = TRUE, hedges.correction = TRUE)
    c(g = unname(res$estimate), low = unname(res$conf.int[1]), high = unname(res$conf.int[2]))
  }

  wide %>%
    group_by(role, roi) %>%
    summarise(n_dyads = n(),
              first_mean = mean(first), first_sd = sd(first),
              second_mean = mean(second), second_sd = sd(second),
              mean_difference = mean(difference), sd_difference = sd(difference),
              hedges_g = paired_g(second, first)[["g"]],
              hedges_g_ci_low = paired_g(second, first)[["low"]],
              hedges_g_ci_high = paired_g(second, first)[["high"]],
              .groups = "drop") %>%
    mutate(se_difference = sd_difference / sqrt(n_dyads),
           df = n_dyads - 1,
           t = mean_difference / se_difference,
           ci_low = mean_difference - qt(0.975, df) * se_difference,
           ci_high = mean_difference + qt(0.975, df) * se_difference,
           p = 2 * pt(-abs(t), df),
           p_fdr = p.adjust(p, method = "BH"),
           role = factor(role, levels = roles),
           roi = factor(roi, levels = roi_order)) %>%
    arrange(role, roi) %>%
    select(role, roi, n_dyads, first_mean, first_sd, second_mean, second_sd,
           mean_difference, ci_low, ci_high, t, df, p, p_fdr,
           hedges_g, hedges_g_ci_low, hedges_g_ci_high)
}

# Repeated-measures ANOVA per role with block and region as within-dyad
# factors: Greenhouse-Geisser correction, generalized eta squared, and FDR
# correction of every effect across the two roles.
block_rm_anova <- function(block_table) {
  one_role <- function(current_role) {
    d <- block_table %>%
      filter(role == current_role) %>%
      mutate(dyad_id = factor(dyad_id),
             block = factor(block, levels = blocks),
             roi = factor(roi, levels = roi_order))
    stopifnot(all(is.finite(d$smi)), !anyNA(d$block), !anyNA(d$roi),
              all(table(d$dyad_id) == length(blocks) * length(roi_order)))
    fit <- suppressMessages(afex::aov_ez(id = "dyad_id", dv = "smi", data = as.data.frame(d),
                                         within = c("block", "roi"),
                                         anova_table = list(correction = "GG", es = "ges"),
                                         include_aov = FALSE))
    tab <- fit$anova_table
    data.frame(role = current_role, effect = rownames(tab), n_dyads = nlevels(d$dyad_id),
               df_num = tab[["num Df"]], df_den = tab[["den Df"]], f = tab[["F"]],
               p = tab[["Pr(>F)"]], ges = tab[["ges"]], stringsAsFactors = FALSE)
  }
  bind_rows(lapply(roles, one_role)) %>%
    group_by(effect) %>%
    mutate(p_fdr_across_roles = p.adjust(p, method = "BH")) %>%
    ungroup() %>%
    mutate(role = factor(role, levels = roles),
           effect = factor(effect, levels = c("block", "roi", "block:roi"))) %>%
    arrange(effect, role) %>%
    select(effect, role, n_dyads, df_num, df_den, f, p, p_fdr_across_roles, ges)
}

# Mean SMI with SEM per region in the two blocks, one panel per role. The
# first block is drawn in a lighter tint of the role colour.
plot_smi_by_block <- function(block_table) {
  pd <- position_dodge(width = 0.8)
  keys <- as.vector(outer(roles, blocks, paste, sep = "."))
  keys <- keys[order(match(sub("\\..*", "", keys), roles))]
  fill_values <- setNames(
    c(lighter(role_colours[["parent"]], 0.55), role_colours[["parent"]],
      lighter(role_colours[["child"]], 0.55), role_colours[["child"]]), keys)
  d <- block_table %>%
    group_by(role, roi, block) %>%
    summarise(mean = mean(smi), se = sd(smi) / sqrt(n()), .groups = "drop") %>%
    mutate(role = factor(role, levels = roles),
           roi = factor(roi, levels = roi_order),
           block = factor(block, levels = blocks),
           fill_key = factor(paste(role, block, sep = "."), levels = keys))
  ggplot(d, aes(x = roi, y = mean, fill = fill_key, colour = role, group = block)) +
    geom_col(position = pd, width = 0.7, linewidth = 0.3) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), position = pd,
                  width = 0.2, linewidth = 0.5, colour = "gray20") +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "gray50") +
    facet_wrap(~ role, nrow = 1, labeller = as_labeller(role_labels)) +
    scale_fill_manual(values = fill_values, breaks = keys, drop = FALSE,
                      labels = paste0(rep(role_labels[roles], each = length(blocks)), ": ", blocks),
                      guide = guide_legend(nrow = 1, override.aes = list(colour = NA))) +
    scale_colour_manual(values = role_colours, guide = "none") +
    labs(x = NULL, y = expression("Synchrony Modulation Index (SMI), mean" %+-% "SEM")) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_blank(), legend.position = "bottom",
          panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.text = element_text(face = "bold", size = 12),
          axis.text.x = element_text(angle = 45, hjust = 1))
}
