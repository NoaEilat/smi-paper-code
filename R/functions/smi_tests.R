# Tests of the SMI against zero, and their figures.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# One-sample t-tests of the SMI against zero for every region and role,
# with FDR correction (Benjamini-Hochberg) across all tests of the table,
# Hedges g, the 95% confidence interval of the standardized mean (columns
# g_ci_low and g_ci_high), and the mean with SEM and 95% confidence interval.
#
# smi_table: one row per dyad, role and region (columns dyad_id, role, roi, smi).
# Returns one row per region and role.
smi_tests_against_zero <- function(smi_table) {
  stopifnot(all(c("dyad_id", "role", "roi", "smi") %in% names(smi_table)))
  d <- smi_table %>%
    transmute(dyad_id = factor(dyad_id),
              role = factor(role, levels = roles),
              roi = factor(roi, levels = roi_order),
              smi = smi)
  stopifnot(!anyNA(d$role), !anyNA(d$roi))

  # t-tests and FDR correction. The p-values are corrected as returned by
  # rstatix::t_test, which rounds them to three significant digits.
  tests <- d %>%
    group_by(roi, role) %>%
    rstatix::t_test(smi ~ 1, mu = 0) %>%
    ungroup() %>%
    rstatix::adjust_pvalue(method = "fdr") %>%
    rstatix::add_significance()

  # Mean, SEM, 95% confidence interval of the mean, and Hedges g: the
  # standardized mean (mean / SD) multiplied by the small-sample correction
  # factor for one sample, with df = n - 1.
  summary <- d %>%
    group_by(roi, role) %>%
    summarise(mean = mean(smi),
              sd = sd(smi),
              n_obs = n(),
              se = sd / sqrt(n_obs),
              ci_low = mean - qt(0.975, n_obs - 1) * se,
              ci_high = mean + qt(0.975, n_obs - 1) * se,
              d_raw = mean / sd,
              .groups = "drop") %>%
    mutate(hedges_g = d_raw * hedges_correction(n_obs - 1))

  # 95% confidence interval of the population standardized mean.
  g_ci <- mapply(standardized_mean_ci, summary$d_raw, summary$n_obs)
  summary$g_ci_low  <- g_ci["low", ]
  summary$g_ci_high <- g_ci["high", ]

  tests %>%
    select(roi, role, n, t = statistic, df, p, p_fdr = p.adj, significance = p.adj.signif) %>%
    left_join(summary %>% select(roi, role, mean, sd, se, ci_low, ci_high,
                                 hedges_g, g_ci_low, g_ci_high),
              by = c("roi", "role")) %>%
    arrange(roi, role) %>%
    select(roi, role, n, mean, sd, se, ci_low, ci_high, t, df, p, p_fdr, significance,
           hedges_g, g_ci_low, g_ci_high)
}

# Small-sample correction factor of Hedges g for df degrees of freedom, in
# its exact form: gamma(df / 2) / (sqrt(df / 2) * gamma((df - 1) / 2)).
hedges_correction <- function(df) {
  exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
}

# Confidence interval of the population standardized mean of one sample, by
# inversion of the noncentral t distribution. The observed t = d * sqrt(n)
# follows a noncentral t distribution with n - 1 degrees of freedom; the
# limits are the standardized means for which the observed t is the upper
# and the lower (1 - conf_level) / 2 quantile.
#
# d: observed standardized mean (mean / SD); n: number of observations.
standardized_mean_ci <- function(d, n, conf_level = 0.95) {
  t_observed <- d * sqrt(n)
  df <- n - 1
  alpha <- 1 - conf_level
  distance <- function(ncp, p) suppressWarnings(pt(t_observed, df, ncp)) - p
  search <- c(t_observed - 10 - abs(t_observed), t_observed + 10 + abs(t_observed))
  low  <- uniroot(distance, search, p = 1 - alpha / 2, tol = 1e-12)$root
  high <- uniroot(distance, search, p = alpha / 2, tol = 1e-12)$root
  c(low = low / sqrt(n), high = high / sqrt(n))
}

# Asterisks for FDR-corrected p < .05; nothing for the other tests.
significance_stars <- function(significance) {
  ifelse(significance %in% c("ns", ""), "", as.character(significance))
}

# Mean SMI with SEM per region and role, as points with error bars.
plot_smi_mean_sem_points <- function(stats) {
  pd <- position_dodge(width = 0.8)
  d <- stats %>%
    mutate(star_y = if_else(mean >= 0, mean + se + 0.02, mean - se - 0.02))
  ggplot(d, aes(x = roi, y = mean, colour = role, shape = role)) +
    geom_point(position = pd, size = 3) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), position = pd, width = 0.2) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "gray50") +
    geom_text(aes(y = star_y, label = significance), position = pd, size = 4, fontface = "bold") +
    coord_flip() +
    scale_colour_manual(values = role_colours) +
    labs(x = "ROI", y = "Synchrony Modulation Index (SMI)") +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_blank(), legend.position = "bottom")
}

# Mean SMI with SEM per region and role, as bars.
plot_smi_mean_sem_bars <- function(stats) {
  pd <- position_dodge(width = 0.8)
  d <- stats %>%
    mutate(star = significance_stars(significance),
           star_y = ifelse(mean >= 0, mean + se + 0.012, mean - se - 0.022))
  ggplot(d, aes(x = roi, y = mean, fill = role, group = role)) +
    geom_col(position = pd, width = 0.7) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), position = pd,
                  width = 0.2, linewidth = 0.5, colour = "gray20") +
    geom_text(aes(y = star_y, label = star), position = pd, size = 5, fontface = "bold") +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "gray50") +
    scale_fill_manual(values = role_colours, labels = role_labels) +
    labs(x = NULL, y = expression("Synchrony Modulation Index (SMI), mean" %+-% "SEM")) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_blank(), legend.position = "bottom",
          panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))
}

# Hedges g per region and role, as bars.
plot_smi_hedges_g_bars <- function(stats) {
  pd <- position_dodge(width = 0.8)
  d <- stats %>%
    mutate(star_y = if_else(hedges_g >= 0, hedges_g + 0.05, hedges_g - 0.05))
  ggplot(d, aes(x = roi, y = hedges_g, fill = role, colour = role)) +
    geom_col(position = pd, width = 0.7, linewidth = 0.3) +
    geom_text(aes(y = star_y, label = significance), position = pd, size = 4, fontface = "bold") +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "gray50") +
    scale_fill_manual(values = role_colours) +
    scale_colour_manual(values = role_colours, guide = "none") +
    labs(x = NULL, y = "Hedges g") +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.title = element_blank(), legend.position = "bottom")
}
