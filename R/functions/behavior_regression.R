# Relation between the SMI and the behavioral measures: forward stepwise
# regression with cross-validation, bootstrap and assumption checks.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# Display name of a predictor column ("parent_rIFG" becomes "Parent rIFG SMI").
predictor_label <- function(predictor) {
  parts <- strsplit(predictor, "_", fixed = TRUE)
  vapply(parts, function(x) paste0(toupper(substr(x[1], 1, 1)), substring(x[1], 2), " ", x[2], " SMI"),
         character(1))
}

# Leave-one-out cross-validation of a linear model.
loocv <- function(data, target, predictors) {
  n <- nrow(data)
  model_formula <- as.formula(paste(target, "~", paste(predictors, collapse = " + ")))
  predictions <- numeric(n)
  for (i in seq_len(n)) {
    predictions[i] <- predict(lm(model_formula, data = data[-i, ]), newdata = data[i, ])
  }
  actual <- data[[target]]
  list(predictions = predictions,
       rmse = sqrt(mean((actual - predictions)^2)),
       mae = mean(abs(actual - predictions)),
       r_squared = cor(actual, predictions)^2)
}

# Bootstrap of the coefficients: dyads are resampled with replacement.
# Returns the mean and the 2.5% and 97.5% quantiles of every coefficient.
bootstrap_coefficients <- function(data, target, predictors, n_resamples) {
  n <- nrow(data)
  model_formula <- as.formula(paste(target, "~", paste(predictors, collapse = " + ")))
  coefficients <- matrix(NA, nrow = n_resamples, ncol = length(predictors) + 1,
                         dimnames = list(NULL, c("(Intercept)", predictors)))
  for (i in seq_len(n_resamples)) {
    resample <- data[sample(1:n, n, replace = TRUE), ]
    coefficients[i, ] <- coef(lm(model_formula, data = resample))
  }
  data.frame(predictor = colnames(coefficients),
             bootstrap_mean = apply(coefficients, 2, mean, na.rm = TRUE),
             bootstrap_ci_low = apply(coefficients, 2, quantile, 0.025, na.rm = TRUE),
             bootstrap_ci_high = apply(coefficients, 2, quantile, 0.975, na.rm = TRUE),
             stringsAsFactors = FALSE, row.names = NULL)
}

# Analysis of one behavioral measure.
#
# data:       one row per dyad with the target and the predictor columns.
# target:     name of the column of the behavioral measure.
# predictors: names of the candidate predictor columns.
#
# Steps: correlation of every candidate predictor with the target; forward
# stepwise selection by AIC, starting from the model without predictors;
# for the selected model: F-test, effect sizes, leave-one-out
# cross-validation, coefficients with confidence intervals (estimate plus
# or minus 1.96 standard errors, and bootstrap), normality of the residuals
# (Shapiro-Wilk), homoscedasticity (Breusch-Pagan), and influential dyads
# (Cook's distance above 4 / n) with the change of the coefficients when
# they are left out.
behavior_regression <- function(data, target, predictors, n_resamples) {
  # Correlations of the single predictors
  univariate <- bind_rows(lapply(predictors, function(predictor) {
    test <- cor.test(data[[predictor]], data[[target]])
    data.frame(target = target, predictor = predictor, n = nrow(data),
               pearson_r = unname(test$estimate), t = unname(test$statistic),
               df = unname(test$parameter), p = test$p.value,
               r_squared = unname(test$estimate)^2, stringsAsFactors = FALSE)
  }))

  # Forward stepwise selection by AIC
  null_model <- lm(as.formula(paste(target, "~ 1")), data = data)
  full_formula <- as.formula(paste(target, "~", paste(predictors, collapse = " + ")))
  selected_model <- step(null_model, scope = list(lower = null_model, upper = full_formula),
                         direction = "forward", trace = FALSE, k = 2)
  selected <- names(coef(selected_model))[-1]
  univariate$selected_by_stepwise <- univariate$predictor %in% selected

  model_row <- data.frame(target = target, n = nrow(data), n_selected = length(selected),
                          selected = paste(selected, collapse = " + "),
                          aic_null_model = AIC(null_model), aic_selected_model = AIC(selected_model),
                          stringsAsFactors = FALSE)
  if (length(selected) == 0) {
    return(list(univariate = univariate, model = model_row, coefficients = NULL,
                selected = selected, fit = selected_model, loocv_predictions = NULL))
  }

  model_summary <- summary(selected_model)
  f <- model_summary$fstatistic
  cv <- loocv(data, target, selected)

  # Assumption checks
  shapiro <- shapiro.test(residuals(selected_model))
  breusch_pagan <- car::ncvTest(selected_model)
  cooks <- cooks.distance(selected_model)
  cooks_threshold <- 4 / nrow(data)
  influential <- which(cooks > cooks_threshold)
  max_change <- NA
  if (length(influential) > 0) {
    without <- lm(formula(selected_model), data = data[-influential, ])
    max_change <- max(abs((coef(without)[-1] - coef(selected_model)[-1]) / coef(selected_model)[-1]) * 100)
  }

  model_row <- cbind(model_row, data.frame(
    r_squared = model_summary$r.squared,
    adj_r_squared = model_summary$adj.r.squared,
    f = unname(f[1]), f_df1 = unname(f[2]), f_df2 = unname(f[3]),
    p_model = unname(pf(f[1], f[2], f[3], lower.tail = FALSE)),
    cohens_f2 = model_summary$r.squared / (1 - model_summary$r.squared),
    loocv_r_squared = cv$r_squared, loocv_rmse = cv$rmse, loocv_mae = cv$mae,
    retention_percent = 100 * cv$r_squared / model_summary$r.squared,
    shapiro_w = unname(shapiro$statistic), shapiro_p = shapiro$p.value,
    breusch_pagan_chisq = breusch_pagan$ChiSquare, breusch_pagan_p = breusch_pagan$p,
    cooks_threshold = cooks_threshold, n_influential = length(influential),
    max_cooks_d = max(cooks),
    max_coefficient_change_percent_without_influential = max_change))

  # Coefficients of the selected predictors
  coefficient_table <- model_summary$coefficients[selected, , drop = FALSE]
  coefficients <- data.frame(
    target = target, predictor = selected,
    coefficient = coefficient_table[, "Estimate"],
    std_error = coefficient_table[, "Std. Error"],
    t = coefficient_table[, "t value"],
    p = coefficient_table[, "Pr(>|t|)"],
    stringsAsFactors = FALSE, row.names = NULL)
  coefficients$p_fdr_within_target <- p.adjust(coefficients$p, method = "fdr")
  coefficients$ci_low  <- coefficients$coefficient - 1.96 * coefficients$std_error
  coefficients$ci_high <- coefficients$coefficient + 1.96 * coefficients$std_error
  coefficients <- merge(coefficients, bootstrap_coefficients(data, target, selected, n_resamples),
                        by = "predictor", sort = FALSE)
  coefficients <- coefficients[, c("target", setdiff(names(coefficients), "target"))]

  list(univariate = univariate, model = model_row, coefficients = coefficients,
       selected = selected, fit = selected_model, loocv_predictions = cv$predictions)
}

# Scatter plots of one behavioral measure against every candidate
# predictor, with the regression line and its confidence band. A predictor
# that the stepwise procedure selected is marked with asterisks by the
# p-value of its coefficient.
plot_behavior_scatter <- function(data, target, predictors, regression) {
  panels <- lapply(predictors, function(predictor) {
    role <- strsplit(predictor, "_", fixed = TRUE)[[1]][1]
    point_colour <- role_colours[[role]]
    line_colour  <- c(parent = "#5A0092", child = "#2A9289")[[role]]
    test <- cor.test(data[[predictor]], data[[target]])

    stars <- ""
    if (predictor %in% regression$selected) {
      p_coefficient <- regression$coefficients$p[regression$coefficients$predictor == predictor]
      stars <- if (p_coefficient < 0.001) " ***" else if (p_coefficient < 0.01) " **" else
        if (p_coefficient < 0.05) " *" else ""
    }

    ggplot(data, aes(x = .data[[predictor]], y = .data[[target]])) +
      geom_point(size = 3, alpha = 0.7, colour = point_colour) +
      geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = line_colour,
                  fill = paste0(point_colour, "40"), alpha = 0.3) +
      labs(title = paste0("Neural Predictor: ", predictor_label(predictor), stars),
           subtitle = paste("r =", round(unname(test$estimate), 3),
                            "| R\u00b2 =", round(unname(test$estimate)^2, 3),
                            "| p =", format.pval(test$p.value, digits = 3)),
           x = predictor_label(predictor), y = behavior_measures[[target]]) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
            plot.subtitle = element_text(hjust = 0.5, size = 10),
            axis.title = element_text(face = "bold"),
            panel.grid.minor = element_blank())
  })
  patchwork::wrap_plots(panels, nrow = 1)
}
