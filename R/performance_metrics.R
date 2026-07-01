point_metrics <- function(observed, predicted) {
  residuals <- as.numeric(observed) - as.numeric(predicted)
  c(MSE = mean(residuals^2), RMSE = sqrt(mean(residuals^2)), MAE = mean(abs(residuals)))
}

interval_score <- function(observed, lower, upper, alpha) {
  (upper - lower) +
    (2 / alpha) * (lower - observed) * (observed < lower) +
    (2 / alpha) * (observed - upper) * (observed > upper)
}

weighted_interval_score <- function(observed, paths, alphas) {
  scores <- numeric(length(observed))
  for (index in seq_along(observed)) {
    draws <- paths[index, ]
    median_prediction <- safe_quantile(draws, 0.50)
    total <- 0.5 * abs(observed[index] - median_prediction)
    for (alpha in alphas) {
      lower <- safe_quantile(draws, alpha / 2)
      upper <- safe_quantile(draws, 1 - alpha / 2)
      total <- total + (alpha / 2) * interval_score(observed[index], lower, upper, alpha)
    }
    scores[index] <- total / (length(alphas) + 0.5)
  }
  mean(scores)
}

coverage_width_metrics <- function(observed, paths, levels) {
  result <- numeric(0)
  for (level in levels) {
    alpha <- 1 - level
    lower <- apply(paths, 1, safe_quantile, probability = alpha / 2)
    upper <- apply(paths, 1, safe_quantile, probability = 1 - alpha / 2)
    label <- sprintf("%02d", round(100 * level))
    result[paste0("Coverage", label)] <- mean(observed >= lower & observed <= upper)
    result[paste0("IntervalWidth", label)] <- mean(upper - lower)
    result[paste0("IntervalScore", label)] <- mean(interval_score(observed, lower, upper, alpha))
  }
  result
}

summarize_predictive_performance <- function(observed, paths, coverage_levels, wis_alphas) {
  observed <- as.numeric(observed)
  paths <- as.matrix(paths)
  if (nrow(paths) != length(observed)) stop("Predictive paths do not match observations.", call. = FALSE)
  median_prediction <- apply(paths, 1, safe_quantile, probability = 0.50)
  c(
    point_metrics(observed, median_prediction),
    coverage_width_metrics(observed, paths, coverage_levels),
    WIS = weighted_interval_score(observed, paths, wis_alphas)
  )
}

randomized_pit <- function(observed, draws, seed = 1L) {
  draws <- as.numeric(draws)
  draws <- draws[is.finite(draws)]
  if (length(draws) == 0L) return(NA_real_)
  set.seed(seed)
  below <- sum(draws < observed)
  equal <- sum(draws == observed)
  (below + stats::runif(1) * equal + 1) / (length(draws) + 2)
}

monte_carlo_summary <- function(data, grouping_columns, metric_columns) {
  keys <- do.call(paste, c(data[grouping_columns], sep = "||"))
  groups <- split(seq_len(nrow(data)), keys)
  rows <- list()
  row_index <- 1L
  for (indices in groups) {
    group_values <- data[indices[1], grouping_columns, drop = FALSE]
    for (metric in metric_columns) {
      values <- data[indices, metric]
      values <- values[is.finite(values)]
      if (length(values) == 0L) next
      standard_error <- if (length(values) > 1L) stats::sd(values) / sqrt(length(values)) else NA_real_
      rows[[row_index]] <- data.frame(
        group_values,
        metric = metric,
        mean = mean(values),
        standard_deviation = safe_sd(values),
        monte_carlo_standard_error = standard_error,
        q25 = safe_quantile(values, 0.25),
        median = safe_quantile(values, 0.50),
        q75 = safe_quantile(values, 0.75),
        mc_confidence_lower = if (is.finite(standard_error)) mean(values) - 1.96 * standard_error else NA_real_,
        mc_confidence_upper = if (is.finite(standard_error)) mean(values) + 1.96 * standard_error else NA_real_,
        replications = length(values),
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1L
    }
  }
  bind_rows_safe(rows)
}

paired_method_summary <- function(data, identifiers, grouping_columns, metric_columns) {
  lad <- data[data$loss == "LAD", c(identifiers, metric_columns), drop = FALSE]
  lsq <- data[data$loss == "LSQ", c(identifiers, metric_columns), drop = FALSE]
  names(lad)[match(metric_columns, names(lad))] <- paste0(metric_columns, "_LAD")
  names(lsq)[match(metric_columns, names(lsq))] <- paste0(metric_columns, "_LSQ")
  paired <- merge(lad, lsq, by = identifiers, all = FALSE)
  keys <- do.call(paste, c(paired[grouping_columns], sep = "||"))
  groups <- split(seq_len(nrow(paired)), keys)
  rows <- list()
  row_index <- 1L
  for (indices in groups) {
    group_values <- paired[indices[1], grouping_columns, drop = FALSE]
    for (metric in metric_columns) {
      difference <- paired[indices, paste0(metric, "_LAD")] - paired[indices, paste0(metric, "_LSQ")]
      difference <- difference[is.finite(difference)]
      if (length(difference) == 0L) next
      standard_error <- if (length(difference) > 1L) stats::sd(difference) / sqrt(length(difference)) else NA_real_
      rows[[row_index]] <- data.frame(
        group_values,
        metric = metric,
        mean_difference_LAD_minus_LSQ = mean(difference),
        monte_carlo_standard_error = standard_error,
        confidence_lower = if (is.finite(standard_error)) mean(difference) - 1.96 * standard_error else NA_real_,
        confidence_upper = if (is.finite(standard_error)) mean(difference) + 1.96 * standard_error else NA_real_,
        proportion_LAD_lower = mean(difference < 0),
        replications = length(difference),
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1L
    }
  }
  bind_rows_safe(rows)
}

metric_target_table <- function() {
  data.frame(
    metric = c("MSE", "MAE", "WIS", "Coverage", "Interval width"),
    statistical_target = c(
      "Conditional mean / squared-error accuracy",
      "Conditional median / absolute-error accuracy",
      "Full predictive distribution",
      "Calibration of predictive intervals",
      "Sharpness of predictive intervals"
    ),
    interpretation = c(
      "Penalizes large point errors quadratically",
      "Penalizes point errors linearly",
      "Balances interval calibration and sharpness across levels",
      "Fraction of observations contained in the stated interval",
      "Average width of the stated interval"
    ),
    expected_advantage = c(
      "LSQ is aligned with this criterion",
      "LAD is aligned with this criterion",
      "Depends on point fit and uncertainty method",
      "Depends on uncertainty calibration",
      "Narrower is better only when coverage remains adequate"
    ),
    stringsAsFactors = FALSE
  )
}
