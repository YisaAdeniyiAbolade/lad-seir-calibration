numerical_sensitivity_matrix <- function(fit, settings) {
  parameters <- fit$parameters
  times <- fit$interval_end_times
  baseline <- predict_from_fit(fit, times)
  maximum_time <- max(times)
  limits <- parameter_bounds(fit$driver, settings, max(fit$observations), maximum_time)
  free_names <- fit$free_parameters
  jacobian <- matrix(NA_real_, nrow = length(times), ncol = length(free_names))
  colnames(jacobian) <- free_names

  for (name in free_names) {
    range_width <- limits$upper[name] - limits$lower[name]
    step <- max(abs(parameters[name]) * settings$identifiability$finite_difference_relative_step,
                range_width * settings$identifiability$finite_difference_relative_step,
                1e-8)
    lower_value <- max(limits$lower[name], parameters[name] - step)
    upper_value <- min(limits$upper[name], parameters[name] + step)
    if (upper_value <= lower_value) next
    lower_parameters <- parameters
    upper_parameters <- parameters
    lower_parameters[name] <- lower_value
    upper_parameters[name] <- upper_value
    lower_prediction <- tryCatch(
      model_interval_incidence(lower_parameters, fit$driver, times, settings),
      error = function(e) rep(NA_real_, length(times))
    )
    upper_prediction <- tryCatch(
      model_interval_incidence(upper_parameters, fit$driver, times, settings),
      error = function(e) rep(NA_real_, length(times))
    )
    jacobian[, name] <- (upper_prediction - lower_prediction) / (upper_value - lower_value)
  }

  scale_values <- limits$upper[free_names] - limits$lower[free_names]
  scaled <- sweep(jacobian, 2, scale_values, `*`)
  list(raw = jacobian, scaled = scaled, baseline = baseline, parameter_scales = scale_values)
}

identifiability_diagnostics <- function(fit, settings) {
  sensitivity <- numerical_sensitivity_matrix(fit, settings)
  complete_columns <- apply(sensitivity$scaled, 2, function(x) all(is.finite(x)))
  matrix_used <- sensitivity$scaled[, complete_columns, drop = FALSE]
  if (ncol(matrix_used) == 0L) {
    singular_values <- numeric(0)
    condition_number <- Inf
    effective_rank <- 0L
  } else {
    singular_values <- svd(matrix_used, nu = 0, nv = 0)$d
    threshold <- max(singular_values) * settings$identifiability$singular_value_tolerance
    effective_rank <- sum(singular_values > threshold)
    condition_number <- if (min(singular_values) <= 0) Inf else max(singular_values) / min(singular_values)
  }
  summary <- data.frame(
    driver = fit$driver,
    loss = fit$loss,
    number_of_free_parameters = length(fit$free_parameters),
    effective_rank = effective_rank,
    largest_scaled_singular_value = if (length(singular_values)) max(singular_values) else NA_real_,
    smallest_scaled_singular_value = if (length(singular_values)) min(singular_values) else NA_real_,
    scaled_condition_number = condition_number,
    log10_condition_number = if (is.finite(condition_number)) log10(condition_number) else Inf,
    stringsAsFactors = FALSE
  )
  singular_value_table <- data.frame(
    singular_value_index = seq_along(singular_values),
    scaled_singular_value = singular_values,
    relative_to_largest = if (length(singular_values)) singular_values / max(singular_values) else numeric(0),
    stringsAsFactors = FALSE
  )
  list(summary = summary, singular_values = singular_value_table, sensitivity = sensitivity)
}

profile_objective <- function(fit, parameter_name, settings, seed) {
  maximum_time <- max(fit$interval_end_times)
  limits <- parameter_bounds(fit$driver, settings, max(fit$observations), maximum_time)
  estimate <- unname(fit$parameters[parameter_name])
  total_span <- limits$upper[parameter_name] - limits$lower[parameter_name]
  half_span <- settings$identifiability$profile_relative_span * total_span
  grid_lower <- max(limits$lower[parameter_name], estimate - half_span)
  grid_upper <- min(limits$upper[parameter_name], estimate + half_span)
  grid <- unique(sort(c(
    seq(grid_lower, grid_upper, length.out = settings$identifiability$profile_grid_points),
    estimate
  )))

  rows <- vector("list", length(grid))
  for (index in seq_along(grid)) {
    set.seed(seed + index)
    fixed <- fit$fixed_parameters
    fixed[parameter_name] <- grid[index]
    starts <- generate_starting_values(
      fit$driver, settings, fit$observations,
      number_of_starts = settings$optimizer$profile_starting_values,
      initial = fit$parameters,
      beta_check_times = c(0, fit$interval_end_times),
      fixed_parameters = fixed
    )
    profiled_fit <- tryCatch(
      fit_seir_model(
        observations = fit$observations,
        interval_end_times = fit$interval_end_times,
        driver = fit$driver,
        loss = fit$loss,
        settings = settings,
        starting_values = starts,
        beta_check_times = c(0, fit$interval_end_times),
        fixed_parameters = fixed
      ),
      error = function(e) NULL
    )
    rows[[index]] <- data.frame(
      parameter = parameter_name,
      grid_value = grid[index],
      objective = if (is.null(profiled_fit)) NA_real_ else profiled_fit$objective,
      convergence = if (is.null(profiled_fit)) 999L else profiled_fit$convergence,
      stringsAsFactors = FALSE
    )
  }
  result <- bind_rows_safe(rows)
  finite_objectives <- result$objective[is.finite(result$objective)]
  if (length(finite_objectives) > 0L) {
    result$objective_difference <- result$objective - min(finite_objectives)
  } else {
    result$objective_difference <- NA_real_
  }
  result
}
