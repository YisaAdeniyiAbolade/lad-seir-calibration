read_task_csvs <- function(path, pattern = "\\.csv$") {
  files <- list.files(path, pattern = pattern, full.names = TRUE)
  bind_rows_safe(lapply(files, read_csv))
}

summarize_rolling_results <- function(details, settings) {
  metrics <- c("MSE", "MAE", "WIS",
               unlist(lapply(settings$ebola$coverage_levels, function(level) {
                 label <- sprintf("%02d", round(100 * level))
                 c(paste0("Coverage", label), paste0("IntervalWidth", label))
               })))
  grouping <- c("scenario", "model_type", "model", "driver", "loss", "horizon")
  rows <- list()
  index <- 1L
  keys <- do.call(paste, c(details[grouping], sep = "||"))
  groups <- split(seq_len(nrow(details)), keys)
  for (indices in groups) {
    base <- details[indices[1], grouping, drop = FALSE]
    for (metric in metrics) {
      values <- details[indices, metric]
      values <- values[is.finite(values)]
      if (!length(values)) next
      rows[[index]] <- data.frame(
        base, metric = metric, mean = mean(values), standard_error = safe_sd(values) / sqrt(length(values)),
        origins = length(values), stringsAsFactors = FALSE
      )
      index <- index + 1L
    }
  }
  bind_rows_safe(rows)
}

rolling_summary_wide <- function(summary) {
  id <- c("scenario", "model_type", "model", "driver", "loss", "horizon", "origins")
  values <- reshape(summary[, c(id, "metric", "mean")], idvar = id, timevar = "metric", direction = "wide")
  names(values) <- sub("^mean\\.", "", names(values))
  values
}

fixed_origin_all_models <- function(rolling_details, settings) {
  data <- rolling_details[rolling_details$origin_week == settings$ebola$fixed_origin, ]
  grouping <- c("scenario", "model_type", "model", "driver", "loss")
  metrics <- c("MSE", "MAE", "WIS",
               unlist(lapply(settings$ebola$coverage_levels, function(level) {
                 label <- sprintf("%02d", round(100 * level))
                 c(paste0("Coverage", label), paste0("IntervalWidth", label))
               })))
  rows <- list()
  keys <- do.call(paste, c(data[grouping], sep = "||"))
  groups <- split(seq_len(nrow(data)), keys)
  index <- 1L
  for (indices in groups) {
    base <- data[indices[1], grouping, drop = FALSE]
    values <- lapply(metrics, function(metric) mean(data[indices, metric], na.rm = TRUE))
    names(values) <- metrics
    rows[[index]] <- data.frame(base, as.data.frame(values), horizons = length(indices), stringsAsFactors = FALSE)
    index <- index + 1L
  }
  bind_rows_safe(rows)
}

simulation_parameter_summary <- function(replications, settings) {
  data <- replications[replications$setting == "calibration", ]
  grouping <- c("driver", "phase", "contamination_mechanism", "loss")
  keys <- do.call(paste, c(data[grouping], sep = "||"))
  groups <- split(seq_len(nrow(data)), keys)
  rows <- list()
  index <- 1L
  for (indices in groups) {
    base <- data[indices[1], grouping, drop = FALSE]
    truth <- true_parameters(settings, base$driver)
    for (parameter in names(truth)) {
      column <- paste0("estimate_", parameter)
      values <- data[indices, column]
      values <- values[is.finite(values)]
      if (!length(values)) next
      errors <- values - unname(truth[parameter])
      rows[[index]] <- data.frame(
        base, parameter = parameter, true_value = unname(truth[parameter]),
        mean_estimate = mean(values), bias = mean(errors),
        empirical_standard_deviation = safe_sd(values),
        root_mean_squared_error = sqrt(mean(errors^2)),
        monte_carlo_standard_error_of_bias = safe_sd(errors) / sqrt(length(errors)),
        replications = length(values), stringsAsFactors = FALSE
      )
      index <- index + 1L
    }
  }
  bind_rows_safe(rows)
}

simulation_winner_map <- function(paired) {
  data <- paired[paired$setting == "forecast" & paired$metric %in% c("MAE", "WIS"), ]
  data$winner <- ifelse(data$confidence_upper < 0, "LAD",
                        ifelse(data$confidence_lower > 0, "LSQ", "No clear difference"))
  data
}

write_reproducibility_tables <- function(settings) {
  bounds <- settings$model$bounds
  bounds_table <- data.frame(
    parameter = c("beta0", "sigma", "gamma", "cosine a", "cosine period", "exponential a",
                  "exponential b", "logistic q", "logistic k", "logistic tau"),
    lower = c(bounds$beta0[1], bounds$sigma[1], bounds$gamma[1], bounds$cosine_amplitude[1],
              bounds$cosine_period_days[1], bounds$exponential_amplitude[1], bounds$exponential_rate[1],
              bounds$logistic_long_run_fraction[1], bounds$logistic_decline_rate[1], bounds$logistic_midpoint_days[1]),
    upper = c(bounds$beta0[2], bounds$sigma[2], bounds$gamma[2], bounds$cosine_amplitude[2],
              bounds$cosine_period_days[2], bounds$exponential_amplitude[2], bounds$exponential_rate[2],
              bounds$logistic_long_run_fraction[2], bounds$logistic_decline_rate[2], bounds$logistic_midpoint_days[2]),
    units_or_interpretation = c("per day", "per day", "per day", "dimensionless", "days",
                                "dimensionless", "per day", "long-run fraction", "per day", "days"),
    stringsAsFactors = FALSE
  )
  settings_table <- data.frame(
    component = c(
      "random seed", "Monte Carlo replications", "simulation predictive draws", "simulation horizons",
      "rolling origins", "rolling horizons", "rolling predictive draws", "fixed origin",
      "fixed horizons", "optimizer starts", "bootstrap optimizer starts", "maximum iterations",
      "ODE relative tolerance", "ODE absolute tolerance", "fixed sigma sensitivity", "fixed gamma sensitivity"
    ),
    value = c(
      settings$seed, settings$simulation$monte_carlo_replications, settings$simulation$predictive_draws,
      paste(settings$simulation$forecast_horizons, collapse = ";"),
      paste(range(settings$ebola$rolling_origins), collapse = "-"),
      paste(settings$ebola$rolling_horizons, collapse = ";"), settings$ebola$rolling_predictive_draws,
      settings$ebola$fixed_origin, paste(settings$ebola$fixed_horizons, collapse = ";"),
      settings$optimizer$starting_values, settings$optimizer$bootstrap_starting_values,
      settings$optimizer$maximum_iterations, settings$solver$rtol, settings$solver$atol,
      settings$ebola$fixed_rate_sensitivity["sigma"], settings$ebola$fixed_rate_sensitivity["gamma"]
    ),
    stringsAsFactors = FALSE
  )
  seed_table <- data.frame(
    analysis_component = c("Base seed", "Simulation replication", "Rolling-origin task", "Fixed-origin bootstrap", "Identifiability profiles"),
    rule = c(
      as.character(settings$seed),
      "Deterministic function of base seed, condition ID, and replication ID",
      "Deterministic function of base seed, task ID, and forecast origin",
      "Deterministic function of base seed, task ID, bootstrap method, and replication ID",
      "Deterministic function of base seed, task ID, profile parameter, and grid index"
    ),
    stringsAsFactors = FALSE
  )
  starts <- data.frame(
    rule = c("Shared starts", "First start", "Additional starts", "Bootstrap starts", "Fixed-rate sensitivity"),
    description = c(
      "LAD and LSQ receive the same feasible starts within every paired simulation comparison.",
      "Biologically motivated values clipped to the configured bounds.",
      "Independent draws over the parameter bounds; positive parameters are sampled on a log scale.",
      "Warm start at the original estimate plus additional feasible draws.",
      "sigma and gamma fixed at Ebola-informed values; all remaining parameters re-estimated."
    ),
    stringsAsFactors = FALSE
  )
  write_csv(bounds_table, file.path(settings$paths$tables, "reproducibility_parameter_bounds.csv"))
  write_csv(settings_table, file.path(settings$paths$tables, "reproducibility_computational_settings.csv"))
  write_csv(starts, file.path(settings$paths$tables, "reproducibility_starting_value_rules.csv"))
  write_csv(seed_table, file.path(settings$paths$tables, "reproducibility_random_seed_scheme.csv"))
  write_csv(software_versions_table(), file.path(settings$paths$tables, "reproducibility_software_versions.csv"))
  write_csv(metric_target_table(), file.path(settings$paths$tables, "metric_targets_and_interpretation.csv"))
}

aggregate_all_results <- function(settings) {
  settings$model$population <- settings$model$simulation_population
  simulation <- read_task_csvs(file.path(settings$paths$task_results, "simulation"), "condition_.*\\.csv$")
  if (nrow(simulation) == 0L) stop("No simulation task results were found.", call. = FALSE)
  metric_columns <- simulation_metric_names(settings)
  grouping <- c("setting", "horizon", "driver", "phase", "contamination_mechanism", "loss")
  simulation_summary <- monte_carlo_summary(simulation, grouping, metric_columns)
  identifiers <- c("condition_id", "replication", "setting", "horizon", "driver", "phase", "contamination_mechanism")
  paired_grouping <- c("setting", "horizon", "driver", "phase", "contamination_mechanism")
  paired <- paired_method_summary(simulation, identifiers, paired_grouping, metric_columns)
  parameter_summary <- simulation_parameter_summary(simulation, settings)
  winners <- simulation_winner_map(paired)
  write_csv(simulation, file.path(settings$paths$tables, "simulation_replications.csv"))
  write_csv(simulation_summary, file.path(settings$paths$tables, "simulation_summary.csv"))
  write_csv(paired, file.path(settings$paths$tables, "simulation_LAD_LSQ_paired_differences.csv"))
  write_csv(parameter_summary, file.path(settings$paths$tables, "simulation_parameter_recovery.csv"))
  write_csv(winners, file.path(settings$paths$tables, "simulation_forecast_winner_map.csv"))
  write_csv(simulation_conditions(settings), file.path(settings$paths$tables, "simulation_design_conditions.csv"))

  rolling <- read_task_csvs(file.path(settings$paths$task_results, "rolling"), "task_.*\\.csv$")
  rolling_summary <- summarize_rolling_results(rolling, settings)
  rolling_wide <- rolling_summary_wide(rolling_summary)
  fixed_all <- fixed_origin_all_models(rolling, settings)
  write_csv(rolling, file.path(settings$paths$tables, "RAPIDD_rolling_origin_details.csv"))
  write_csv(rolling_summary, file.path(settings$paths$tables, "RAPIDD_rolling_origin_summary_long.csv"))
  write_csv(rolling_wide, file.path(settings$paths$tables, "RAPIDD_rolling_origin_summary.csv"))
  write_csv(fixed_all, file.path(settings$paths$tables, "RAPIDD_fixed_origin_all_models.csv"))

  bootstrap_metrics <- read_task_csvs(file.path(settings$paths$task_results, "bootstrap"), "_metrics\\.csv$")
  bootstrap_diagnostics <- read_task_csvs(file.path(settings$paths$task_results, "bootstrap"), "_diagnostics\\.csv$")
  bootstrap_intervals <- read_task_csvs(file.path(settings$paths$task_results, "bootstrap"), "_parameter_intervals\\.csv$")
  write_csv(bootstrap_metrics, file.path(settings$paths$tables, "RAPIDD_bootstrap_method_comparison.csv"))
  write_csv(bootstrap_diagnostics, file.path(settings$paths$tables, "RAPIDD_bootstrap_computational_diagnostics.csv"))
  write_csv(bootstrap_intervals, file.path(settings$paths$tables, "RAPIDD_bootstrap_parameter_intervals.csv"))

  identifiability <- read_task_csvs(file.path(settings$paths$task_results, "diagnostics"), "_identifiability\\.csv$")
  singular_values <- read_task_csvs(file.path(settings$paths$task_results, "diagnostics"), "_singular_values\\.csv$")
  profiles <- read_task_csvs(file.path(settings$paths$task_results, "diagnostics"), "_profiles\\.csv$")
  fixed_rates <- read_task_csvs(file.path(settings$paths$task_results, "diagnostics"), "_fixed_rates\\.csv$")
  write_csv(identifiability, file.path(settings$paths$tables, "RAPIDD_identifiability_diagnostics.csv"))
  write_csv(singular_values, file.path(settings$paths$tables, "RAPIDD_sensitivity_singular_values.csv"))
  write_csv(profiles, file.path(settings$paths$tables, "RAPIDD_profile_objectives.csv"))
  write_csv(fixed_rates, file.path(settings$paths$tables, "RAPIDD_fixed_rate_sensitivity.csv"))

  settings$model$population <- settings$model$ebola_population
  scenarios <- load_all_ebola_scenarios(settings)
  write_csv(scenario_summary_table(scenarios, settings), file.path(settings$paths$tables, "RAPIDD_scenario_summary.csv"))
  write_reproducibility_tables(settings)

  for (extension in c("pdf", "png")) {
    plot_simulation_winner_maps(winners, settings, extension)
    plot_scenario_overview(scenarios, settings, extension)
    for (scenario in names(scenarios)) {
      plot_fixed_origin_scenario(scenario, settings, extension)
      plot_rolling_metric(rolling_summary, scenario, "MAE", settings, extension)
      plot_rolling_metric(rolling_summary, scenario, "WIS", settings, extension)
      plot_coverage_by_horizon(rolling_wide, scenario, settings, extension)
      plot_pit_histogram(rolling, scenario, settings, extension)
    }
  }

  tasks <- diagnostic_tasks(settings)
  for (task_id in unique(profiles$task_id)) {
    task <- tasks[tasks$task_id == task_id, , drop = FALSE]
    data <- profiles[profiles$task_id == task_id, ]
    plot_profile_curves(data, task, settings, "pdf")
  }

  writeLines("Analysis completed successfully.", file.path(settings$paths$logs, "run_status.txt"))
  log_message("Aggregation complete. Final tables and figures are in output/tables and output/figures.")
  invisible(TRUE)
}
