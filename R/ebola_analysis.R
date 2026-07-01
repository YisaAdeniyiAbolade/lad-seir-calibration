read_ebola_scenario <- function(file, scenario_name, settings) {
  if (!file.exists(file)) stop("Missing Ebola scenario file: ", file, call. = FALSE)
  data <- read_csv(file)
  names(data) <- tolower(names(data))
  if (!all(c("date", "cases") %in% names(data))) {
    stop("Each Ebola scenario file must contain date and cases columns.", call. = FALSE)
  }
  data$date <- as.Date(data$date)
  data$cases <- as.numeric(data$cases)
  data <- data[order(data$date), c("date", "cases")]
  data <- data[!is.na(data$date) & is.finite(data$cases), ]
  rownames(data) <- NULL
  if (anyDuplicated(data$date)) stop("Duplicate dates in ", scenario_name, ".", call. = FALSE)
  if (any(data$cases < 0)) stop("Negative case counts in ", scenario_name, ".", call. = FALSE)
  expected <- settings$ebola$expected_reporting_interval_days
  if (any(as.numeric(diff(data$date)) != expected)) {
    stop(scenario_name, " is not recorded at regular ", expected, "-day intervals.", call. = FALSE)
  }
  first_start <- data$date[1] - expected
  data$interval_end_time <- as.numeric(data$date - first_start)
  data$week <- seq_len(nrow(data))
  data$scenario <- scenario_name
  data
}

load_all_ebola_scenarios <- function(settings) {
  result <- lapply(names(settings$ebola$files), function(name) {
    read_ebola_scenario(file.path(settings$paths$scenario_data, settings$ebola$files[[name]]), name, settings)
  })
  names(result) <- names(settings$ebola$files)
  result
}

scenario_summary_table <- function(scenarios, settings) {
  rows <- lapply(scenarios, function(data) {
    drops <- diff(data$cases)
    drop_to_week <- if (length(drops)) which.min(drops) + 1L else NA_integer_
    fixed_scored <- (settings$ebola$fixed_origin + 1L):(settings$ebola$fixed_origin + max(settings$ebola$fixed_horizons))
    rolling_scored <- unique(unlist(lapply(settings$ebola$rolling_origins, function(origin) origin + settings$ebola$rolling_horizons)))
    data.frame(
      scenario = unique(data$scenario),
      weeks = nrow(data),
      first_date = as.character(min(data$date)),
      last_date = as.character(max(data$date)),
      total_released_cases = sum(data$cases),
      maximum_weekly_cases = max(data$cases),
      week_of_maximum = data$week[which.max(data$cases)],
      date_of_maximum = as.character(data$date[which.max(data$cases)]),
      largest_drop_to_week = drop_to_week,
      largest_drop_date = if (is.na(drop_to_week)) NA_character_ else as.character(data$date[drop_to_week]),
      largest_drop_amount = if (is.na(drop_to_week)) NA_real_ else drops[drop_to_week - 1L],
      largest_drop_inside_fixed_scored_window = drop_to_week %in% fixed_scored,
      largest_drop_inside_any_rolling_scored_window = drop_to_week %in% rolling_scored,
      largest_drop_fixed_origin_treatment = if (drop_to_week %in% fixed_scored)
        "included in fixed-origin scoring" else "outside fixed-origin scoring; retained in rolling-origin evaluation when targeted",
      fixed_calibration_weeks = paste0("1-", settings$ebola$fixed_origin),
      fixed_holdout_weeks = paste0(min(fixed_scored), "-", max(fixed_scored)),
      unused_after_fixed_holdout = paste0(max(fixed_scored) + 1L, "-", nrow(data)),
      stringsAsFactors = FALSE
    )
  })
  bind_rows_safe(rows)
}

rolling_tasks <- function(settings) {
  scenarios <- names(settings$ebola$files)
  seir <- expand.grid(
    scenario = scenarios,
    driver = settings$ebola$drivers,
    loss = settings$ebola$losses,
    stringsAsFactors = FALSE
  )
  seir$model_type <- "seir"
  seir$model <- paste(seir$driver, seir$loss, sep = "_")
  baseline <- expand.grid(
    scenario = scenarios,
    model = settings$ebola$baselines,
    stringsAsFactors = FALSE
  )
  baseline$driver <- NA_character_
  baseline$loss <- NA_character_
  baseline$model_type <- "baseline"
  tasks <- rbind(
    seir[, c("scenario", "model_type", "model", "driver", "loss")],
    baseline[, c("scenario", "model_type", "model", "driver", "loss")]
  )
  tasks$task_id <- seq_len(nrow(tasks))
  tasks
}

fixed_bootstrap_tasks <- function(settings) {
  tasks <- expand.grid(
    scenario = names(settings$ebola$files),
    driver = settings$ebola$drivers,
    loss = settings$ebola$losses,
    stringsAsFactors = FALSE
  )
  tasks$task_id <- seq_len(nrow(tasks))
  tasks
}

diagnostic_tasks <- fixed_bootstrap_tasks

fit_ebola_seir <- function(data, origin, driver, loss, settings, seed, fixed_parameters = numeric(0)) {
  training_rows <- seq_len(origin)
  prediction_rows <- seq_len(origin + max(settings$ebola$rolling_horizons))
  observations <- data$cases[training_rows]
  training_times <- data$interval_end_time[training_rows]
  prediction_times <- data$interval_end_time[prediction_rows]
  set.seed(seed)
  starts <- generate_starting_values(
    driver, settings, observations,
    number_of_starts = settings$optimizer$starting_values,
    beta_check_times = c(0, prediction_times),
    fixed_parameters = fixed_parameters
  )
  fit_seir_model(
    observations, training_times, driver, loss, settings,
    starts, c(0, prediction_times), fixed_parameters
  )
}

run_rolling_task <- function(task_id, settings) {
  settings$model$population <- settings$model$ebola_population
  tasks <- rolling_tasks(settings)
  if (task_id < 1L || task_id > nrow(tasks)) stop("Invalid rolling task ID.", call. = FALSE)
  task <- tasks[task_id, , drop = FALSE]
  scenarios <- load_all_ebola_scenarios(settings)
  data <- scenarios[[task$scenario]]
  rows <- list()
  row_index <- 1L

  for (origin in settings$ebola$rolling_origins) {
    maximum_horizon <- max(settings$ebola$rolling_horizons)
    target_rows <- origin + settings$ebola$rolling_horizons
    seed <- seed_for(settings$seed, task_id, origin)
    error_message <- ""
    convergence <- 0L
    objective <- NA_real_

    if (task$model_type == "seir") {
      fit <- tryCatch(
        fit_ebola_seir(data, origin, task$driver, task$loss, settings, seed),
        error = function(e) {
          error_message <<- conditionMessage(e)
          NULL
        }
      )
      if (is.null(fit)) {
        convergence <- 999L
        paths <- matrix(NA_real_, nrow = maximum_horizon, ncol = settings$ebola$rolling_predictive_draws)
      } else {
        convergence <- fit$convergence
        objective <- fit$objective
        all_times <- data$interval_end_time[seq_len(origin + maximum_horizon)]
        predicted <- predict_from_fit(fit, all_times)
        paths <- conditional_predictive_paths(
          predicted_mean = predicted[(origin + 1L):(origin + maximum_horizon)],
          fitted_training = fit$fitted,
          observed_training = data$cases[seq_len(origin)],
          replications = settings$ebola$rolling_predictive_draws,
          method = settings$ebola$primary_uncertainty_method,
          settings = settings,
          seed = seed + 5000L
        )
      }
    } else {
      training <- data$cases[seq_len(origin)]
      fit <- if (task$model == "naive_last") {
        fit_naive_last(training)
      } else {
        fit_recent_exponential(training, settings$ebola$recent_exponential_window)
      }
      paths <- baseline_predictive_paths(
        fit, seq_len(maximum_horizon), settings$ebola$rolling_predictive_draws,
        settings, seed + 5000L
      )
    }

    for (horizon in settings$ebola$rolling_horizons) {
      observed <- data$cases[origin + horizon]
      horizon_paths <- matrix(paths[horizon, ], nrow = 1L)
      metrics <- if (all(is.finite(horizon_paths))) {
        summarize_predictive_performance(
          observed, horizon_paths,
          settings$ebola$coverage_levels, settings$ebola$wis_alphas
        )
      } else {
        stats::setNames(rep(NA_real_, 3 + 3 * length(settings$ebola$coverage_levels) + 1),
                        c("MSE", "RMSE", "MAE",
                          unlist(lapply(settings$ebola$coverage_levels, function(level) {
                            label <- sprintf("%02d", round(100 * level))
                            c(paste0("Coverage", label), paste0("IntervalWidth", label), paste0("IntervalScore", label))
                          })), "WIS"))
      }
      pit <- if (all(is.finite(horizon_paths))) randomized_pit(observed, horizon_paths[1, ], seed + horizon) else NA_real_
      rows[[row_index]] <- data.frame(
        task_id = task_id,
        scenario = task$scenario,
        model_type = task$model_type,
        model = task$model,
        driver = task$driver,
        loss = task$loss,
        origin_week = origin,
        origin_date = as.character(data$date[origin]),
        horizon = horizon,
        target_week = origin + horizon,
        target_date = as.character(data$date[origin + horizon]),
        observed = observed,
        t(metrics),
        PIT = pit,
        convergence = convergence,
        objective = objective,
        error_message = error_message,
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1L
    }
    log_message("Rolling task ", task_id, ": completed origin ", origin, ".")
  }
  result <- bind_rows_safe(rows)
  write_csv(result, file.path(settings$paths$task_results, "rolling", sprintf("task_%03d.csv", task_id)))
  result
}

run_fixed_bootstrap_task <- function(task_id, settings) {
  settings$model$population <- settings$model$ebola_population
  tasks <- fixed_bootstrap_tasks(settings)
  if (task_id < 1L || task_id > nrow(tasks)) stop("Invalid bootstrap task ID.", call. = FALSE)
  task <- tasks[task_id, , drop = FALSE]
  data <- load_all_ebola_scenarios(settings)[[task$scenario]]
  origin <- settings$ebola$fixed_origin
  maximum_horizon <- max(settings$ebola$fixed_horizons)
  training_rows <- seq_len(origin)
  prediction_rows <- seq_len(origin + maximum_horizon)
  seed <- seed_for(settings$seed, 700L, task_id)
  fit <- fit_ebola_seir(data, origin, task$driver, task$loss, settings, seed)

  metric_rows <- list()
  diagnostic_rows <- list()
  interval_rows <- list()
  saved <- list()
  metric_index <- diagnostic_index <- interval_index <- 1L

  for (method in settings$ebola$bootstrap_methods) {
    replications <- unname(settings$ebola$bootstrap_replications[method])
    log_message("Fixed bootstrap task ", task_id, ": ", method, " with ", replications, " replications.")
    bootstrap <- bootstrap_predictive_paths(
      fit = fit,
      observations = data$cases[training_rows],
      training_times = data$interval_end_time[training_rows],
      prediction_times = data$interval_end_time[prediction_rows],
      replications = replications,
      method = method,
      settings = settings,
      seed = seed + match(method, settings$ebola$bootstrap_methods) * 100000L
    )
    saved[[method]] <- list(
      lower = apply(bootstrap$paths, 1, safe_quantile, probability = 0.025),
      median = apply(bootstrap$paths, 1, safe_quantile, probability = 0.50),
      upper = apply(bootstrap$paths, 1, safe_quantile, probability = 0.975)
    )

    calibration_metrics <- summarize_predictive_performance(
      data$cases[training_rows], bootstrap$paths[training_rows, , drop = FALSE],
      settings$ebola$coverage_levels, settings$ebola$wis_alphas
    )
    metric_rows[[metric_index]] <- data.frame(
      task_id = task_id, scenario = task$scenario, driver = task$driver, loss = task$loss,
      bootstrap_method = method, setting = "calibration", horizon = 0L,
      t(calibration_metrics), PIT = NA_real_, stringsAsFactors = FALSE
    )
    metric_index <- metric_index + 1L

    forecast_rows <- origin + settings$ebola$fixed_horizons
    combined_metrics <- summarize_predictive_performance(
      data$cases[forecast_rows], bootstrap$paths[forecast_rows, , drop = FALSE],
      settings$ebola$coverage_levels, settings$ebola$wis_alphas
    )
    metric_rows[[metric_index]] <- data.frame(
      task_id = task_id, scenario = task$scenario, driver = task$driver, loss = task$loss,
      bootstrap_method = method, setting = "forecast_combined", horizon = maximum_horizon,
      t(combined_metrics), PIT = NA_real_, stringsAsFactors = FALSE
    )
    metric_index <- metric_index + 1L

    for (horizon in settings$ebola$fixed_horizons) {
      target <- origin + horizon
      paths <- matrix(bootstrap$paths[target, ], nrow = 1L)
      metrics <- summarize_predictive_performance(
        data$cases[target], paths,
        settings$ebola$coverage_levels, settings$ebola$wis_alphas
      )
      metric_rows[[metric_index]] <- data.frame(
        task_id = task_id, scenario = task$scenario, driver = task$driver, loss = task$loss,
        bootstrap_method = method, setting = "forecast_horizon", horizon = horizon,
        t(metrics), PIT = randomized_pit(data$cases[target], paths[1, ], seed + horizon),
        stringsAsFactors = FALSE
      )
      metric_index <- metric_index + 1L
    }

    diagnostic_rows[[diagnostic_index]] <- data.frame(
      task_id = task_id, scenario = task$scenario, driver = task$driver, loss = task$loss,
      bootstrap_method = method, optimizer_convergence = fit$convergence,
      successful_bootstrap_refit_fraction = bootstrap$successful_refit_fraction,
      bootstrap_replications = replications,
      meets_minimum_success_fraction = bootstrap$successful_refit_fraction >= settings$ebola$minimum_successful_refit_fraction,
      stringsAsFactors = FALSE
    )
    diagnostic_index <- diagnostic_index + 1L

    for (parameter in colnames(bootstrap$parameter_draws)) {
      draws <- bootstrap$parameter_draws[, parameter]
      draws <- draws[is.finite(draws)]
      interval_rows[[interval_index]] <- data.frame(
        task_id = task_id, scenario = task$scenario, driver = task$driver, loss = task$loss,
        bootstrap_method = method, parameter = parameter,
        estimate = unname(fit$parameters[parameter]),
        lower = safe_quantile(draws, 0.025), median = safe_quantile(draws, 0.50),
        upper = safe_quantile(draws, 0.975), successful_draws = length(draws),
        stringsAsFactors = FALSE
      )
      interval_index <- interval_index + 1L
    }
  }

  prefix <- file.path(settings$paths$task_results, "bootstrap", sprintf("task_%03d", task_id))
  write_csv(bind_rows_safe(metric_rows), paste0(prefix, "_metrics.csv"))
  write_csv(bind_rows_safe(diagnostic_rows), paste0(prefix, "_diagnostics.csv"))
  write_csv(bind_rows_safe(interval_rows), paste0(prefix, "_parameter_intervals.csv"))
  saveRDS(list(task = task, fit = fit, data = data[prediction_rows, ], quantiles = saved), paste0(prefix, "_curves.rds"))
  invisible(TRUE)
}

run_diagnostic_task <- function(task_id, settings) {
  settings$model$population <- settings$model$ebola_population
  tasks <- diagnostic_tasks(settings)
  if (task_id < 1L || task_id > nrow(tasks)) stop("Invalid diagnostic task ID.", call. = FALSE)
  task <- tasks[task_id, , drop = FALSE]
  data <- load_all_ebola_scenarios(settings)[[task$scenario]]
  origin <- settings$ebola$fixed_origin
  seed <- seed_for(settings$seed, 900L, task_id)
  fit <- fit_ebola_seir(data, origin, task$driver, task$loss, settings, seed)

  identifiability_result <- identifiability_diagnostics(fit, settings)
  identifiability <- identifiability_result$summary
  identifiability$task_id <- task_id
  identifiability$scenario <- task$scenario
  singular_values <- identifiability_result$singular_values
  singular_values$task_id <- task_id
  singular_values$scenario <- task$scenario
  singular_values$driver <- task$driver
  singular_values$loss <- task$loss

  profiles <- list()
  profile_index <- 1L
  for (parameter in settings$identifiability$profile_parameters[[task$driver]]) {
    profile <- profile_objective(fit, parameter, settings, seed + profile_index * 10000L)
    profile$task_id <- task_id
    profile$scenario <- task$scenario
    profile$driver <- task$driver
    profile$loss <- task$loss
    profiles[[profile_index]] <- profile
    profile_index <- profile_index + 1L
  }

  fixed_rates <- settings$ebola$fixed_rate_sensitivity
  fixed_fit_error <- ""
  fixed_fit <- tryCatch(
    fit_ebola_seir(data, origin, task$driver, task$loss, settings, seed + 500000L, fixed_rates),
    error = function(e) {
      fixed_fit_error <<- conditionMessage(e)
      NULL
    }
  )
  maximum_horizon <- max(settings$ebola$fixed_horizons)
  prediction_rows <- seq_len(origin + maximum_horizon)
  free_prediction <- predict_from_fit(fit, data$interval_end_time[prediction_rows])
  free_paths <- conditional_predictive_paths(
    free_prediction[(origin + 1L):(origin + maximum_horizon)], fit$fitted, data$cases[seq_len(origin)],
    settings$ebola$rolling_predictive_draws, settings$ebola$primary_uncertainty_method,
    settings, seed + 700000L
  )
  observed <- data$cases[origin + settings$ebola$fixed_horizons]
  free_metrics <- summarize_predictive_performance(observed, free_paths,
    settings$ebola$coverage_levels, settings$ebola$wis_alphas)
  estimated_row <- data.frame(
    rate_configuration = "estimated", t(free_metrics),
    as.data.frame(parameter_columns(fit$parameters, "")),
    convergence = fit$convergence, error_message = "", stringsAsFactors = FALSE
  )
  if (is.null(fixed_fit)) {
    missing_metrics <- stats::setNames(rep(NA_real_, length(free_metrics)), names(free_metrics))
    fixed_row <- data.frame(
      rate_configuration = "fixed_Ebola_informed", t(missing_metrics),
      as.data.frame(parameter_columns(fixed_rates, "")),
      convergence = 999L, error_message = fixed_fit_error, stringsAsFactors = FALSE
    )
  } else {
    fixed_prediction <- predict_from_fit(fixed_fit, data$interval_end_time[prediction_rows])
    fixed_paths <- conditional_predictive_paths(
      fixed_prediction[(origin + 1L):(origin + maximum_horizon)], fixed_fit$fitted, data$cases[seq_len(origin)],
      settings$ebola$rolling_predictive_draws, settings$ebola$primary_uncertainty_method,
      settings, seed + 800000L
    )
    fixed_metrics <- summarize_predictive_performance(observed, fixed_paths,
      settings$ebola$coverage_levels, settings$ebola$wis_alphas)
    fixed_row <- data.frame(
      rate_configuration = "fixed_Ebola_informed", t(fixed_metrics),
      as.data.frame(parameter_columns(fixed_fit$parameters, "")),
      convergence = fixed_fit$convergence, error_message = fixed_fit$message, stringsAsFactors = FALSE
    )
  }
  sensitivity <- bind_rows_safe(list(estimated_row, fixed_row))
  sensitivity$task_id <- task_id
  sensitivity$scenario <- task$scenario
  sensitivity$driver <- task$driver
  sensitivity$loss <- task$loss

  prefix <- file.path(settings$paths$task_results, "diagnostics", sprintf("task_%03d", task_id))
  write_csv(identifiability, paste0(prefix, "_identifiability.csv"))
  write_csv(singular_values, paste0(prefix, "_singular_values.csv"))
  write_csv(bind_rows_safe(profiles), paste0(prefix, "_profiles.csv"))
  write_csv(sensitivity, paste0(prefix, "_fixed_rates.csv"))
  invisible(TRUE)
}
