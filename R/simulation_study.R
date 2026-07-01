simulation_conditions <- function(settings) {
  conditions <- expand.grid(
    driver = settings$simulation$drivers,
    phase = settings$simulation$phases,
    contamination_mechanism = settings$simulation$contamination_mechanisms,
    stringsAsFactors = FALSE
  )
  conditions$condition_id <- seq_len(nrow(conditions))
  conditions
}

simulate_true_incidence <- function(driver, settings) {
  model_interval_incidence(
    true_parameters(settings, driver),
    driver,
    seq_len(settings$simulation$total_intervals),
    settings
  )
}

determine_phase_origins <- function(mean_incidence, settings) {
  n <- length(mean_incidence)
  hmax <- max(settings$simulation$forecast_horizons)
  minimum_origin <- settings$simulation$minimum_calibration_intervals
  latest_origin <- n - hmax
  peak_index <- which.max(mean_incidence)
  peak_value <- max(mean_incidence)

  first_before_peak <- function(threshold) {
    candidates <- which(seq_len(n) >= minimum_origin & seq_len(n) < peak_index & mean_incidence >= threshold * peak_value)
    if (length(candidates)) candidates[1] else max(minimum_origin, floor(peak_index / 2))
  }
  first_after_peak <- function(threshold, fallback_offset) {
    candidates <- which(seq_len(n) > peak_index & mean_incidence <= threshold * peak_value)
    if (length(candidates)) candidates[1] else min(peak_index + fallback_offset, latest_origin)
  }

  origins <- c(
    early_growth = first_before_peak(0.20),
    near_peak = max(minimum_origin, peak_index - 2L),
    early_decline = first_after_peak(0.70, 14L),
    late_decline = first_after_peak(0.20, 30L)
  )
  pmin(pmax(as.integer(origins), minimum_origin), latest_origin)
}

simulate_observed_counts <- function(mean_incidence, settings) {
  stats::rnbinom(
    length(mean_incidence),
    mu = pmax(mean_incidence, 1e-8),
    size = settings$simulation$observation_model$size
  )
}

local_contamination_window <- function(origin, settings) {
  window <- settings$simulation$contamination$local_window
  seq.int(max(2L, origin - window + 1L), origin)
}

apply_reporting_contamination <- function(observed, mean_incidence, origin, mechanism, settings) {
  observed <- as.numeric(observed)
  if (mechanism == "clean") {
    return(list(observed = observed, start = NA_integer_, end = NA_integer_, net_change = 0))
  }

  eligible <- local_contamination_window(origin, settings)
  start <- min(eligible)
  end <- max(eligible)
  original <- observed
  cfg <- settings$simulation$contamination

  if (mechanism == "isolated_spikes") {
    count <- max(1L, floor(cfg$isolated_spike_fraction * length(eligible)))
    locations <- sample(eligible, count, replace = FALSE)
    local_scale <- max(10, stats::median(mean_incidence[eligible]))
    increments <- round(cfg$isolated_spike_multiplier * local_scale * stats::runif(count, 0.75, 1.25))
    observed[locations] <- observed[locations] + increments
  } else if (mechanism == "backlog_release") {
    release_day <- origin
    deficit_days <- seq.int(max(start, release_day - cfg$backlog_length), release_day - 1L)
    retained <- round(observed[deficit_days] * cfg$backlog_reporting_fraction)
    backlog <- sum(observed[deficit_days] - retained)
    observed[deficit_days] <- retained
    observed[release_day] <- observed[release_day] + backlog
    start <- min(deficit_days)
  } else if (mechanism == "underreport_then_release") {
    release_day <- origin
    deficit_days <- seq.int(max(start, release_day - cfg$underreport_length), release_day - 1L)
    retained <- round(observed[deficit_days] * cfg$underreport_fraction)
    missing <- sum(observed[deficit_days] - retained)
    observed[deficit_days] <- retained
    observed[release_day] <- observed[release_day] + round(cfg$release_fraction * missing)
    start <- min(deficit_days)
  } else if (mechanism == "serial_ar1") {
    phi <- cfg$ar1_phi
    local_scale <- cfg$ar1_scale_fraction * max(10, stats::median(mean_incidence[eligible]))
    innovations <- stats::rnorm(length(eligible), sd = local_scale * sqrt(1 - phi^2))
    errors <- numeric(length(eligible))
    errors[1] <- innovations[1]
    if (length(eligible) > 1L) {
      for (index in 2:length(eligible)) errors[index] <- phi * errors[index - 1L] + innovations[index]
    }
    observed[eligible] <- round_nonnegative_counts(observed[eligible] + errors)
  } else {
    stop("Unknown contamination mechanism: ", mechanism, call. = FALSE)
  }

  list(
    observed = round_nonnegative_counts(observed),
    start = start,
    end = end,
    net_change = sum(observed - original)
  )
}

simulation_metric_names <- function(settings) {
  c(
    "MSE", "RMSE", "MAE",
    unlist(lapply(settings$ebola$coverage_levels, function(level) {
      label <- sprintf("%02d", round(100 * level))
      c(paste0("Coverage", label), paste0("IntervalWidth", label), paste0("IntervalScore", label))
    })),
    "WIS"
  )
}

simulation_result_row <- function(condition, replication, origin, loss, setting, horizon,
                                  metrics, fit, contamination, error_message = "") {
  data.frame(
    condition_id = condition$condition_id,
    replication = replication,
    driver = condition$driver,
    phase = condition$phase,
    contamination_mechanism = condition$contamination_mechanism,
    forecast_origin = origin,
    setting = setting,
    horizon = horizon,
    loss = loss,
    t(metrics),
    objective = if (is.null(fit)) NA_real_ else fit$objective,
    convergence = if (is.null(fit)) 999L else fit$convergence,
    as.data.frame(parameter_columns(if (is.null(fit)) numeric(0) else fit$parameters)),
    contamination_start = contamination$start,
    contamination_end = contamination$end,
    contamination_net_change = contamination$net_change,
    error_message = error_message,
    stringsAsFactors = FALSE
  )
}

run_simulation_replication <- function(condition, replication, settings) {
  set.seed(seed_for(settings$seed, condition$condition_id, replication))
  mean_incidence <- simulate_true_incidence(condition$driver, settings)
  origins <- determine_phase_origins(mean_incidence, settings)
  origin <- unname(origins[condition$phase])
  observed <- simulate_observed_counts(mean_incidence, settings)
  contamination <- apply_reporting_contamination(
    observed, mean_incidence, origin, condition$contamination_mechanism, settings
  )
  observed <- contamination$observed
  training_times <- seq_len(origin)
  prediction_times <- seq_len(origin + max(settings$simulation$forecast_horizons))
  training_observations <- observed[training_times]

  starts <- generate_starting_values(
    condition$driver, settings, training_observations,
    beta_check_times = c(0, prediction_times)
  )
  rows <- list()
  row_index <- 1L
  metric_names <- simulation_metric_names(settings)
  missing_metrics <- stats::setNames(rep(NA_real_, length(metric_names)), metric_names)

  for (loss in settings$simulation$losses) {
    error_message <- ""
    fit <- tryCatch(
      fit_seir_model(
        training_observations, training_times, condition$driver, loss, settings,
        starting_values = starts,
        beta_check_times = c(0, prediction_times)
      ),
      error = function(e) {
        error_message <<- conditionMessage(e)
        NULL
      }
    )
    if (is.null(fit)) {
      rows[[row_index]] <- simulation_result_row(
        condition, replication, origin, loss, "calibration", 0L,
        missing_metrics, NULL, contamination, error_message
      )
      row_index <- row_index + 1L
      for (horizon in settings$simulation$forecast_horizons) {
        rows[[row_index]] <- simulation_result_row(
          condition, replication, origin, loss, "forecast", horizon,
          missing_metrics, NULL, contamination, error_message
        )
        row_index <- row_index + 1L
      }
      next
    }

    predicted <- predict_from_fit(fit, prediction_times)
    calibration_paths <- conditional_predictive_paths(
      predicted_mean = predicted[training_times],
      fitted_training = fit$fitted,
      observed_training = training_observations,
      replications = settings$simulation$predictive_draws,
      method = "negative_binomial",
      settings = settings,
      seed = seed_for(settings$seed, condition$condition_id, replication, if (loss == "LAD") 1L else 2L)
    )
    calibration_metrics <- summarize_predictive_performance(
      training_observations, calibration_paths,
      settings$ebola$coverage_levels, settings$ebola$wis_alphas
    )
    rows[[row_index]] <- simulation_result_row(
      condition, replication, origin, loss, "calibration", 0L,
      calibration_metrics, fit, contamination, fit$message
    )
    row_index <- row_index + 1L

    for (horizon in settings$simulation$forecast_horizons) {
      target_index <- origin + horizon
      paths <- conditional_predictive_paths(
        predicted_mean = predicted[target_index],
        fitted_training = fit$fitted,
        observed_training = training_observations,
        replications = settings$simulation$predictive_draws,
        method = "negative_binomial",
        settings = settings,
        seed = seed_for(settings$seed, condition$condition_id, replication, horizon)
      )
      metrics <- summarize_predictive_performance(
        observed[target_index], paths,
        settings$ebola$coverage_levels, settings$ebola$wis_alphas
      )
      rows[[row_index]] <- simulation_result_row(
        condition, replication, origin, loss, "forecast", horizon,
        metrics, fit, contamination, fit$message
      )
      row_index <- row_index + 1L
    }
  }
  bind_rows_safe(rows)
}

run_simulation_task <- function(task_id, settings, project_root) {
  settings$model$population <- settings$model$simulation_population
  conditions <- simulation_conditions(settings)
  if (task_id < 1L || task_id > nrow(conditions)) stop("Invalid simulation task ID.", call. = FALSE)
  condition <- conditions[task_id, , drop = FALSE]
  signature <- settings_signature(settings)
  checkpoint_file <- file.path(settings$paths$checkpoints, "simulation", sprintf("condition_%03d.rds", task_id))
  completed <- integer(0)
  result <- data.frame()

  if (isTRUE(settings$computation$resume_from_checkpoints) && file.exists(checkpoint_file)) {
    checkpoint <- readRDS(checkpoint_file)
    if (identical(checkpoint$signature, signature)) {
      completed <- checkpoint$completed %||% integer(0)
      result <- checkpoint$result %||% data.frame()
      if (isTRUE(checkpoint$complete)) {
        log_message("Simulation condition ", task_id, " already complete.")
        write_csv(result, file.path(settings$paths$task_results, "simulation", sprintf("condition_%03d.csv", task_id)))
        return(result)
      }
    }
  }

  all_ids <- seq_len(settings$simulation$monte_carlo_replications)
  remaining <- setdiff(all_ids, completed)
  batches <- split(remaining, ceiling(seq_along(remaining) / settings$computation$simulation_batch_size))
  for (batch in batches) {
    one <- function(replication) run_simulation_replication(condition, replication, settings)
    if (settings$parallel$cores > 1L && .Platform$OS.type != "windows") {
      batch_results <- parallel::mclapply(
        batch, one, mc.cores = settings$parallel$cores,
        mc.preschedule = FALSE, mc.set.seed = FALSE
      )
    } else {
      batch_results <- lapply(batch, one)
    }
    result <- rbind(result, bind_rows_safe(batch_results))
    completed <- sort(unique(c(completed, batch)))
    saveRDS(
      list(signature = signature, completed = completed, result = result,
           complete = length(completed) == settings$simulation$monte_carlo_replications),
      checkpoint_file
    )
    log_message("Simulation condition ", task_id, ": completed ", length(completed), "/",
                settings$simulation$monte_carlo_replications, " replications.")
  }
  file <- file.path(settings$paths$task_results, "simulation", sprintf("condition_%03d.csv", task_id))
  write_csv(result, file)
  result
}
