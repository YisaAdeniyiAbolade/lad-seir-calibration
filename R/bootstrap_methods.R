center_residuals <- function(residuals, method = "median") {
  residuals <- as.numeric(residuals)
  if (method == "median") return(residuals - stats::median(residuals, na.rm = TRUE))
  if (method == "mean") return(residuals - mean(residuals, na.rm = TRUE))
  residuals
}

moving_block_sample <- function(values, n, block_length) {
  values <- as.numeric(values)
  if (length(values) == 0L) return(rep(0, n))
  block_length <- max(1L, min(as.integer(block_length), length(values)))
  starts <- seq_len(length(values) - block_length + 1L)
  result <- numeric(0)
  while (length(result) < n) {
    start <- sample(starts, 1L)
    result <- c(result, values[start:(start + block_length - 1L)])
  }
  result[seq_len(n)]
}

generate_bootstrap_observations <- function(method, fitted, residuals, settings) {
  n <- length(fitted)
  residuals <- center_residuals(residuals, "median")
  if (method == "iid_residual") {
    return(round_nonnegative_counts(fitted + sample(residuals, n, replace = TRUE)))
  }
  if (method == "wild") {
    signs <- sample(c(-1, 1), n, replace = TRUE)
    return(round_nonnegative_counts(fitted + residuals * signs))
  }
  if (method == "moving_block") {
    sampled <- moving_block_sample(residuals, n, settings$ebola$moving_block_length)
    return(round_nonnegative_counts(fitted + sampled))
  }
  if (method == "negative_binomial") {
    size <- estimate_nb_size(fitted + residuals, fitted, fallback = 30)
    return(stats::rnbinom(n, mu = pmax(fitted, 1e-8), size = size))
  }
  stop("Unknown bootstrap method: ", method, call. = FALSE)
}

generate_observation_noise <- function(method, predicted_mean, residuals, settings) {
  n <- length(predicted_mean)
  residuals <- center_residuals(residuals, "median")
  if (method == "iid_residual") {
    return(clip_nonnegative(predicted_mean + sample(residuals, n, replace = TRUE)))
  }
  if (method == "wild") {
    sampled <- sample(residuals, n, replace = TRUE)
    signs <- sample(c(-1, 1), n, replace = TRUE)
    return(clip_nonnegative(predicted_mean + sampled * signs))
  }
  if (method == "moving_block") {
    sampled <- moving_block_sample(residuals, n, settings$ebola$moving_block_length)
    return(clip_nonnegative(predicted_mean + sampled))
  }
  if (method == "negative_binomial") {
    size <- estimate_nb_size(predicted_mean + sample(residuals, n, replace = TRUE), predicted_mean, fallback = 30)
    return(stats::rnbinom(n, mu = pmax(predicted_mean, 1e-8), size = size))
  }
  stop("Unknown predictive method: ", method, call. = FALSE)
}

conditional_predictive_paths <- function(predicted_mean, fitted_training, observed_training,
                                         replications, method, settings, seed) {
  set.seed(seed)
  residuals <- observed_training - fitted_training
  paths <- matrix(NA_real_, nrow = length(predicted_mean), ncol = replications)
  for (replication in seq_len(replications)) {
    paths[, replication] <- generate_observation_noise(method, predicted_mean, residuals, settings)
  }
  paths
}

bootstrap_predictive_paths <- function(fit, observations, training_times, prediction_times,
                                       replications, method, settings, seed) {
  set.seed(seed)
  fitted_training <- predict_from_fit(fit, training_times)
  base_prediction <- predict_from_fit(fit, prediction_times)
  residuals <- observations - fitted_training
  number_of_times <- length(prediction_times)
  paths <- matrix(NA_real_, nrow = number_of_times, ncol = replications)
  parameter_draws <- matrix(NA_real_, nrow = replications, ncol = length(fit$parameters))
  colnames(parameter_draws) <- names(fit$parameters)
  successful_refits <- logical(replications)

  one_bootstrap <- function(replication) {
    set.seed(seed + replication)
    bootstrap_observations <- generate_bootstrap_observations(method, fitted_training, residuals, settings)
    bootstrap_starts <- generate_starting_values(
      driver = fit$driver,
      settings = settings,
      observations = bootstrap_observations,
      number_of_starts = settings$optimizer$bootstrap_starting_values,
      initial = fit$parameters,
      beta_check_times = c(0, prediction_times),
      fixed_parameters = fit$fixed_parameters
    )
    bootstrap_fit <- tryCatch(
      fit_seir_model(
        observations = bootstrap_observations,
        interval_end_times = training_times,
        driver = fit$driver,
        loss = fit$loss,
        settings = settings,
        starting_values = bootstrap_starts,
        beta_check_times = c(0, prediction_times),
        fixed_parameters = fit$fixed_parameters
      ),
      error = function(e) NULL
    )
    successful <- !is.null(bootstrap_fit) && identical(as.integer(bootstrap_fit$convergence), 0L)
    if (successful) {
      mean_curve <- predict_from_fit(bootstrap_fit, prediction_times)
      parameters <- bootstrap_fit$parameters
      path <- generate_observation_noise(method, mean_curve, residuals, settings)
    } else {
      parameters <- stats::setNames(rep(NA_real_, length(fit$parameters)), names(fit$parameters))
      path <- rep(NA_real_, length(prediction_times))
    }
    list(path = path, parameters = parameters, successful = successful)
  }

  ids <- seq_len(replications)
  use_forking <- settings$parallel$cores > 1L && .Platform$OS.type != "windows"
  if (use_forking) {
    results <- parallel::mclapply(
      ids, one_bootstrap,
      mc.cores = settings$parallel$cores,
      mc.preschedule = FALSE,
      mc.set.seed = FALSE
    )
  } else {
    results <- lapply(ids, one_bootstrap)
  }

  for (replication in ids) {
    paths[, replication] <- results[[replication]]$path
    parameter_draws[replication, ] <- results[[replication]]$parameters
    successful_refits[replication] <- results[[replication]]$successful
  }

  successful_fraction <- mean(successful_refits)
  if (successful_fraction < settings$ebola$minimum_successful_refit_fraction) {
    warning(
      "Bootstrap success fraction was ", round(100 * successful_fraction, 1),
      "% for ", fit$driver, " ", fit$loss, " under ", method, ".",
      call. = FALSE
    )
  }
  list(
    paths = paths,
    parameter_draws = parameter_draws,
    successful_refit_fraction = successful_fraction,
    method = method,
    residuals = residuals
  )
}
