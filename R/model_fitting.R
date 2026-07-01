log_uniform <- function(lower, upper) exp(stats::runif(1, log(lower), log(upper)))

random_parameter_start <- function(driver, limits) {
  result <- numeric(length(limits$lower))
  names(result) <- names(limits$lower)
  positive_log_scale <- intersect(c("beta0", "sigma", "gamma", "omega", "k", "tau", "E0", "I0"), names(result))
  for (parameter in names(result)) {
    if (parameter %in% positive_log_scale && limits$lower[parameter] > 0) {
      result[parameter] <- log_uniform(limits$lower[parameter], limits$upper[parameter])
    } else {
      result[parameter] <- stats::runif(1, limits$lower[parameter], limits$upper[parameter])
    }
  }
  name_parameters(result, driver)
}

generate_starting_values <- function(driver, settings, observations, number_of_starts = NULL,
                                     initial = NULL, beta_check_times = NULL,
                                     fixed_parameters = numeric(0)) {
  number_of_starts <- number_of_starts %||% settings$optimizer$starting_values
  maximum_time <- max(beta_check_times %||% length(observations))
  limits <- parameter_bounds(driver, settings, max(observations, na.rm = TRUE), maximum_time)
  if (is.null(beta_check_times)) beta_check_times <- c(0, maximum_time)

  first <- if (is.null(initial)) {
    initial_parameter_guess(driver, settings, observations, maximum_time)
  } else {
    name_parameters(initial, driver)
  }
  if (length(fixed_parameters) > 0L) first[names(fixed_parameters)] <- fixed_parameters
  first <- name_parameters(pmin(pmax(first, limits$lower), limits$upper), driver)

  starts <- list(first)
  attempts <- 0L
  maximum_attempts <- max(200L, 100L * number_of_starts)
  while (length(starts) < number_of_starts && attempts < maximum_attempts) {
    attempts <- attempts + 1L
    candidate <- random_parameter_start(driver, limits)
    if (length(fixed_parameters) > 0L) candidate[names(fixed_parameters)] <- fixed_parameters
    if (valid_parameters(candidate, driver, settings, beta_check_times)) {
      starts[[length(starts) + 1L]] <- candidate
    }
  }
  if (length(starts) < number_of_starts) {
    warning("Only ", length(starts), " valid starts were generated for ", driver, ".", call. = FALSE)
  }
  starts
}

fit_seir_model <- function(observations, interval_end_times, driver, loss, settings,
                           starting_values = NULL, beta_check_times = NULL,
                           fixed_parameters = numeric(0)) {
  observations <- as.numeric(observations)
  interval_end_times <- as.numeric(interval_end_times)
  driver <- match.arg(driver, supported_drivers())
  loss <- match.arg(loss, c("LAD", "LSQ"))
  if (length(observations) != length(interval_end_times)) {
    stop("Observation and time vectors must have the same length.", call. = FALSE)
  }
  if (is.null(beta_check_times)) beta_check_times <- c(0, interval_end_times)
  maximum_time <- max(beta_check_times)
  limits <- parameter_bounds(driver, settings, max(observations, na.rm = TRUE), maximum_time)
  fixed_parameters <- fixed_parameters[intersect(names(fixed_parameters), parameter_names(driver))]
  if (length(fixed_parameters) > 0L) {
    if (any(fixed_parameters < limits$lower[names(fixed_parameters)]) ||
        any(fixed_parameters > limits$upper[names(fixed_parameters)])) {
      stop("A fixed parameter lies outside its configured bounds.", call. = FALSE)
    }
  }
  free_names <- setdiff(parameter_names(driver), names(fixed_parameters))
  if (length(free_names) == 0L) stop("At least one parameter must remain free.", call. = FALSE)

  if (is.null(starting_values)) {
    starting_values <- generate_starting_values(
      driver, settings, observations,
      beta_check_times = beta_check_times,
      fixed_parameters = fixed_parameters
    )
  }

  objective <- function(free_values) {
    seir_objective(
      free_parameter_vector = free_values,
      observations = observations,
      interval_end_times = interval_end_times,
      driver = driver,
      loss = loss,
      settings = settings,
      beta_check_times = beta_check_times,
      fixed_parameters = fixed_parameters
    )
  }

  lower <- limits$lower[free_names]
  upper <- limits$upper[free_names]
  optimization_runs <- vector("list", length(starting_values))
  for (index in seq_along(starting_values)) {
    full_start <- name_parameters(starting_values[[index]], driver)
    if (length(fixed_parameters) > 0L) full_start[names(fixed_parameters)] <- fixed_parameters
    free_start <- pmin(pmax(full_start[free_names], lower), upper)
    optimization_runs[[index]] <- tryCatch(
      stats::optim(
        par = free_start,
        fn = objective,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(
          maxit = settings$optimizer$maximum_iterations,
          factr = settings$optimizer$factr,
          pgtol = settings$optimizer$projected_gradient_tolerance
        )
      ),
      error = function(e) list(
        par = free_start, value = Inf, convergence = 999L, message = conditionMessage(e)
      )
    )
  }

  values <- vapply(optimization_runs, function(x) x$value %||% Inf, numeric(1))
  codes <- vapply(optimization_runs, function(x) as.integer(x$convergence %||% 999L), integer(1))
  finite <- is.finite(values)
  converged <- finite & codes == 0L
  if (any(converged)) {
    candidate_indices <- which(converged)
    best_index <- candidate_indices[which.min(values[candidate_indices])]
  } else if (any(finite)) {
    best_index <- which(finite)[which.min(values[finite])]
  } else {
    stop("All optimization starts failed for ", driver, " with ", loss, ".", call. = FALSE)
  }

  best <- optimization_runs[[best_index]]
  parameters <- compose_full_parameters(best$par, driver, fixed_parameters)
  fitted_values <- model_interval_incidence(parameters, driver, interval_end_times, settings)
  run_summary <- data.frame(
    start = seq_along(optimization_runs),
    objective = values,
    convergence = codes,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      parameters = parameters,
      free_parameters = free_names,
      fixed_parameters = fixed_parameters,
      objective = best$value,
      convergence = as.integer(best$convergence),
      message = best$message %||% "",
      fitted = fitted_values,
      residuals = observations - fitted_values,
      driver = driver,
      loss = loss,
      interval_end_times = interval_end_times,
      observations = observations,
      optimization_runs = run_summary,
      settings = settings
    ),
    class = "seir_fit"
  )
}

fit_loss_pair <- function(observations, interval_end_times, driver, settings,
                          beta_check_times = NULL, fixed_parameters = numeric(0)) {
  starts <- generate_starting_values(
    driver, settings, observations,
    beta_check_times = beta_check_times,
    fixed_parameters = fixed_parameters
  )
  list(
    LAD = fit_seir_model(observations, interval_end_times, driver, "LAD", settings,
                         starts, beta_check_times, fixed_parameters),
    LSQ = fit_seir_model(observations, interval_end_times, driver, "LSQ", settings,
                         starts, beta_check_times, fixed_parameters)
  )
}

predict_from_fit <- function(fit, interval_end_times) {
  model_interval_incidence(fit$parameters, fit$driver, interval_end_times, fit$settings)
}
