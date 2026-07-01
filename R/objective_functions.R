compose_full_parameters <- function(free_values, driver, fixed_parameters = numeric(0)) {
  required <- parameter_names(driver)
  full <- stats::setNames(rep(NA_real_, length(required)), required)
  fixed_parameters <- fixed_parameters[intersect(names(fixed_parameters), required)]
  full[names(fixed_parameters)] <- fixed_parameters
  free_names <- setdiff(required, names(fixed_parameters))
  if (length(free_values) != length(free_names)) {
    stop("Incorrect number of free parameters.", call. = FALSE)
  }
  full[free_names] <- as.numeric(free_values)
  full
}

seir_objective <- function(free_parameter_vector, observations, interval_end_times, driver, loss,
                           settings, beta_check_times, fixed_parameters = numeric(0)) {
  parameters <- compose_full_parameters(free_parameter_vector, driver, fixed_parameters)
  if (!valid_parameters(parameters, driver, settings, beta_check_times)) {
    return(.Machine$double.xmax / 1000)
  }
  predictions <- tryCatch(
    model_interval_incidence(parameters, driver, interval_end_times, settings),
    error = function(e) NULL
  )
  if (is.null(predictions) || length(predictions) != length(observations) || any(!is.finite(predictions))) {
    return(.Machine$double.xmax / 1000)
  }
  residuals <- observations - predictions
  if (loss == "LAD") sum(abs(residuals)) else sum(residuals^2)
}
