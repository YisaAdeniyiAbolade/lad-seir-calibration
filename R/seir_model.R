supported_drivers <- function() c("cosine", "exponential", "logistic_decline")

parameter_names <- function(driver) {
  driver <- match.arg(driver, supported_drivers())
  switch(
    driver,
    cosine = c("beta0", "sigma", "gamma", "a", "omega", "E0", "I0"),
    exponential = c("beta0", "sigma", "gamma", "a", "b", "E0", "I0"),
    logistic_decline = c("beta0", "sigma", "gamma", "q", "k", "tau", "E0", "I0")
  )
}

name_parameters <- function(values, driver) {
  required <- parameter_names(driver)
  if (!is.null(names(values)) && all(required %in% names(values))) {
    return(stats::setNames(as.numeric(values[required]), required))
  }
  if (length(values) != length(required)) {
    stop("Incorrect number of parameters for driver '", driver, "'.", call. = FALSE)
  }
  stats::setNames(as.numeric(values), required)
}

true_parameters <- function(settings, driver) {
  values <- switch(
    driver,
    cosine = c(settings$model$true_common, settings$model$true_cosine, settings$model$true_initial),
    exponential = c(settings$model$true_common, settings$model$true_exponential, settings$model$true_initial),
    logistic_decline = c(settings$model$true_common, settings$model$true_logistic_decline, settings$model$true_initial)
  )
  name_parameters(values, driver)
}

transmission_rate <- function(time, parameters, driver) {
  parameters <- name_parameters(parameters, driver)
  beta0 <- unname(parameters["beta0"])
  if (driver == "cosine") {
    return(beta0 * (1 + unname(parameters["a"]) * cos(unname(parameters["omega"]) * time)))
  }
  if (driver == "exponential") {
    return(beta0 * (1 + unname(parameters["a"]) * exp(unname(parameters["b"]) * time)))
  }
  q <- unname(parameters["q"])
  k <- unname(parameters["k"])
  tau <- unname(parameters["tau"])
  beta0 * (q + (1 - q) / (1 + exp(k * (time - tau))))
}

initial_state <- function(parameters, population, removed_initial = 0) {
  exposed <- unname(parameters["E0"])
  infectious <- unname(parameters["I0"])
  susceptible <- population - exposed - infectious - removed_initial
  c(S = susceptible, E = exposed, I = infectious, R = removed_initial, C = 0)
}

parameter_bounds <- function(driver, settings, maximum_observed_cases, maximum_time = 365) {
  driver <- match.arg(driver, supported_drivers())
  bounds <- settings$model$bounds
  population <- settings$model$population
  initial_upper <- min(max(100, 10 * maximum_observed_cases), 0.10 * population)

  common_lower <- c(beta0 = bounds$beta0[1], sigma = bounds$sigma[1], gamma = bounds$gamma[1])
  common_upper <- c(beta0 = bounds$beta0[2], sigma = bounds$sigma[2], gamma = bounds$gamma[2])

  if (driver == "cosine") {
    lower <- c(common_lower,
      a = bounds$cosine_amplitude[1],
      omega = 2 * pi / bounds$cosine_period_days[2],
      E0 = 1e-6, I0 = 1e-6)
    upper <- c(common_upper,
      a = bounds$cosine_amplitude[2],
      omega = 2 * pi / bounds$cosine_period_days[1],
      E0 = initial_upper, I0 = initial_upper)
  } else if (driver == "exponential") {
    lower <- c(common_lower,
      a = bounds$exponential_amplitude[1],
      b = bounds$exponential_rate[1],
      E0 = 1e-6, I0 = 1e-6)
    upper <- c(common_upper,
      a = bounds$exponential_amplitude[2],
      b = bounds$exponential_rate[2],
      E0 = initial_upper, I0 = initial_upper)
  } else {
    tau_upper <- bounds$logistic_midpoint_days[2]
    lower <- c(common_lower,
      q = bounds$logistic_long_run_fraction[1],
      k = bounds$logistic_decline_rate[1],
      tau = bounds$logistic_midpoint_days[1],
      E0 = 1e-6, I0 = 1e-6)
    upper <- c(common_upper,
      q = bounds$logistic_long_run_fraction[2],
      k = bounds$logistic_decline_rate[2],
      tau = tau_upper,
      E0 = initial_upper, I0 = initial_upper)
  }
  list(lower = lower, upper = upper)
}

valid_parameters <- function(parameters, driver, settings, beta_check_times) {
  parameters <- name_parameters(parameters, driver)
  population <- settings$model$population
  removed_initial <- settings$model$removed_initial
  if (any(!is.finite(parameters))) return(FALSE)
  if (parameters["beta0"] <= 0 || parameters["sigma"] <= 0 || parameters["gamma"] <= 0) return(FALSE)
  if (parameters["E0"] < 0 || parameters["I0"] < 0) return(FALSE)
  if (parameters["E0"] + parameters["I0"] + removed_initial >= population) return(FALSE)

  beta_values <- transmission_rate(beta_check_times, parameters, driver)
  if (any(!is.finite(beta_values))) return(FALSE)
  if (min(beta_values) < settings$model$beta_floor) return(FALSE)
  if (max(beta_values) > settings$model$beta_ceiling) return(FALSE)
  TRUE
}

seir_derivatives <- function(time, state, model_input) {
  parameters <- model_input$parameters
  driver <- model_input$driver
  population <- model_input$population
  susceptible <- state["S"]
  exposed <- state["E"]
  infectious <- state["I"]
  beta <- transmission_rate(time, parameters, driver)
  sigma <- unname(parameters["sigma"])
  gamma <- unname(parameters["gamma"])
  infection_flow <- beta * susceptible * infectious / population
  progression_flow <- sigma * exposed
  removal_flow <- gamma * infectious
  list(c(
    S = -infection_flow,
    E = infection_flow - progression_flow,
    I = progression_flow - removal_flow,
    R = removal_flow,
    C = progression_flow
  ))
}

solve_seir <- function(parameters, driver, times, settings) {
  check_required_packages()
  parameters <- name_parameters(parameters, driver)
  times <- sort(unique(as.numeric(times)))
  if (length(times) < 2L || abs(times[1]) > 1e-12) {
    stop("The ODE time grid must begin at zero.", call. = FALSE)
  }
  if (!valid_parameters(parameters, driver, settings, beta_check_times = times)) {
    stop("Invalid parameter vector.", call. = FALSE)
  }
  result <- deSolve::ode(
    y = initial_state(parameters, settings$model$population, settings$model$removed_initial),
    times = times,
    func = seir_derivatives,
    parms = list(parameters = parameters, driver = driver, population = settings$model$population),
    method = settings$solver$method,
    rtol = settings$solver$rtol,
    atol = settings$solver$atol
  )
  as.data.frame(result)
}

model_interval_incidence <- function(parameters, driver, interval_end_times, settings) {
  interval_end_times <- as.numeric(interval_end_times)
  if (any(!is.finite(interval_end_times)) || any(interval_end_times <= 0) ||
      is.unsorted(interval_end_times, strictly = TRUE)) {
    stop("Interval end times must be finite, positive, and strictly increasing.", call. = FALSE)
  }
  solution <- solve_seir(parameters, driver, c(0, interval_end_times), settings)
  clip_nonnegative(as.numeric(diff(solution$C)))
}

initial_parameter_guess <- function(driver, settings, observations, maximum_time) {
  first_count <- max(1, observations[1])
  exposed_initial <- min(max(1, 2 * first_count), 0.01 * settings$model$population)
  infectious_initial <- min(max(1, first_count), 0.01 * settings$model$population)
  guess <- switch(
    driver,
    cosine = c(beta0 = 0.40, sigma = 1 / 11.4, gamma = 1 / 7,
               a = 0.15, omega = 2 * pi / max(60, maximum_time), E0 = exposed_initial, I0 = infectious_initial),
    exponential = c(beta0 = 0.40, sigma = 1 / 11.4, gamma = 1 / 7,
                    a = 0.25, b = -0.01, E0 = exposed_initial, I0 = infectious_initial),
    logistic_decline = c(beta0 = 0.50, sigma = 1 / 11.4, gamma = 1 / 7,
                         q = 0.30, k = 0.05, tau = 0.55 * maximum_time,
                         E0 = exposed_initial, I0 = infectious_initial)
  )
  limits <- parameter_bounds(driver, settings, max(observations, na.rm = TRUE), maximum_time)
  name_parameters(pmin(pmax(guess, limits$lower), limits$upper), driver)
}
