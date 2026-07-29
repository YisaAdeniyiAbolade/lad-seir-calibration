# User-facing package interface -------------------------------------------------

validate_ladseir_series <- function(observed, interval_end_times) {
  observed <- as.numeric(observed)
  interval_end_times <- as.numeric(interval_end_times)

  if (!length(observed)) {
    stop("'observed' must contain at least one reporting interval.", call. = FALSE)
  }
  if (length(observed) != length(interval_end_times)) {
    stop("'observed' and 'interval_end_times' must have the same length.", call. = FALSE)
  }
  if (any(!is.finite(observed)) || any(observed < 0)) {
    stop("'observed' must contain finite, nonnegative values.", call. = FALSE)
  }
  if (any(!is.finite(interval_end_times)) || any(interval_end_times <= 0) ||
      is.unsorted(interval_end_times, strictly = TRUE)) {
    stop("'interval_end_times' must be finite, positive, and strictly increasing.", call. = FALSE)
  }
  list(observed = observed, interval_end_times = interval_end_times)
}

normalize_ladseir_starts <- function(starting_values, driver) {
  if (is.null(starting_values)) return(NULL)
  if (is.numeric(starting_values)) return(list(name_parameters(starting_values, driver)))
  if (!is.list(starting_values) || !length(starting_values)) {
    stop("'starting_values' must be a named numeric vector or a nonempty list of vectors.", call. = FALSE)
  }
  lapply(starting_values, name_parameters, driver = driver)
}

as_ladseir_fit <- function(x, call = NULL) {
  x$call <- call
  class(x) <- unique(c("ladseir_fit", class(x)))
  x
}

validate_ladseir_fixed_parameters <- function(fixed_parameters, driver) {
  if (is.null(fixed_parameters) || !length(fixed_parameters)) return(numeric(0))
  if (!is.numeric(fixed_parameters) || is.null(names(fixed_parameters)) ||
      any(!nzchar(names(fixed_parameters))) || anyDuplicated(names(fixed_parameters))) {
    stop("'fixed_parameters' must be a uniquely named numeric vector.", call. = FALSE)
  }
  unknown <- setdiff(names(fixed_parameters), parameter_names(driver))
  if (length(unknown)) {
    stop("Unknown fixed parameter(s) for ", driver, ": ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  if (any(!is.finite(fixed_parameters))) {
    stop("'fixed_parameters' must contain only finite values.", call. = FALSE)
  }
  fixed_parameters
}

resolve_ladseir_settings <- function(settings, population = NULL, number_of_starts = NULL) {
  if (is.null(settings)) {
    settings <- ladseir_settings(population = population %||% 1000000)
  } else if (!is.list(settings) || is.null(settings$model) || is.null(settings$optimizer)) {
    stop("'settings' must be created by ladseir_settings().", call. = FALSE)
  }
  if (!is.null(population)) {
    if (length(population) != 1L || !is.finite(population) || population <= 0) {
      stop("'population' must be one positive finite value.", call. = FALSE)
    }
    if (!is.null(settings$model$removed_initial) && settings$model$removed_initial >= population) {
      stop("'population' must exceed the initial removed population.", call. = FALSE)
    }
    settings$model$population <- as.numeric(population)
  }
  if (!is.null(number_of_starts)) {
    if (length(number_of_starts) != 1L || !is.finite(number_of_starts) ||
        number_of_starts < 1 || number_of_starts != floor(number_of_starts)) {
      stop("'number_of_starts' must be a positive integer.", call. = FALSE)
    }
    settings$optimizer$starting_values <- as.integer(number_of_starts)
  }
  settings
}

#' Configure LAD-SEIR estimation
#'
#' Creates the settings object used by the package. The defaults match the
#' manuscript reproducibility configuration, and each computational setting can
#' be adjusted for application-specific analyses.
#'
#' @param population Total population size.
#' @param removed_initial Initial removed population.
#' @param starting_values Number of multistart optimization values.
#' @param maximum_iterations Maximum L-BFGS-B iterations per start.
#' @param cores Number of local parallel workers used by bootstrap routines.
#' @param solver_method ODE solver passed to [deSolve::ode()].
#' @param rtol,atol Relative and absolute ODE tolerances.
#'
#' @return An object of class `ladseir_settings`.
#' @export
ladseir_settings <- function(population = 1000000,
                             removed_initial = 0,
                             starting_values = 12L,
                             maximum_iterations = 3000L,
                             cores = 1L,
                             solver_method = "lsoda",
                             rtol = 1e-9,
                             atol = 1e-9) {
  settings <- make_analysis_settings()

  numeric_arguments <- list(
    population = population, removed_initial = removed_initial,
    starting_values = starting_values, maximum_iterations = maximum_iterations,
    cores = cores, rtol = rtol, atol = atol
  )
  invalid_scalar <- vapply(
    numeric_arguments,
    function(x) length(x) != 1L || !is.numeric(x) || !is.finite(x),
    logical(1)
  )
  if (any(invalid_scalar)) {
    stop("Every numeric setting must be one finite numeric value.", call. = FALSE)
  }
  if (population <= 0 || removed_initial < 0 || removed_initial >= population) {
    stop("Population settings are invalid.", call. = FALSE)
  }
  integer_settings <- c(starting_values, maximum_iterations, cores)
  if (any(integer_settings < 1) || any(integer_settings != floor(integer_settings))) {
    stop("Starting values, iterations, and cores must be positive integers.", call. = FALSE)
  }
  if (rtol <= 0 || atol <= 0) {
    stop("ODE tolerances must be positive.", call. = FALSE)
  }
  if (length(solver_method) != 1L || !is.character(solver_method) || !nzchar(solver_method)) {
    stop("'solver_method' must be one nonempty character value.", call. = FALSE)
  }

  settings$model$population <- as.numeric(population)
  settings$model$removed_initial <- as.numeric(removed_initial)
  settings$optimizer$starting_values <- as.integer(starting_values)
  settings$optimizer$maximum_iterations <- as.integer(maximum_iterations)
  settings$parallel$cores <- as.integer(cores)
  settings$solver$method <- as.character(solver_method)[1]
  settings$solver$rtol <- as.numeric(rtol)
  settings$solver$atol <- as.numeric(atol)
  class(settings) <- c("ladseir_settings", "list")
  settings
}

#' Fit a time-varying SEIR model by LAD or LSQ
#'
#' Fits reporting-interval incidence using constrained multistart L-BFGS-B
#' optimization. The fitted target is incidence accumulated between adjacent
#' reporting times, not cumulative incidence.
#'
#' @param observed Nonnegative incidence observed in successive reporting intervals.
#' @param interval_end_times Strictly increasing interval end times measured in days.
#' @param population Total population. Ignored when `settings` is supplied unless
#'   a non-`NULL` value is explicitly provided.
#' @param driver Transmission family: `"cosine"`, `"exponential"`, or
#'   `"logistic_decline"`.
#' @param loss Calibration loss: `"LAD"` or `"LSQ"`.
#' @param settings Optional object from [ladseir_settings()].
#' @param number_of_starts Optional override for the multistart count.
#' @param starting_values Optional named parameter vector or list of vectors.
#' @param fixed_parameters Named parameters to hold fixed during optimization.
#' @param seed Optional random seed used for start generation.
#' @param beta_check_times Optional time grid on which transmission positivity
#'   and upper bounds are checked.
#'
#' @return An object of class `ladseir_fit`.
#' @export
fit_lad_seir <- function(observed,
                         interval_end_times = seq_along(observed),
                         population = NULL,
                         driver = c("cosine", "exponential", "logistic_decline"),
                         loss = c("LAD", "LSQ"),
                         settings = NULL,
                         number_of_starts = NULL,
                         starting_values = NULL,
                         fixed_parameters = numeric(0),
                         seed = NULL,
                         beta_check_times = NULL) {
  driver <- match.arg(driver)
  loss <- match.arg(loss)
  validated <- validate_ladseir_series(observed, interval_end_times)
  observed <- validated$observed
  interval_end_times <- validated$interval_end_times

  settings <- resolve_ladseir_settings(settings, population, number_of_starts)
  fixed_parameters <- validate_ladseir_fixed_parameters(fixed_parameters, driver)
  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.finite(seed)) stop("'seed' must be one finite value.", call. = FALSE)
    set.seed(as.integer(seed)[1])
  }
  if (!is.null(beta_check_times) &&
      (any(!is.finite(beta_check_times)) || any(beta_check_times < 0))) {
    stop("'beta_check_times' must contain finite, nonnegative times.", call. = FALSE)
  }
  beta_check_times <- sort(unique(c(0, interval_end_times, beta_check_times)))

  starts <- normalize_ladseir_starts(starting_values, driver)
  if (is.null(starts)) {
    starts <- generate_starting_values(
      driver = driver,
      settings = settings,
      observations = observed,
      number_of_starts = settings$optimizer$starting_values,
      beta_check_times = beta_check_times,
      fixed_parameters = fixed_parameters
    )
  }

  fit <- fit_seir_model(
    observations = observed,
    interval_end_times = interval_end_times,
    driver = driver,
    loss = loss,
    settings = settings,
    starting_values = starts,
    beta_check_times = beta_check_times,
    fixed_parameters = fixed_parameters
  )
  as_ladseir_fit(fit, match.call())
}

#' Compare LAD and LSQ with identical starting values
#'
#' @inheritParams fit_lad_seir
#'
#' @return A `ladseir_comparison` containing `LAD` and `LSQ` fits.
#' @export
compare_lad_lsq <- function(observed,
                            interval_end_times = seq_along(observed),
                            population = NULL,
                            driver = c("cosine", "exponential", "logistic_decline"),
                            settings = NULL,
                            number_of_starts = NULL,
                            starting_values = NULL,
                            fixed_parameters = numeric(0),
                            seed = NULL,
                            beta_check_times = NULL) {
  driver <- match.arg(driver)
  validated <- validate_ladseir_series(observed, interval_end_times)
  observed <- validated$observed
  interval_end_times <- validated$interval_end_times

  settings <- resolve_ladseir_settings(settings, population, number_of_starts)
  fixed_parameters <- validate_ladseir_fixed_parameters(fixed_parameters, driver)
  if (!is.null(seed)) {
    if (length(seed) != 1L || !is.finite(seed)) stop("'seed' must be one finite value.", call. = FALSE)
    set.seed(as.integer(seed)[1])
  }
  if (!is.null(beta_check_times) &&
      (any(!is.finite(beta_check_times)) || any(beta_check_times < 0))) {
    stop("'beta_check_times' must contain finite, nonnegative times.", call. = FALSE)
  }
  beta_check_times <- sort(unique(c(0, interval_end_times, beta_check_times)))

  starts <- normalize_ladseir_starts(starting_values, driver)
  if (is.null(starts)) {
    starts <- generate_starting_values(
      driver, settings, observed,
      number_of_starts = settings$optimizer$starting_values,
      beta_check_times = beta_check_times,
      fixed_parameters = fixed_parameters
    )
  }

  lad <- fit_seir_model(observed, interval_end_times, driver, "LAD", settings,
                        starts, beta_check_times, fixed_parameters)
  lsq <- fit_seir_model(observed, interval_end_times, driver, "LSQ", settings,
                        starts, beta_check_times, fixed_parameters)
  result <- list(
    LAD = as_ladseir_fit(lad),
    LSQ = as_ladseir_fit(lsq),
    shared_starting_values = starts,
    call = match.call()
  )
  class(result) <- "ladseir_comparison"
  result
}

#' Simulate reporting-interval incidence from a LAD-SEIR model
#'
#' @param parameters Named model parameter vector.
#' @param interval_end_times Strictly increasing interval end times in days.
#' @param population Total population.
#' @param driver Transmission family.
#' @param size Optional negative-binomial size. When omitted, only the model mean
#'   is returned.
#' @param seed Optional simulation seed.
#' @param settings Optional settings object.
#'
#' @return A data frame containing interval end time, mean incidence, and, when
#'   `size` is supplied, simulated observed incidence.
#' @export
simulate_ladseir <- function(parameters,
                             interval_end_times,
                             population = NULL,
                             driver = c("cosine", "exponential", "logistic_decline"),
                             size = NULL,
                             seed = NULL,
                             settings = NULL) {
  driver <- match.arg(driver)
  settings <- resolve_ladseir_settings(settings, population)
  parameters <- name_parameters(parameters, driver)
  mean_incidence <- model_interval_incidence(parameters, driver, interval_end_times, settings)
  result <- data.frame(
    interval_end_time = as.numeric(interval_end_times),
    mean_incidence = mean_incidence,
    stringsAsFactors = FALSE
  )
  if (!is.null(size)) {
    if (length(size) != 1L || !is.finite(size) || size <= 0) {
      stop("'size' must be one positive finite value.", call. = FALSE)
    }
    if (!is.null(seed)) {
      if (length(seed) != 1L || !is.finite(seed)) stop("'seed' must be one finite value.", call. = FALSE)
      set.seed(as.integer(seed)[1])
    }
    result$observed <- stats::rnbinom(nrow(result), mu = pmax(mean_incidence, 1e-8), size = size)
  }
  result
}

#' Forecast future reporting intervals
#'
#' Generates future mean forecasts or negative-binomial/residual predictive
#' intervals using the fitted calibration residuals.
#'
#' @param object A `ladseir_fit` object.
#' @param horizon Number of future reporting intervals.
#' @param interval_length Reporting-interval length. By default it is inferred
#'   from the fitted time grid, which must then be regular.
#' @param interval Return predictive intervals when `TRUE`.
#' @param level Central predictive interval level.
#' @param draws Number of predictive draws.
#' @param method Predictive method: `"negative_binomial"`, `"iid_residual"`,
#'   `"wild"`, or `"moving_block"`.
#' @param seed Random seed for predictive draws.
#'
#' @return A data frame of future forecasts.
#' @export
forecast_lad_seir <- function(object,
                              horizon = 5L,
                              interval_length = NULL,
                              interval = TRUE,
                              level = 0.95,
                              draws = 1000L,
                              method = c("negative_binomial", "iid_residual", "wild", "moving_block"),
                              seed = 1L) {
  if (!inherits(object, "ladseir_fit")) stop("'object' must be a ladseir_fit.", call. = FALSE)
  method <- match.arg(method)
  if (length(horizon) != 1L || !is.numeric(horizon) || !is.finite(horizon) ||
      horizon < 1 || horizon != floor(horizon)) {
    stop("'horizon' must be a positive integer.", call. = FALSE)
  }
  horizon <- as.integer(horizon)
  if (is.null(interval_length)) {
    differences <- diff(c(0, object$interval_end_times))
    if (!length(differences) || max(abs(differences - differences[1])) > 1e-8) {
      stop("The fitted intervals are irregular; supply 'interval_length'.", call. = FALSE)
    }
    interval_length <- differences[1]
  }
  if (length(interval_length) != 1L || !is.numeric(interval_length) ||
      !is.finite(interval_length) || interval_length <= 0) {
    stop("'interval_length' must be one positive finite value.", call. = FALSE)
  }
  future_times <- tail(object$interval_end_times, 1) + interval_length * seq_len(horizon)
  all_times <- c(object$interval_end_times, future_times)
  all_means <- predict_from_fit(object, all_times)
  future_means <- tail(all_means, horizon)

  result <- data.frame(
    horizon = seq_len(horizon),
    interval_end_time = future_times,
    mean = future_means,
    stringsAsFactors = FALSE
  )
  if (!isTRUE(interval)) return(result)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("'level' must lie strictly between zero and one.", call. = FALSE)
  }
  if (length(draws) != 1L || !is.numeric(draws) || !is.finite(draws) ||
      draws < 2 || draws != floor(draws)) stop("'draws' must be an integer of at least 2.", call. = FALSE)
  draws <- as.integer(draws)

  if (length(seed) != 1L || !is.finite(seed)) stop("'seed' must be one finite value.", call. = FALSE)
  paths <- conditional_predictive_paths(
    predicted_mean = future_means,
    fitted_training = object$fitted,
    observed_training = object$observations,
    replications = draws,
    method = method,
    settings = object$settings,
    seed = as.integer(seed)[1]
  )
  alpha <- 1 - level
  result$median <- apply(paths, 1, safe_quantile, probability = 0.5)
  result$lower <- apply(paths, 1, safe_quantile, probability = alpha / 2)
  result$upper <- apply(paths, 1, safe_quantile, probability = 1 - alpha / 2)
  attr(result, "predictive_draws") <- paths
  result
}

#' Load a bundled synthetic RAPIDD Ebola scenario
#'
#' @param scenario Integer from 1 to 4.
#'
#' @return A data frame with `date`, `day`, `cases`, `week`, and
#'   `interval_end_time` in days.
#' @export
ladseir_example_data <- function(scenario = 1L) {
  scenario <- as.integer(scenario)[1]
  if (!scenario %in% 1:4) stop("'scenario' must be 1, 2, 3, or 4.", call. = FALSE)
  file <- system.file("extdata", paste0("ebola_scenario", scenario, ".csv"), package = "ladseir")
  if (!nzchar(file)) stop("Bundled example data could not be located.", call. = FALSE)
  data <- utils::read.csv(file, stringsAsFactors = FALSE)
  data$date <- as.Date(data$date)
  data$week <- seq_len(nrow(data))
  interval <- if (nrow(data) > 1L) as.numeric(stats::median(diff(data$date))) else 7
  data$interval_end_time <- interval * data$week
  data
}

# S3 methods -------------------------------------------------------------------

#' @export
print.ladseir_settings <- function(x, ...) {
  cat("<ladseir_settings>\n")
  cat("  population       :", format(x$model$population, scientific = FALSE), "\n")
  cat("  optimizer starts :", x$optimizer$starting_values, "\n")
  cat("  max iterations   :", x$optimizer$maximum_iterations, "\n")
  cat("  ODE solver       :", x$solver$method, "\n")
  invisible(x)
}

#' @export
print.ladseir_fit <- function(x, ...) {
  metrics <- point_metrics(x$observations, x$fitted)
  cat("<ladseir_fit>\n")
  cat("  driver      :", x$driver, "\n")
  cat("  loss        :", x$loss, "\n")
  cat("  intervals   :", length(x$observations), "\n")
  cat("  convergence :", x$convergence, if (x$convergence == 0L) "(converged)" else "", "\n")
  cat("  objective   :", format(x$objective, digits = 7), "\n")
  cat("  MAE         :", format(unname(metrics["MAE"]), digits = 6), "\n")
  cat("  parameters  :\n")
  print(round(x$parameters, 6))
  invisible(x)
}

#' @export
print.ladseir_comparison <- function(x, ...) {
  table <- data.frame(
    loss = c("LAD", "LSQ"),
    objective = c(x$LAD$objective, x$LSQ$objective),
    convergence = c(x$LAD$convergence, x$LSQ$convergence),
    MAE = c(point_metrics(x$LAD$observations, x$LAD$fitted)["MAE"],
            point_metrics(x$LSQ$observations, x$LSQ$fitted)["MAE"]),
    RMSE = c(point_metrics(x$LAD$observations, x$LAD$fitted)["RMSE"],
             point_metrics(x$LSQ$observations, x$LSQ$fitted)["RMSE"]),
    row.names = NULL
  )
  cat("<ladseir_comparison> Shared multistart calibration\n")
  print(table, row.names = FALSE)
  invisible(x)
}

#' @export
coef.ladseir_fit <- function(object, ...) object$parameters

#' @export
fitted.ladseir_fit <- function(object, ...) object$fitted

#' @export
residuals.ladseir_fit <- function(object, ...) object$residuals

#' @export
predict.ladseir_fit <- function(object,
                                newdata = NULL,
                                interval = FALSE,
                                level = 0.95,
                                draws = 1000L,
                                method = c("negative_binomial", "iid_residual", "wild", "moving_block"),
                                seed = 1L,
                                ...) {
  times <- if (is.null(newdata)) object$interval_end_times else as.numeric(newdata)
  if (!length(times) || any(!is.finite(times)) || any(times <= 0) ||
      is.unsorted(times, strictly = TRUE)) {
    stop("'newdata' must contain finite, positive, strictly increasing interval end times.", call. = FALSE)
  }
  means <- predict_from_fit(object, times)
  if (!isTRUE(interval)) return(means)
  method <- match.arg(method)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("'level' must lie strictly between zero and one.", call. = FALSE)
  }
  if (length(draws) != 1L || !is.numeric(draws) || !is.finite(draws) ||
      draws < 2 || draws != floor(draws)) stop("'draws' must be an integer of at least 2.", call. = FALSE)
  draws <- as.integer(draws)
  if (length(seed) != 1L || !is.finite(seed)) stop("'seed' must be one finite value.", call. = FALSE)
  paths <- conditional_predictive_paths(
    predicted_mean = means,
    fitted_training = object$fitted,
    observed_training = object$observations,
    replications = draws,
    method = method,
    settings = object$settings,
    seed = as.integer(seed)
  )
  alpha <- 1 - level
  data.frame(
    interval_end_time = times,
    mean = means,
    median = apply(paths, 1, safe_quantile, probability = 0.5),
    lower = apply(paths, 1, safe_quantile, probability = alpha / 2),
    upper = apply(paths, 1, safe_quantile, probability = 1 - alpha / 2),
    stringsAsFactors = FALSE
  )
}

#' @export
summary.ladseir_fit <- function(object, ...) {
  result <- list(
    call = object$call,
    driver = object$driver,
    loss = object$loss,
    coefficients = object$parameters,
    fixed_parameters = object$fixed_parameters,
    objective = object$objective,
    convergence = object$convergence,
    message = object$message,
    metrics = point_metrics(object$observations, object$fitted),
    optimization_runs = object$optimization_runs
  )
  class(result) <- "summary.ladseir_fit"
  result
}

#' @export
print.summary.ladseir_fit <- function(x, ...) {
  cat("LAD-SEIR model summary\n")
  cat("Driver:", x$driver, " | Loss:", x$loss, "\n")
  cat("Convergence:", x$convergence, if (nzchar(x$message)) paste0(" (", x$message, ")") else "", "\n\n")
  cat("Parameter estimates:\n")
  print(round(x$coefficients, 6))
  cat("\nCalibration metrics:\n")
  print(round(x$metrics, 6))
  cat("\nObjective:", format(x$objective, digits = 8), "\n")
  invisible(x)
}

#' @export
plot.ladseir_fit <- function(x, type = c("fit", "transmission"), ...) {
  type <- match.arg(type)
  if (type == "fit") {
    graphics::plot(
      x$interval_end_times, x$observations,
      type = "o", pch = 16,
      xlab = "Interval end time", ylab = "Interval incidence",
      main = paste(x$driver, x$loss, "calibration"), ...
    )
    graphics::lines(x$interval_end_times, x$fitted, lwd = 2, lty = 2)
    graphics::legend("topleft", legend = c("Observed", "Fitted"),
                     lty = c(1, 2), pch = c(16, NA), bty = "n")
  } else {
    grid <- seq(0, max(x$interval_end_times), length.out = 300L)
    beta <- transmission_rate(grid, x$parameters, x$driver)
    graphics::plot(grid, beta, type = "l", lwd = 2,
                   xlab = "Time", ylab = expression(beta(t)),
                   main = paste(x$driver, "transmission"), ...)
  }
  invisible(x)
}
