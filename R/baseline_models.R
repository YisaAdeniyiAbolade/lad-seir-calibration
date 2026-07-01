fit_naive_last <- function(observations) {
  observations <- as.numeric(observations)
  fitted <- c(observations[1], head(observations, -1))
  structure(list(
    model = "naive_last",
    observations = observations,
    fitted = fitted,
    residuals = observations - fitted,
    last_value = tail(observations, 1)
  ), class = "baseline_fit")
}

fit_recent_exponential <- function(observations, window = 6L) {
  observations <- as.numeric(observations)
  n <- length(observations)
  window <- min(as.integer(window), n)
  indices <- (n - window + 1L):n
  y <- log(observations[indices] + 0.5)
  x <- seq_along(indices)
  regression <- stats::lm(y ~ x)
  coefficients <- stats::coef(regression)
  slope <- max(-0.75, min(0.75, unname(coefficients["x"])))
  intercept <- unname(coefficients["(Intercept)"])
  fitted_recent <- pmax(0, exp(intercept + slope * x) - 0.5)
  fitted_all <- rep(NA_real_, n)
  fitted_all[indices] <- fitted_recent
  residuals <- observations[indices] - fitted_recent
  structure(list(
    model = "recent_exponential",
    observations = observations,
    fitted = fitted_all,
    residuals = residuals,
    intercept = intercept,
    slope = slope,
    window = window
  ), class = "baseline_fit")
}

predict_baseline <- function(fit, horizons) {
  horizons <- as.integer(horizons)
  if (fit$model == "naive_last") return(rep(fit$last_value, length(horizons)))
  future_x <- fit$window + horizons
  pmax(0, exp(fit$intercept + fit$slope * future_x) - 0.5)
}

baseline_predictive_paths <- function(fit, horizons, replications, settings, seed) {
  mean_values <- predict_baseline(fit, horizons)
  residuals <- fit$residuals[is.finite(fit$residuals)]
  if (length(residuals) < 2L) residuals <- c(-1, 0, 1)
  fitted_reference <- if (fit$model == "naive_last") {
    pmax(0, fit$observations - fit$residuals)
  } else {
    fit$fitted[is.finite(fit$fitted)]
  }
  observed_reference <- if (fit$model == "naive_last") fit$observations else tail(fit$observations, fit$window)
  conditional_predictive_paths(
    predicted_mean = mean_values,
    fitted_training = fitted_reference,
    observed_training = observed_reference,
    replications = replications,
    method = settings$ebola$primary_uncertainty_method,
    settings = settings,
    seed = seed
  )
}
