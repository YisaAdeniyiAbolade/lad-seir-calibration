#!/usr/bin/env Rscript

cat("Running ladseir local smoke tests...\n")
library(ladseir)

settings <- ladseir_settings(
  population = 100000,
  starting_values = 2,
  maximum_iterations = 350,
  rtol = 1e-7,
  atol = 1e-7
)

# Dataset 1: controlled synthetic cosine trajectory with one isolated anomaly.
true_cosine <- c(
  beta0 = 0.34, sigma = 1 / 7, gamma = 1 / 6.5,
  a = 0.20, omega = 2 * pi / 100, E0 = 35, I0 = 18
)
times <- seq(7, 84, by = 7)
sim <- simulate_ladseir(true_cosine, times, population = 100000,
                        driver = "cosine", size = 35, seed = 101)
sim$observed[7] <- sim$observed[7] + 3 * max(sim$observed)
fixed <- true_cosine[setdiff(names(true_cosine), c("beta0", "a"))]
comparison <- compare_lad_lsq(
  sim$observed, times,
  driver = "cosine",
  settings = settings,
  starting_values = true_cosine,
  fixed_parameters = fixed,
  seed = 101
)
stopifnot(inherits(comparison$LAD, "ladseir_fit"), inherits(comparison$LSQ, "ladseir_fit"))
print(comparison)
print(forecast_lad_seir(comparison$LAD, horizon = 3, draws = 100, seed = 101))

# Dataset 2: first 16 observations of RAPIDD scenario 1.
rapidd1 <- ladseir_example_data(1)[1:16, ]
rapidd_settings <- ladseir_settings(
  population = 4499621,
  starting_values = 2,
  maximum_iterations = 400,
  rtol = 1e-7,
  atol = 1e-7
)
fit1 <- fit_lad_seir(
  rapidd1$cases, rapidd1$interval_end_time,
  driver = "logistic_decline", loss = "LAD",
  settings = rapidd_settings, seed = 20260627
)
stopifnot(inherits(fit1, "ladseir_fit"), all(is.finite(fitted(fit1))))
print(fit1)

# Dataset 3: first 16 observations of RAPIDD scenario 3.
rapidd3 <- ladseir_example_data(3)[1:16, ]
fit3 <- fit_lad_seir(
  rapidd3$cases, rapidd3$interval_end_time,
  driver = "exponential", loss = "LSQ",
  settings = rapidd_settings, seed = 20260628
)
stopifnot(inherits(fit3, "ladseir_fit"), all(is.finite(fitted(fit3))))
print(fit3)

cat("All ladseir local smoke tests completed successfully.\n")
