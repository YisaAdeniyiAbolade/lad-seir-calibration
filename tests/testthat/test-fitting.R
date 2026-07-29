test_that("a one-parameter synthetic fit works", {
  true <- c(
    beta0 = 0.35, sigma = 1 / 7, gamma = 1 / 6,
    a = 0.10, omega = 2 * pi / 90, E0 = 20, I0 = 10
  )
  times <- seq(7, 56, by = 7)
  settings <- ladseir_settings(
    population = 100000,
    starting_values = 1,
    maximum_iterations = 250,
    rtol = 1e-7,
    atol = 1e-7
  )
  simulated <- simulate_ladseir(true, times, population = 100000, driver = "cosine")
  fixed <- true[setdiff(names(true), "beta0")]

  fit <- fit_lad_seir(
    simulated$mean_incidence,
    times,
    driver = "cosine",
    loss = "LSQ",
    settings = settings,
    starting_values = true,
    fixed_parameters = fixed
  )

  expect_s3_class(fit, "ladseir_fit")
  expect_true(is.finite(fit$objective))
  expect_equal(length(fitted(fit)), length(times))
  expect_equal(
    unname(coef(fit)["beta0"]),
    unname(true["beta0"]),
    tolerance = 0.03
  )

  future <- forecast_lad_seir(fit, horizon = 2, interval = FALSE)
  expect_equal(nrow(future), 2L)
  expect_true(all(future$mean >= 0))
})
