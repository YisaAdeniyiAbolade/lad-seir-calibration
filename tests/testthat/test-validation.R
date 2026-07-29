test_that("public inputs are validated", {
  expect_error(ladseir_settings(population = 0), "Population")
  expect_error(ladseir_settings(starting_values = 0), "positive")
  expect_error(
    fit_lad_seir(c(1, -1), c(7, 14), driver = "cosine", number_of_starts = 1),
    "nonnegative"
  )
  expect_error(
    fit_lad_seir(c(1, 2), c(14, 7), driver = "cosine", number_of_starts = 1),
    "strictly increasing"
  )
  expect_error(
    fit_lad_seir(c(1, 2), c(7, 14), driver = "cosine",
                 fixed_parameters = c(not_a_parameter = 1)),
    "Unknown fixed parameter"
  )
})

test_that("a supplied settings population is retained during simulation", {
  settings <- ladseir_settings(population = 100000)
  parameters <- c(
    beta0 = 0.35, sigma = 1 / 7, gamma = 1 / 6,
    a = 0.10, omega = 2 * pi / 90, E0 = 20, I0 = 10
  )
  from_settings <- simulate_ladseir(parameters, c(7, 14), driver = "cosine", settings = settings)
  explicit <- simulate_ladseir(parameters, c(7, 14), population = 100000, driver = "cosine")
  expect_equal(from_settings$mean_incidence, explicit$mean_incidence, tolerance = 1e-8)
})
