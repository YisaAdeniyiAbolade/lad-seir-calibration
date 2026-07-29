test_that("simulation returns valid interval incidence", {
  parameters <- c(
    beta0 = 0.35, sigma = 1 / 7, gamma = 1 / 6,
    a = 0.10, omega = 2 * pi / 90, E0 = 20, I0 = 10
  )
  result <- simulate_ladseir(
    parameters,
    interval_end_times = seq(7, 56, by = 7),
    population = 100000,
    driver = "cosine",
    size = 30,
    seed = 11
  )
  expect_equal(nrow(result), 8L)
  expect_true(all(is.finite(result$mean_incidence)))
  expect_true(all(result$mean_incidence >= 0))
  expect_true(all(result$observed >= 0))
})
