test_that("settings and bundled data are available", {
  settings <- ladseir_settings(population = 100000, starting_values = 2, maximum_iterations = 100)
  expect_s3_class(settings, "ladseir_settings")
  expect_equal(settings$model$population, 100000)
  expect_equal(settings$optimizer$starting_values, 2L)

  for (scenario in 1:4) {
    data <- ladseir_example_data(scenario)
    expect_equal(nrow(data), 46L)
    expect_true(all(c("date", "cases", "interval_end_time") %in% names(data)))
    expect_true(all(data$cases >= 0))
    expect_equal(diff(data$interval_end_time), rep(7, 45))
  }
})
