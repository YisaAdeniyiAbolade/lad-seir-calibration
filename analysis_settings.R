make_analysis_settings <- function() {
  requested_cores <- suppressWarnings(as.integer(Sys.getenv("ANALYSIS_CORES", "1")))
  if (!is.finite(requested_cores) || requested_cores < 1L) requested_cores <- 1L

  list(
    analysis_id = "LAD_SEIR_phase_rolling_validation_2026_06",
    seed = 20260627L,

    paths = list(
      scenario_data = "data/ebola_scenarios",
      output = "output",
      task_results = "output/task_results",
      checkpoints = "output/checkpoints",
      logs = "output/logs",
      tables = "output/tables",
      figures = "output/figures"
    ),

    parallel = list(cores = requested_cores),

    solver = list(
      method = "lsoda",
      rtol = 1e-9,
      atol = 1e-9
    ),

    model = list(
      simulation_population = 1000000,
      ebola_population = 4499621,
      population = 1000000,
      removed_initial = 0,
      beta_floor = 1e-8,
      beta_ceiling = 5,
      true_initial = c(E0 = 40, I0 = 20),
      true_common = c(beta0 = 0.36, sigma = 1 / 7, gamma = 1 / 6.5),
      true_cosine = c(a = 0.25, omega = 2 * pi / 120),
      true_exponential = c(a = 0.60, b = -0.015),
      true_logistic_decline = c(q = 0.25, k = 0.08, tau = 70),
      bounds = list(
        beta0 = c(1e-4, 3.0),
        sigma = c(1 / 21, 1 / 3),
        gamma = c(1 / 21, 1 / 2),
        cosine_amplitude = c(-0.95, 0.95),
        cosine_period_days = c(21, 365),
        exponential_amplitude = c(-0.95, 2.00),
        exponential_rate = c(-0.05, 0.05),
        logistic_long_run_fraction = c(0.05, 0.95),
        logistic_decline_rate = c(0.005, 0.50),
        logistic_midpoint_days = c(7, 365)
      )
    ),

    optimizer = list(
      starting_values = 12L,
      bootstrap_starting_values = 3L,
      profile_starting_values = 2L,
      maximum_iterations = 3000L,
      factr = 1e7,
      projected_gradient_tolerance = 1e-8
    ),

    simulation = list(
      drivers = c("cosine", "exponential", "logistic_decline"),
      losses = c("LAD", "LSQ"),
      total_intervals = 240L,
      minimum_calibration_intervals = 30L,
      phases = c("early_growth", "near_peak", "early_decline", "late_decline"),
      forecast_horizons = c(1L, 3L, 5L, 10L),
      contamination_mechanisms = c(
        "clean",
        "isolated_spikes",
        "backlog_release",
        "underreport_then_release",
        "serial_ar1"
      ),
      monte_carlo_replications = 1000L,
      predictive_draws = 500L,
      observation_model = list(
        distribution = "negative_binomial",
        size = 30
      ),
      contamination = list(
        local_window = 28L,
        isolated_spike_fraction = 0.10,
        isolated_spike_multiplier = 1.50,
        backlog_length = 4L,
        backlog_reporting_fraction = 0.25,
        underreport_length = 10L,
        underreport_fraction = 0.50,
        release_fraction = 0.90,
        ar1_phi = 0.75,
        ar1_scale_fraction = 0.20
      )
    ),

    ebola = list(
      files = c(
        scenario1 = "ebola_scenario1.csv",
        scenario2 = "ebola_scenario2.csv",
        scenario3 = "ebola_scenario3.csv",
        scenario4 = "ebola_scenario4.csv"
      ),
      drivers = c("cosine", "exponential", "logistic_decline"),
      losses = c("LAD", "LSQ"),
      baselines = c("naive_last", "recent_exponential"),
      expected_reporting_interval_days = 7L,
      fixed_origin = 30L,
      fixed_horizons = 1:5,
      rolling_origins = 15:35,
      rolling_horizons = 1:5,
      recent_exponential_window = 6L,
      primary_uncertainty_method = "negative_binomial",
      rolling_predictive_draws = 1000L,
      bootstrap_methods = c("iid_residual", "wild", "moving_block", "negative_binomial"),
      bootstrap_replications = c(
        iid_residual = 2000L,
        wild = 1000L,
        moving_block = 1000L,
        negative_binomial = 2000L
      ),
      moving_block_length = 4L,
      coverage_levels = c(0.50, 0.80, 0.90, 0.95),
      wis_alphas = c(0.02, 0.05, seq(0.10, 0.90, by = 0.10)),
      minimum_successful_refit_fraction = 0.90,
      fixed_rate_sensitivity = c(sigma = 1 / 11.4, gamma = 1 / 7),
      region = "Liberia",
      source = "RAPIDD Ebola Forecasting Challenge synthetic weekly scenarios",
      date_range = "2014-01-13 to 2014-11-24"
    ),

    identifiability = list(
      finite_difference_relative_step = 1e-4,
      singular_value_tolerance = 1e-8,
      profile_grid_points = 17L,
      profile_relative_span = 0.30,
      profile_parameters = list(
        cosine = c("beta0", "a", "omega"),
        exponential = c("beta0", "a", "b"),
        logistic_decline = c("beta0", "q", "tau")
      )
    ),

    computation = list(
      resume_from_checkpoints = TRUE,
      simulation_batch_size = 50L
    )
  )
}
