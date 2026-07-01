open_graphics_device <- function(file, width, height) {
  create_directory(dirname(file))
  if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
    grDevices::pdf(file, width = width, height = height, useDingbats = FALSE)
  } else {
    grDevices::png(file, width = round(width * 180), height = round(height * 180), res = 180)
  }
}

plot_scenario_overview <- function(scenarios, settings, extension = "pdf") {
  file <- file.path(settings$paths$figures, paste0("RAPIDD_scenario_overview.", extension))
  open_graphics_device(file, 10, 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(2, 2), mar = c(4.5, 4.7, 3.2, 1.0), cex.axis = 1.05, cex.lab = 1.15)
  for (name in names(scenarios)) {
    data <- scenarios[[name]]
    graphics::plot(data$date, data$cases, type = "o", pch = 16, cex = 0.65, lwd = 1.5,
      xlab = "Date", ylab = "Weekly cases",
      main = tools::toTitleCase(gsub("scenario", "Scenario ", name)))
    fixed_end <- data$date[settings$ebola$fixed_origin]
    graphics::abline(v = fixed_end, lty = 2, lwd = 1.2)
  }
  invisible(file)
}

fixed_curve_files_for_scenario <- function(scenario, settings) {
  tasks <- fixed_bootstrap_tasks(settings)
  rows <- tasks[tasks$scenario == scenario, ]
  stats::setNames(
    file.path(settings$paths$task_results, "bootstrap", sprintf("task_%03d_curves.rds", rows$task_id)),
    paste(rows$driver, rows$loss, sep = "_")
  )
}

plot_fixed_origin_scenario <- function(scenario, settings, extension = "pdf") {
  files <- fixed_curve_files_for_scenario(scenario, settings)
  if (!all(file.exists(files))) return(invisible(NULL))
  results <- lapply(files, readRDS)
  method <- settings$ebola$primary_uncertainty_method
  file <- file.path(settings$paths$figures, paste0(scenario, "_fixed_origin_models.", extension))
  open_graphics_device(file, 12, 10)
  on.exit(grDevices::dev.off(), add = TRUE)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(3, 2), mar = c(4.1, 4.6, 3.0, 1.0), oma = c(2.5, 1.5, 3.5, 1.0),
                cex.axis = 1.0, cex.lab = 1.12, cex.main = 1.12)
  ordered <- c("cosine_LAD", "cosine_LSQ", "exponential_LAD", "exponential_LSQ",
               "logistic_decline_LAD", "logistic_decline_LSQ")
  for (name in ordered) {
    result <- results[[name]]
    quantiles <- result$quantiles[[method]]
    data <- result$data
    x <- as.numeric(data$date)
    y_range <- range(c(data$cases, quantiles$lower, quantiles$upper), finite = TRUE)
    graphics::plot(data$date, quantiles$median, type = "n", xlab = "Date", ylab = "Weekly cases",
                   ylim = y_range, main = gsub("_", " ", tools::toTitleCase(name)))
    graphics::polygon(c(x, rev(x)), c(quantiles$lower, rev(quantiles$upper)),
                      border = NA, col = grDevices::adjustcolor("grey60", alpha.f = 0.40))
    graphics::lines(data$date, quantiles$median, lwd = 2)
    graphics::points(data$date, data$cases, pch = 16, cex = 0.70)
    graphics::abline(v = as.numeric(data$date[settings$ebola$fixed_origin]), lty = 2, lwd = 1.2)
  }
  graphics::mtext(
    paste0(tools::toTitleCase(gsub("scenario", "Scenario ", scenario)),
           ": weeks 1-", settings$ebola$fixed_origin, " calibration; weeks ",
           settings$ebola$fixed_origin + 1L, "-", settings$ebola$fixed_origin + max(settings$ebola$fixed_horizons),
           " scored"),
    outer = TRUE, side = 3, line = 1.4, cex = 1.25, font = 2
  )
  graphics::par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::legend(
    "bottom",
    inset = c(0, 0.005),
    legend = c("Observed", "Predictive median", "95% prediction interval", "Forecast origin"),
    pch = c(16, NA, 15, NA),
    lty = c(NA, 1, NA, 2),
    pt.cex = c(0.8, NA, 1.6, NA),
    col = c("black", "black", grDevices::adjustcolor("grey60", alpha.f = 0.55), "black"),
    horiz = TRUE,
    bty = "n",
    cex = 0.95
  )
  invisible(file)
}

plot_rolling_metric <- function(rolling_summary, scenario, metric, settings, extension = "pdf") {
  subset <- rolling_summary[rolling_summary$scenario == scenario & rolling_summary$metric == metric, ]
  if (nrow(subset) == 0L) return(invisible(NULL))
  models <- unique(subset$model)
  horizons <- sort(unique(subset$horizon))
  file <- file.path(settings$paths$figures, paste0(scenario, "_rolling_", metric, ".", extension))
  open_graphics_device(file, 9, 6.5)
  on.exit(grDevices::dev.off(), add = TRUE)
  values <- subset$mean
  graphics::plot(range(horizons), range(values, finite = TRUE), type = "n",
                 xlab = "Forecast horizon (weeks)", ylab = metric,
                 main = paste(tools::toTitleCase(gsub("scenario", "Scenario ", scenario)),
                              "rolling-origin", metric), xaxt = "n")
  graphics::axis(1, at = horizons)
  line_types <- rep(1:6, length.out = length(models))
  point_types <- rep(1:6, length.out = length(models))
  for (index in seq_along(models)) {
    data <- subset[subset$model == models[index], ]
    data <- data[order(data$horizon), ]
    graphics::lines(data$horizon, data$mean, lty = line_types[index], pch = point_types[index], type = "o", lwd = 1.6)
  }
  graphics::legend("topleft", legend = gsub("_", " ", models), lty = line_types,
                   pch = point_types, cex = 0.78, bty = "n", ncol = 2)
  invisible(file)
}

plot_coverage_by_horizon <- function(rolling_wide, scenario, settings, extension = "pdf") {
  data <- rolling_wide[rolling_wide$scenario == scenario, ]
  if (nrow(data) == 0L) return(invisible(NULL))
  file <- file.path(settings$paths$figures, paste0(scenario, "_coverage_by_horizon.", extension))
  open_graphics_device(file, 10, 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(2, 2), mar = c(4.3, 4.5, 3.0, 1.0), oma = c(3.0, 0.5, 2.0, 0.5))
  models <- unique(data$model)
  horizons <- sort(unique(data$horizon))
  for (level in settings$ebola$coverage_levels) {
    label <- sprintf("%02d", round(100 * level))
    column <- paste0("Coverage", label)
    graphics::plot(range(horizons), c(0, 1), type = "n", xlab = "Horizon (weeks)",
                   ylab = "Empirical coverage", main = paste0(label, "% interval"), xaxt = "n")
    graphics::axis(1, at = horizons)
    graphics::abline(h = level, lty = 2)
    for (index in seq_along(models)) {
      model_data <- data[data$model == models[index], ]
      model_data <- model_data[order(model_data$horizon), ]
      graphics::lines(model_data$horizon, model_data[[column]], type = "o",
                      lty = rep(1:6, length.out = length(models))[index],
                      pch = rep(1:6, length.out = length(models))[index])
    }
  }
  graphics::mtext(gsub("scenario", "Scenario ", scenario), outer = TRUE, side = 3, line = 0.4, cex = 1.2, font = 2)
  graphics::par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
  graphics::plot.new()
  graphics::legend(
    "bottom", legend = gsub("_", " ", models),
    lty = rep(1:6, length.out = length(models)), pch = rep(1:6, length.out = length(models)),
    horiz = TRUE, bty = "n", cex = 0.72, ncol = 4
  )
  invisible(file)
}

plot_pit_histogram <- function(rolling_details, scenario, settings, extension = "pdf") {
  data <- rolling_details[rolling_details$scenario == scenario & is.finite(rolling_details$PIT), ]
  if (nrow(data) == 0L) return(invisible(NULL))
  models <- unique(data$model)
  file <- file.path(settings$paths$figures, paste0(scenario, "_PIT_diagnostics.", extension))
  open_graphics_device(file, 11, 8.5)
  on.exit(grDevices::dev.off(), add = TRUE)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(3, 3), mar = c(3.8, 3.8, 2.7, 0.7))
  for (model in models) {
    values <- data$PIT[data$model == model]
    graphics::hist(values, breaks = seq(0, 1, by = 0.1), xlim = c(0, 1),
                   main = gsub("_", " ", model), xlab = "Randomized PIT", ylab = "Count")
    graphics::abline(h = length(values) / 10, lty = 2)
  }
  invisible(file)
}

plot_profile_curves <- function(profile_data, task, settings, extension = "pdf") {
  if (nrow(profile_data) == 0L) return(invisible(NULL))
  file <- file.path(settings$paths$figures, sprintf("profile_%s_%s_%s.%s",
    task$scenario, task$driver, tolower(task$loss), extension))
  open_graphics_device(file, 10, 4.5)
  on.exit(grDevices::dev.off(), add = TRUE)
  parameters <- unique(profile_data$parameter)
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mfrow = c(1, length(parameters)), mar = c(4.2, 4.4, 3.0, 0.8))
  for (parameter in parameters) {
    data <- profile_data[profile_data$parameter == parameter, ]
    data <- data[order(data$grid_value), ]
    graphics::plot(data$grid_value, data$objective_difference, type = "o", pch = 16,
                   xlab = parameter, ylab = "Profile objective difference", main = parameter)
    graphics::abline(h = 0, lty = 2)
  }
  invisible(file)
}

plot_simulation_winner_maps <- function(winner_data, settings, extension = "pdf") {
  drivers <- settings$simulation$drivers
  metrics <- c("MAE", "WIS")
  phases <- settings$simulation$phases
  mechanisms <- settings$simulation$contamination_mechanisms
  horizons <- settings$simulation$forecast_horizons
  palette <- c("grey25", "grey80", "white")
  labels <- c("LAD", "No clear difference", "LSQ")

  for (driver in drivers) {
    for (metric in metrics) {
      file <- file.path(settings$paths$figures,
                        paste0("simulation_winner_map_", driver, "_", metric, ".", extension))
      open_graphics_device(file, 11, 8.5)
      old <- graphics::par(no.readonly = TRUE)
      graphics::par(mfrow = c(2, 2), mar = c(7.5, 6.5, 3.0, 1.0), oma = c(2.5, 1.0, 3.0, 1.0))
      for (horizon in horizons) {
        subset <- winner_data[
          winner_data$driver == driver & winner_data$metric == metric & winner_data$horizon == horizon,
        ]
        matrix_values <- matrix(2, nrow = length(phases), ncol = length(mechanisms),
                                dimnames = list(phases, mechanisms))
        for (index in seq_len(nrow(subset))) {
          code <- match(subset$winner[index], labels)
          matrix_values[subset$phase[index], subset$contamination_mechanism[index]] <- code
        }
        graphics::image(
          x = seq_along(mechanisms), y = seq_along(phases), z = t(matrix_values),
          col = palette, breaks = c(0.5, 1.5, 2.5, 3.5), axes = FALSE,
          xlab = "", ylab = "", main = paste("Horizon", horizon)
        )
        graphics::axis(1, at = seq_along(mechanisms), labels = gsub("_", " ", mechanisms),
                       las = 2, cex.axis = 0.75)
        graphics::axis(2, at = seq_along(phases), labels = gsub("_", " ", phases),
                       las = 2, cex.axis = 0.85)
        graphics::box()
      }
      graphics::mtext(paste(gsub("_", " ", tools::toTitleCase(driver)), metric,
                            "paired forecast winner map"), outer = TRUE, side = 3, line = 1.0,
                      cex = 1.25, font = 2)
      graphics::par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
      graphics::plot.new()
      graphics::legend("bottom", legend = labels, fill = palette, horiz = TRUE, bty = "n", cex = 0.95)
      graphics::par(old)
      grDevices::dev.off()
    }
  }
  invisible(TRUE)
}
