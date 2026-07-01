`%||%` <- function(x, y) if (is.null(x)) y else x

create_directory <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

create_output_directories <- function(settings) {
  paths <- unlist(settings$paths, use.names = FALSE)
  invisible(lapply(paths, create_directory))
  for (stage in c("simulation", "rolling", "bootstrap", "diagnostics")) {
    create_directory(file.path(settings$paths$task_results, stage))
    create_directory(file.path(settings$paths$checkpoints, stage))
  }
}

check_required_packages <- function() {
  required <- c("deSolve")
  missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (length(missing) > 0L) {
    stop("Missing required R package(s): ", paste(missing, collapse = ", "),
         ". Run Rscript install_packages.R first.", call. = FALSE)
  }
  invisible(TRUE)
}

log_message <- function(...) {
  text <- paste0(...)
  entry <- paste0(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), text)
  message(entry)
  log_file <- getOption("ladseir.log_file", NULL)
  if (!is.null(log_file)) {
    create_directory(dirname(log_file))
    cat(entry, "\n", file = log_file, append = TRUE)
  }
  invisible(entry)
}

write_csv <- function(x, file) {
  create_directory(dirname(file))
  utils::write.csv(x, file = file, row.names = FALSE, na = "")
  invisible(file)
}

read_csv <- function(file) utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)

clip_nonnegative <- function(x) pmax(0, x)
round_nonnegative_counts <- function(x) as.numeric(pmax(0, round(x)))

safe_quantile <- function(x, probability) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  stats::quantile(x, probs = probability, na.rm = TRUE, names = FALSE, type = 8)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  stats::sd(x)
}

settings_signature <- function(settings) {
  x <- settings
  x$parallel <- NULL
  paste(capture.output(dput(x)), collapse = "")
}

save_settings_record <- function(settings) {
  create_directory(settings$paths$logs)
  dput(settings, file = file.path(settings$paths$logs, "analysis_settings.txt"))
  saveRDS(settings, file = file.path(settings$paths$logs, "analysis_settings.rds"))
}

save_session_information <- function(settings, suffix = "") {
  suffix <- if (nzchar(suffix)) paste0("_", suffix) else ""
  file <- file.path(settings$paths$logs, paste0("session_information", suffix, ".txt"))
  utils::capture.output(utils::sessionInfo(), file = file)
  invisible(file)
}

validate_analysis_settings <- function(settings) {
  stopifnot(settings$simulation$monte_carlo_replications >= 500L)
  stopifnot(all(settings$simulation$forecast_horizons > 0L))
  stopifnot(all(settings$ebola$rolling_origins >= 10L))
  stopifnot(max(settings$ebola$rolling_origins) + max(settings$ebola$rolling_horizons) <= 46L)
  stopifnot(settings$ebola$fixed_origin + max(settings$ebola$fixed_horizons) <= 46L)
  stopifnot(settings$optimizer$starting_values >= 2L)
  stopifnot(settings$model$simulation_population > sum(settings$model$true_initial))
  stopifnot(settings$model$ebola_population > 0)
  invisible(TRUE)
}

parameter_columns <- function(named_vector, prefix = "estimate_") {
  standard_names <- c("beta0", "sigma", "gamma", "a", "omega", "b", "q", "k", "tau", "E0", "I0")
  values <- stats::setNames(rep(NA_real_, length(standard_names)), standard_names)
  common <- intersect(names(named_vector), standard_names)
  values[common] <- as.numeric(named_vector[common])
  out <- as.list(values)
  names(out) <- paste0(prefix, names(values))
  out
}

seed_for <- function(base_seed, ...) {
  values <- as.integer(c(...))
  as.integer((base_seed + sum(values * c(1000003L, 10007L, 101L, 17L)[seq_along(values)])) %% .Machine$integer.max)
}

estimate_nb_size <- function(observed, mean_values, fallback = 30) {
  observed <- as.numeric(observed)
  mean_values <- pmax(as.numeric(mean_values), 1e-6)
  residual_variance <- mean((observed - mean_values)^2, na.rm = TRUE)
  mean_mu <- mean(mean_values, na.rm = TRUE)
  mean_mu2 <- mean(mean_values^2, na.rm = TRUE)
  denominator <- residual_variance - mean_mu
  if (!is.finite(denominator) || denominator <= 1e-8) return(fallback)
  size <- mean_mu2 / denominator
  if (!is.finite(size)) return(fallback)
  max(0.1, min(size, 1e6))
}

software_versions_table <- function() {
  data.frame(
    component = c("R", "deSolve", "platform"),
    version = c(
      paste(R.version$major, R.version$minor, sep = "."),
      as.character(utils::packageVersion("deSolve")),
      R.version$platform
    ),
    stringsAsFactors = FALSE
  )
}

bind_rows_safe <- function(x) {
  x <- x[vapply(x, function(z) !is.null(z) && nrow(z) > 0L, logical(1))]
  if (length(x) == 0L) return(data.frame())
  all_names <- unique(unlist(lapply(x, names), use.names = FALSE))
  x <- lapply(x, function(data) {
    missing <- setdiff(all_names, names(data))
    for (name in missing) data[[name]] <- NA
    data[all_names]
  })
  do.call(rbind, x)
}
