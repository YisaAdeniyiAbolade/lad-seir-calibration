locate_project_root <- function() {
  command <- commandArgs(trailingOnly = FALSE)
  file_argument <- grep("^--file=", command, value = TRUE)
  if (length(file_argument) > 0L) return(dirname(normalizePath(sub("^--file=", "", file_argument[1]))))
  normalizePath(getwd())
}

project_root <- locate_project_root()
setwd(project_root)

source("analysis_settings.R")
for (file in c(
  "R/utilities.R",
  "R/seir_model.R",
  "R/objective_functions.R",
  "R/model_fitting.R",
  "R/performance_metrics.R",
  "R/bootstrap_methods.R",
  "R/baseline_models.R",
  "R/diagnostics.R",
  "R/simulation_study.R",
  "R/ebola_analysis.R",
  "R/figures.R",
  "R/aggregation.R"
)) source(file)

settings <- make_analysis_settings()
validate_analysis_settings(settings)
check_required_packages()
create_output_directories(settings)

stage <- tolower(Sys.getenv("ANALYSIS_STAGE", "all"))
task_id <- suppressWarnings(as.integer(Sys.getenv("ANALYSIS_TASK_ID", "0")))
log_suffix <- if (stage == "aggregate" || stage == "all") stage else sprintf("%s_%03d", stage, task_id)
options(ladseir.log_file = file.path(settings$paths$logs, paste0(log_suffix, ".log")))

save_settings_record(settings)
save_session_information(settings, log_suffix)
log_message("Analysis stage: ", stage, if (task_id > 0L) paste0("; task ID: ", task_id) else "")
log_message("Parallel workers: ", settings$parallel$cores)

tryCatch(
  {
    if (stage == "simulation") {
      run_simulation_task(task_id, settings, project_root)
    } else if (stage == "rolling") {
      run_rolling_task(task_id, settings)
    } else if (stage == "bootstrap") {
      run_fixed_bootstrap_task(task_id, settings)
    } else if (stage == "diagnostics") {
      run_diagnostic_task(task_id, settings)
    } else if (stage == "aggregate") {
      aggregate_all_results(settings)
    } else if (stage == "all") {
      for (id in seq_len(nrow(simulation_conditions(settings)))) run_simulation_task(id, settings, project_root)
      for (id in seq_len(nrow(rolling_tasks(settings)))) run_rolling_task(id, settings)
      for (id in seq_len(nrow(fixed_bootstrap_tasks(settings)))) run_fixed_bootstrap_task(id, settings)
      for (id in seq_len(nrow(diagnostic_tasks(settings)))) run_diagnostic_task(id, settings)
      aggregate_all_results(settings)
    } else {
      stop("Unknown ANALYSIS_STAGE: ", stage, call. = FALSE)
    }
    log_message("Stage completed successfully.")
  },
  error = function(error) {
    log_message("Stage failed: ", conditionMessage(error))
    stop(error)
  }
)
