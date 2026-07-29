#!/usr/bin/env Rscript

arguments <- commandArgs(trailingOnly = TRUE)
include_development <- "--development" %in% arguments

packages <- "deSolve"
if (include_development) {
  packages <- c(packages, "testthat", "knitr", "rmarkdown")
}

missing <- packages[!vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (!length(missing)) {
  cat("All requested packages are already installed.\n")
  quit(status = 0)
}

cat("Installing:", paste(missing, collapse = ", "), "\n")
install.packages(missing, repos = "https://cloud.r-project.org")

still_missing <- missing[!vapply(missing, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(still_missing)) {
  stop("Installation failed for: ", paste(still_missing, collapse = ", "), call. = FALSE)
}
cat("Dependency installation completed successfully.\n")
