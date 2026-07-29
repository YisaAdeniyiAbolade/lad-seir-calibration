#!/usr/bin/env Rscript

root <- normalizePath(getwd())
if (!file.exists(file.path(root, "DESCRIPTION"))) {
  stop("Run this script from the repository root.", call. = FALSE)
}

required_packages <- c("deSolve", "testthat")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_packages)) {
  stop(
    "Missing validation package(s): ", paste(missing_packages, collapse = ", "),
    ". Run 'Rscript install_packages.R --development' first.",
    call. = FALSE
  )
}

r_binary <- file.path(R.home("bin"), "R")
work <- tempfile("ladseir-validation-")
dir.create(work, recursive = TRUE)
lib <- file.path(work, "library")
dir.create(lib)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

run_command <- function(arguments, working_directory = root) {
  old <- setwd(working_directory)
  on.exit(setwd(old), add = TRUE)
  output <- system2(r_binary, arguments, stdout = TRUE, stderr = TRUE)
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  cat(output, sep = "\n")
  if (!identical(as.integer(status), 0L)) {
    stop("Command failed: R ", paste(arguments, collapse = " "), call. = FALSE)
  }
  invisible(output)
}

cat("1. Building source package...\n")
run_command(c("CMD", "build", "--no-build-vignettes", shQuote(root)), work)
tarballs <- list.files(work, pattern = "^ladseir_[0-9.]+[.]tar[.]gz$", full.names = TRUE)
if (!length(tarballs)) stop("Package build did not produce a tarball.", call. = FALSE)
tarball <- tarballs[which.max(file.info(tarballs)$mtime)]

cat("\n2. Running R CMD check...\n")
check_output <- run_command(
  c("CMD", "check", "--no-manual", "--ignore-vignettes", shQuote(tarball)),
  work
)
status_lines <- grep("^Status:", check_output, value = TRUE)
if (!length(status_lines) || any(grepl("ERROR|WARNING", status_lines))) {
  stop("R CMD check did not finish cleanly. Review the output above.", call. = FALSE)
}

cat("\n3. Installing into a clean temporary library...\n")
install.packages(tarball, repos = NULL, type = "source", lib = lib,
                 INSTALL_opts = "--no-multiarch")

cat("\n4. Running synthetic and RAPIDD smoke tests...\n")
old_paths <- .libPaths()
on.exit(.libPaths(old_paths), add = TRUE)
.libPaths(c(lib, old_paths))
source(file.path(root, "scripts", "local_validation.R"), local = new.env(parent = globalenv()))

cat("\nValidation complete.\n")
cat("Checked source package:", basename(tarball), "\n")
