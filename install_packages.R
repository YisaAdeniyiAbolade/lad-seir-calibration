required <- c("deSolve")
missing <- required[!vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing) > 0L) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}
cat("Required R packages are installed.\n")
