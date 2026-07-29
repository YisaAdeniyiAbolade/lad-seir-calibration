\name{compare_lad_lsq}
\alias{compare_lad_lsq}
\alias{print.ladseir_comparison}
\title{Compare LAD and LSQ with Identical Starting Values}
\usage{
compare_lad_lsq(
  observed,
  interval_end_times = seq_along(observed),
  population = NULL,
  driver = c("cosine", "exponential", "logistic_decline"),
  settings = NULL,
  number_of_starts = NULL,
  starting_values = NULL,
  fixed_parameters = numeric(0),
  seed = NULL,
  beta_check_times = NULL
)
\method{print}{ladseir_comparison}(x, ...)
}
\arguments{
\item{observed}{Nonnegative incidence in successive reporting intervals.}
\item{interval_end_times}{Strictly increasing interval end times in days.}
\item{population}{Optional total population.}
\item{driver}{Transmission family.}
\item{settings}{Optional object from \code{ladseir_settings()}.}
\item{number_of_starts}{Optional override for the multistart count.}
\item{starting_values}{A named parameter vector or list of vectors.}
\item{fixed_parameters}{Named parameters held fixed during optimization.}
\item{seed}{Optional random seed for start generation.}
\item{beta_check_times}{Optional time grid used to validate transmission bounds.}
\item{x}{A \code{ladseir_comparison} object.}
\item{...}{Additional arguments, currently unused.}
}
\value{
A \code{ladseir_comparison} list containing \code{LAD}, \code{LSQ}, and the
shared starting values.
}
\description{
Fits LAD and LSQ using exactly the same feasible multistart values so that the
comparison does not depend on different random optimizer starts.
}
\examples{
\dontrun{
data <- ladseir_example_data(1)[1:20, ]
comparison <- compare_lad_lsq(
  data$cases, data$interval_end_time,
  population = 4499621,
  driver = "logistic_decline",
  number_of_starts = 3,
  seed = 1
)
comparison
}
}
