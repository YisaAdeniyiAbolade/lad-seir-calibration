\name{fit_lad_seir}
\alias{fit_lad_seir}
\title{Fit a Time-Varying SEIR Model by LAD or LSQ}
\usage{
fit_lad_seir(
  observed,
  interval_end_times = seq_along(observed),
  population = NULL,
  driver = c("cosine", "exponential", "logistic_decline"),
  loss = c("LAD", "LSQ"),
  settings = NULL,
  number_of_starts = NULL,
  starting_values = NULL,
  fixed_parameters = numeric(0),
  seed = NULL,
  beta_check_times = NULL
)
}
\arguments{
\item{observed}{Nonnegative incidence in successive reporting intervals.}
\item{interval_end_times}{Strictly increasing interval end times in days.}
\item{population}{Optional total population.}
\item{driver}{Transmission family.}
\item{loss}{Calibration criterion: \code{"LAD"} or \code{"LSQ"}.}
\item{settings}{Optional object from \code{ladseir_settings()}.}
\item{number_of_starts}{Optional override for the multistart count.}
\item{starting_values}{A named parameter vector or list of vectors.}
\item{fixed_parameters}{Named parameters held fixed during optimization.}
\item{seed}{Optional random seed for start generation.}
\item{beta_check_times}{Optional time grid used to validate transmission bounds.}
}
\value{An object of class \code{ladseir_fit}.}
\description{
Fits reporting-interval incidence using constrained multistart L-BFGS-B
optimization. The fitted target is interval incidence rather than cumulative
incidence.
}
\examples{
\dontrun{
data <- ladseir_example_data(1)[1:20, ]
fit <- fit_lad_seir(
  data$cases,
  data$interval_end_time,
  population = 4499621,
  driver = "logistic_decline",
  loss = "LAD",
  number_of_starts = 3,
  seed = 1
)
fit
}
}
