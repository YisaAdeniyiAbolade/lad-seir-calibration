\name{simulate_ladseir}
\alias{simulate_ladseir}
\title{Simulate Reporting-Interval Incidence}
\usage{
simulate_ladseir(
  parameters,
  interval_end_times,
  population = NULL,
  driver = c("cosine", "exponential", "logistic_decline"),
  size = NULL,
  seed = NULL,
  settings = NULL
)
}
\arguments{
\item{parameters}{Named model parameter vector.}
\item{interval_end_times}{Strictly increasing interval end times in days.}
\item{population}{Optional total population. Defaults to 1,000,000 when no settings object is supplied; otherwise the population stored in settings is retained.}
\item{driver}{Transmission family.}
\item{size}{Optional negative-binomial size parameter.}
\item{seed}{Optional simulation seed.}
\item{settings}{Optional settings object.}
}
\value{
A data frame containing interval end time, mean incidence, and, when
\code{size} is supplied, simulated observed incidence.
}
\description{
Solves the SEIR system and converts the cumulative progression state into
incidence accumulated over each reporting interval.
}
\examples{
parameters <- c(
  beta0 = 0.36, sigma = 1 / 7, gamma = 1 / 6.5,
  q = 0.25, k = 0.08, tau = 70, E0 = 40, I0 = 20
)
simulate_ladseir(
  parameters,
  interval_end_times = seq(7, 35, by = 7),
  driver = "logistic_decline"
)
}
