\name{ladseir_settings}
\alias{ladseir_settings}
\alias{print.ladseir_settings}
\title{Configure LAD-SEIR Estimation}
\usage{
ladseir_settings(
  population = 1000000,
  removed_initial = 0,
  starting_values = 12L,
  maximum_iterations = 3000L,
  cores = 1L,
  solver_method = "lsoda",
  rtol = 1e-09,
  atol = 1e-09
)
}
\arguments{
\item{population}{Total population size.}
\item{removed_initial}{Initial removed population.}
\item{starting_values}{Number of multistart optimization values.}
\item{maximum_iterations}{Maximum L-BFGS-B iterations per start.}
\item{cores}{Number of local parallel workers used by bootstrap routines.}
\item{solver_method}{ODE solver passed to \code{deSolve::ode()}.}
\item{rtol, atol}{Relative and absolute ODE tolerances.}
}
\value{An object of class \code{ladseir_settings}.}
\description{
Creates the settings object used by fitting, simulation, forecasting, and
diagnostic functions.
}
\examples{
settings <- ladseir_settings(population = 100000, starting_values = 3)
settings
}
