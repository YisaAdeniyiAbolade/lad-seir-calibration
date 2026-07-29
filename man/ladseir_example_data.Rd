\name{ladseir_example_data}
\alias{ladseir_example_data}
\title{Load a Bundled Synthetic RAPIDD Ebola Scenario}
\usage{
ladseir_example_data(scenario = 1L)
}
\arguments{
\item{scenario}{Integer from 1 to 4.}
}
\value{
A data frame with date, released case count, week, and interval end time in
days.
}
\description{
Loads one of the four released weekly synthetic RAPIDD Ebola scenarios used in
the accompanying manuscript.
}
\examples{
data <- ladseir_example_data(1)
head(data)
}
