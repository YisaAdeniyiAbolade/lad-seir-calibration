\name{forecast_lad_seir}
\alias{forecast_lad_seir}
\title{Forecast Future Reporting Intervals}
\usage{
forecast_lad_seir(
  object,
  horizon = 5L,
  interval_length = NULL,
  interval = TRUE,
  level = 0.95,
  draws = 1000L,
  method = c("negative_binomial", "iid_residual", "wild", "moving_block"),
  seed = 1L
)
}
\arguments{
\item{object}{A \code{ladseir_fit} object.}
\item{horizon}{Number of future reporting intervals.}
\item{interval_length}{Reporting-interval length, inferred for regular grids.}
\item{interval}{Return predictive intervals when \code{TRUE}.}
\item{level}{Central predictive interval level.}
\item{draws}{Number of predictive draws.}
\item{method}{Predictive uncertainty method.}
\item{seed}{Random seed for predictive draws.}
}
\value{A data frame of future mean forecasts and optional predictive limits.}
\description{
Extends the fitted reporting grid and returns future interval incidence.
Predictive intervals use the fitted residuals and the selected uncertainty
method.
}
\examples{
\dontrun{
data <- ladseir_example_data(1)[1:20, ]
fit <- fit_lad_seir(data$cases, data$interval_end_time,
                    population = 4499621,
                    driver = "logistic_decline",
                    number_of_starts = 3)
forecast_lad_seir(fit, horizon = 3, draws = 200)
}
}
