\name{ladseir_fit_methods}
\alias{coef.ladseir_fit}
\alias{fitted.ladseir_fit}
\alias{residuals.ladseir_fit}
\alias{predict.ladseir_fit}
\alias{summary.ladseir_fit}
\alias{print.ladseir_fit}
\alias{print.summary.ladseir_fit}
\alias{plot.ladseir_fit}
\title{Methods for LAD-SEIR Fits}
\usage{
\method{coef}{ladseir_fit}(object, ...)
\method{fitted}{ladseir_fit}(object, ...)
\method{residuals}{ladseir_fit}(object, ...)
\method{predict}{ladseir_fit}(
  object,
  newdata = NULL,
  interval = FALSE,
  level = 0.95,
  draws = 1000L,
  method = c("negative_binomial", "iid_residual", "wild", "moving_block"),
  seed = 1L,
  ...
)
\method{summary}{ladseir_fit}(object, ...)
\method{print}{ladseir_fit}(x, ...)
\method{print}{summary.ladseir_fit}(x, ...)
\method{plot}{ladseir_fit}(x, type = c("fit", "transmission"), ...)
}
\arguments{
\item{object, x}{A fitted LAD-SEIR object or its summary.}
\item{newdata}{A complete vector of interval end times beginning with the first
reporting interval. Use \code{forecast_lad_seir()} for future-only forecasts.}
\item{interval}{Return predictive intervals when \code{TRUE}.}
\item{level}{Central predictive interval level.}
\item{draws}{Number of predictive draws.}
\item{method}{Predictive uncertainty method.}
\item{seed}{Random seed.}
\item{type}{Plot fitted incidence or the transmission function.}
\item{...}{Additional arguments passed to methods or plotting functions.}
}
\value{
The coefficient, fitted-value, residual, prediction, summary, or plotting
result appropriate to the selected method.
}
\description{
Standard extraction, prediction, summary, printing, and plotting methods for
objects returned by \code{fit_lad_seir()}.
}
