\name{paintmix}
\alias{paintmix}
\alias{abi_version}
\alias{model_info}
\alias{encode}
\alias{decode}
\alias{mix}
\alias{bulk_mix}
\alias{weighted_mix}
\alias{rgb8_to_linear}
\alias{linear_to_rgb8}
\alias{PM_OK}
\alias{PM_ERR_NULL}
\alias{PM_ERR_LENGTH}
\alias{PM_ERR_NONFINITE}
\alias{PM_ERR_WEIGHT}
\alias{PM_ERR_TOTAL}
\title{Practical pigment mixing with compiled Julia kernels}
\description{Evaluate precomputed pigment lookup tables in linear-light sRGB.
The model is embedded in the library compiled with jlbind.}
\usage{
abi_version()
model_info()
encode(rgb, precision = c("double", "single"))
decode(latent, precision = c("double", "single"))
mix(a, b, t, precision = c("double", "single"))
bulk_mix(a, b, t, precision = c("double", "single"))
weighted_mix(colors, weights, precision = c("double", "single"))
rgb8_to_linear(rgb8)
linear_to_rgb8(rgb)
}
\arguments{
\item{rgb, a, b}{Linear-light RGB triples. For \code{bulk_mix}, use matrices
with one color per row and three columns, or flat channel-fastest vectors.}
\item{latent}{Seven numbers: four pigment concentrations and three signed RGB residuals.}
\item{t}{Share of the second color; one number for \code{mix}, one per row for
\code{bulk_mix}. Finite values outside zero to one clamp to the nearest endpoint.}
\item{colors}{A three-column matrix or flat channel-fastest vector.}
\item{weights}{Finite nonnegative weights with a positive finite sum.}
\item{precision}{Arithmetic precision. Single precision computes in Float32
and returns the result as ordinary R doubles.}
\item{rgb8}{Encoded sRGB bytes from zero to 255.}
}
\value{Mixing and decoding return three doubles; encoding returns seven.
Bulk mixing returns a matrix with three columns, including for zero rows.
Model information is a named list including a 16-byte raw identifier and its
hexadecimal representation. The ABI version is an integer.
The sRGB adapters return doubles or integer bytes, respectively.}
\details{Results are unclipped except in \code{linear_to_rgb8}. Inputs are
never modified. Invalid numerical inputs raise a \code{paintmix_error} condition
whose \code{code} field matches the corresponding \code{PM_ERR_*} constant.
The C ABI's pointer checks do not apply to the R API, which owns its output buffers.
Load the compiled library using jlbind's \env{JLBIND_LIBRARY} setting or
\code{jlbind::install_library()}.}
