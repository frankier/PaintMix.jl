# Public API over the generated jlbind entrypoints.
PM_OK <- 0L
PM_ERR_NULL <- 1L
PM_ERR_LENGTH <- 2L
PM_ERR_NONFINITE <- 3L
PM_ERR_WEIGHT <- 4L
PM_ERR_TOTAL <- 5L

.pmx_error <- function(code, message) {
  stop(structure(list(message = message, call = NULL, code = as.integer(code)),
                 class = c("paintmix_error", "error", "condition")))
}

.pmx_result <- function(result) {
  if (result$code != PM_OK) {
    messages <- c("null pointer argument", "invalid buffer length",
                  "non-finite input value", "negative weight", "weights sum to zero")
    .pmx_error(result$code, messages[[result$code]])
  }
  result$value
}

# Catch NA before jlbind's numeric conversion so PaintMix keeps its error code.
.pmx_numeric <- function(x) {
  x <- as.double(x)
  if (anyNA(x)) .pmx_error(PM_ERR_NONFINITE, "non-finite input value")
  x
}

.pmx_flat <- function(x, len) {
  if (is.matrix(x)) {
    if (ncol(x) != 3L) .pmx_error(PM_ERR_LENGTH, "a matrix argument must have 3 columns")
    x <- t(x)
  }
  x <- .pmx_numeric(x)
  if (length(x) != len) .pmx_error(PM_ERR_LENGTH, "invalid buffer length")
  x
}

abi_version <- function() pmx_abi_version()

model_info <- function() {
  info <- pmx_model_info()
  info$model_id_hex <- paste(sprintf("%02x", as.integer(info$model_id)), collapse = "")
  info$forward_table_simplex_projected <- bitwAnd(info$flags, 1L) != 0L
  info$inverse_table_largest_remainder <- bitwAnd(info$flags, 2L) != 0L
  info
}

encode <- function(rgb, precision = c("double", "single")) {
  single <- match.arg(precision) == "single"
  .pmx_result(pmx_encode(.pmx_numeric(rgb), single))
}

decode <- function(latent, precision = c("double", "single")) {
  single <- match.arg(precision) == "single"
  .pmx_result(pmx_decode(.pmx_numeric(latent), single))
}

mix <- function(a, b, t, precision = c("double", "single")) {
  single <- match.arg(precision) == "single"
  t <- .pmx_numeric(t)
  if (length(t) != 1L) .pmx_error(PM_ERR_LENGTH, "t must be a scalar")
  .pmx_result(pmx_bulk_mix(.pmx_flat(a, 3L), .pmx_flat(b, 3L), t, single))
}

bulk_mix <- function(a, b, t, precision = c("double", "single")) {
  single <- match.arg(precision) == "single"
  t <- .pmx_numeric(t)
  n <- length(t)
  result <- pmx_bulk_mix(.pmx_flat(a, 3L * n), .pmx_flat(b, 3L * n), t, single)
  matrix(.pmx_result(result), nrow = n, ncol = 3L, byrow = TRUE)
}

weighted_mix <- function(colors, weights, precision = c("double", "single")) {
  single <- match.arg(precision) == "single"
  weights <- .pmx_numeric(weights)
  .pmx_result(pmx_weighted_mix(.pmx_flat(colors, 3L * length(weights)), weights, single))
}

#' Encoded-sRGB bytes to linear light
#'
#' Host-side helper for image plumbing, evaluated in double precision. It
#' mirrors `PaintMix.linear_from_srgb8` but is not a bit-for-bit port.
#'
#' @param rgb8 Integer or numeric bytes in `[0, 255]`.
#' @return A numeric vector.
#' @export
rgb8_to_linear <- function(rgb8) {
  c <- as.double(rgb8) / 255
  ifelse(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055)^2.4)
}

#' Linear light to encoded-sRGB bytes
#'
#' Clips, applies the transfer function, rounds, and clamps. Host-side helper,
#' as for [rgb8_to_linear()].
#'
#' @param rgb A numeric vector in `[0, 1]`.
#' @return An integer vector.
#' @export
linear_to_rgb8 <- function(rgb) {
  c <- pmin(pmax(as.double(rgb), 0), 1)
  e <- ifelse(c <= 0.0031308, 12.92 * c, 1.055 * c^(1 / 2.4) - 0.055)
  as.integer(pmin(pmax(round(255 * e), 0), 255))
}
