args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
if (!requireNamespace("jlbind", quietly = TRUE)) {
  stop("Install jlbind with build/r/install-jlbind.R first.")
}
jlbind::update_entrypoints(args[[1L]])
jlbind::build_library(
  packages = args[[1L]], out = args[[2L]],
  cpu_target = "generic", bundle = identical(args[[3L]], "true")
)
