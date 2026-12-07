# Pin both the R bridge and its bundled JLBind Julia package together.
rev <- "ee34f06c6b2bc2cd54eb540afebd9562b9674532"
args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args)) args[[1L]] else .libPaths()[[1L]]
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
archive <- tempfile(fileext = ".tar.gz")
tryCatch({
  download.file(
    paste0("https://codeload.github.com/BjarkeHautop/jlbind/tar.gz/", rev),
    archive, mode = "wb"
  )
  install.packages(archive, lib = lib, repos = NULL, type = "source")
}, finally = unlink(archive))
