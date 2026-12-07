.onLoad <- function(libname, pkgname) {
  jlbind::bind_client(pkgname)
}
