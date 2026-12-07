.onLoad <- function(libname, pkgname) {
  # Register the parsnip engine if parsnip is already loaded, and otherwise
  # when it is loaded later (parsnip is only suggested; from flexCountReg's
  # .onLoad(), MIT)
  if (isNamespaceLoaded("parsnip")) {
    try(.fsur_register_parsnip(), silent = TRUE)
  } else {
    setHook(packageEvent("parsnip", "onLoad"), function(...) {
      try(.fsur_register_parsnip(), silent = TRUE)
    })
  }
  invisible()
}
