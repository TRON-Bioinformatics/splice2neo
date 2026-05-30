source("renv/activate.R")

# Do this by default, but respect the env variable if set.
if (!as.logical(Sys.getenv("PKG_SYSREQS", unset = "false"))) {
  # pak won't manage system dependencies. This is the default since when using
  # this repo, Pixi should be used to manage everything outside of R.
  options(pkg.sysreqs = FALSE)
}
