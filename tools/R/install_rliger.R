# Install rliger 2.2.0 + RcppPlanc 2.0.12 from CRAN, without GitHub access. Used by both installs:
#   docker/install_R.R (extra stage) and install/install.sh (conda env).
# usage: Rscript tools/R/install_rliger.R
# rliger >= 2.2.0 imports RcppPlanc (>= 2.0.0) from CRAN, while older rliger needs the GitHub-only RcppPlanc 1.x.
# RcppPlanc 2.0.12 is the last release before 2.0.13 added the HighFive R package (CRAN 2025-07) as a build dependency.
# Expects the Bioconductor/CRAN dependencies that the conda env and the CRAN snapshot both have (DelayedArray,
# HDF5Array, S4Vectors, hdf5r, leidenAlg, RANN, uwot, Rcpp, RcppArmadillo, RcppProgress, dplyr, ...).
repo <- "https://cloud.r-project.org"
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else Sys.getenv("TOOLS_R", "/opt/build/tools/R")
})

installOrDie <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("non-zero exit status|is not available|cannot be installed|had non-zero|packages? failed", conditionMessage(w))) stop(w))
cranVersion <- function(p, v, ...) {
  have <- tryCatch(as.character(packageVersion(p)), error = function(e) "")
  if (have != v) installOrDie(remotes::install_version(p, v, repos = repo, upgrade = "never", dependencies = FALSE,
                                                       type = "source", ...))
}

# dependencies the conda env lacks, at the CRAN snapshot (2024-04-15) versions; already there in the Docker image
deps <- c(checkmate = "2.3.1", float = "0.3-2", MatrixExtra = "0.1.15", scatterplot3d = "0.3-44",
          Polychrome = "1.5.1", easy.utils = "0.0.4", hdf5r.Extra = "0.0.5")
for (p in names(deps)) cranVersion(p, deps[[p]])

# RcppPlanc's CMake downloads HighFive 3.0.0-beta2 (a C++ header library) from GitHub at install time; point it at
# the copy in this folder instead (same archive: SHA256 e09bdf89dceb3314928237a1b102fb760082c3c880c20854394e3ad2478f602d).
hf <- file.path(tempdir(), "highfive")
dir.create(hf)
untar(file.path(here, "HighFive-3.0.0-beta2.tar.gz"), exdir = hf)
Sys.setenv(CMAKE_ARGS = paste0("-DFETCHCONTENT_SOURCE_DIR_HIGHFIVE=", list.files(hf, full.names = TRUE)[1]))
# RcppPlanc's planc sources use std::unique_ptr without #include <memory>; they rely on newer RcppArmadillo headers
# pulling it in, which the 2024 RcppArmadillo doesn't. Force-include it, for this package only (its configure reads
# CXXFLAGS through `R CMD config`, which honors R_MAKEVARS_USER).
mk <- tempfile(fileext = ".mk")
writeLines(sprintf("CXXFLAGS = %s -include memory",
                   system2(file.path(R.home("bin"), "R"), c("CMD", "config", "CXXFLAGS"), stdout = TRUE)), mk)
Sys.setenv(R_MAKEVARS_USER = mk)
# RcppPlanc links hwloc only when pkg-config finds hwloc.pc (otherwise it builds but fails to load: undefined symbol
# hwloc_topology_load); in a conda env that file is in $CONDA_PREFIX/lib/pkgconfig, which pkg-config doesn't search.
pc <- file.path(Sys.getenv("CONDA_PREFIX"), "lib", "pkgconfig")
if (nzchar(Sys.getenv("CONDA_PREFIX")) && file.exists(file.path(pc, "hwloc.pc")))
  Sys.setenv(PKG_CONFIG_PATH = paste(c(pc, Sys.getenv("PKG_CONFIG_PATH")[nzchar(Sys.getenv("PKG_CONFIG_PATH"))]), collapse = ":"))
cranVersion("RcppPlanc", "2.0.12")
Sys.unsetenv(c("R_MAKEVARS_USER", "CMAKE_ARGS")); unlink(c(mk, hf), recursive = TRUE)

cranVersion("rliger", "2.2.0")
for (p in c("RcppPlanc", "rliger")) suppressPackageStartupMessages(library(p, character.only = TRUE))
cat("rliger", as.character(packageVersion("rliger")), "+ RcppPlanc", as.character(packageVersion("RcppPlanc")), "installed\n")
