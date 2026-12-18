# R packages for the scRNAsequest unified image (no conda), R 4.3.3 from Ubuntu 24.04 apt.
# Same package set/pins as install/install.yml + install/install.sh (+ install/CB.sh for CellBender).
#  - CRAN: Posit Package Manager snapshot (prebuilt Ubuntu 24.04 binaries) at the date matching the yml pins
#  - Bioconductor 3.18 (the release for R 4.3), built from source
#  - packages linking to Matrix/TMB C APIs are rebuilt from source against the installed Matrix 1.6-5
# usage: Rscript install_R.R <stage>   stages (one Docker layer each): cran_bioc, extra, rebuild, check
stage <- commandArgs(TRUE)[1]
stopifnot(stage %in% c("cran_bioc", "extra", "rebuild", "check"))
snapshot <- Sys.getenv("CRAN_SNAPSHOT", "2024-04-15")
binRepo <- sprintf("https://packagemanager.posit.co/cran/__linux__/noble/%s", snapshot)
srcRepo <- sprintf("https://packagemanager.posit.co/cran/%s", snapshot)
ncpu <- max(1L, parallel::detectCores())
options(repos = c(CRAN = binRepo), Ncpus = ncpu, timeout = 3600,
        HTTPUserAgent = sprintf("R/%s R (%s)", getRversion(),
          paste(getRversion(), R.version$platform, R.version$arch, R.version$os)))
lib <- .libPaths()[1]
cat("Installing into", lib, "with", ncpu, "cores\n")

# fail on any package that does not install, instead of a warning
installOrDie <- function(expr) withCallingHandlers(expr, warning = function(w)
  if (grepl("non-zero exit status|is not available|cannot be installed|had non-zero|packages? failed", conditionMessage(w))) stop(w))

if (stage == "cran_bioc") {
installOrDie(install.packages(c("BiocManager", "remotes", "devtools")))
BiocManager::install(version = "3.18", ask = FALSE, update = FALSE)

cran <- c("sctransform", "Seurat", "SeuratObject", "ggplot2", "patchwork", "harmony", "rjson",
          "readr", "hdf5r", "foreach", "doParallel", "tidyverse", "TMB", "glmmTMB", "slam", "doMC", "emmeans",
          "Rfast", "future", "future.apply", "uwot", "igraph", "knitr", "kableExtra", "shinyjs", "shiny",
          "shinyBS", "shinydashboard", "DT", "doFuture", "doRNG", "trust", "globals", "ggrastr", "Signac",
          "peakRAM", "revealjs", "R.utils", "data.table", "cowplot", "reshape2",
          "nebula")  # nebula 1.5.3 is on CRAN (in the snapshot): no need for github
bioc <- c("GenomeInfoDbData", "glmGamPoi", "limma", "edgeR", "DESeq2", "apeglm", "biomaRt", "MAST",
          "EnsDb.Hsapiens.v86", "scater", "rhdf5", "scDblFinder", "BSgenome.Hsapiens.UCSC.hg38",
          "JASPAR2020", "TFBSTools", "SingleCellExperiment", "BiocParallel")
installOrDie(BiocManager::install(c(cran, bioc), ask = FALSE, update = FALSE))
}

if (stage == "extra") {
# CRAN pins that differ from the snapshot (both archived on CRAN)
installOrDie(remotes::install_version("bookdown", "0.39", repos = "https://cloud.r-project.org", upgrade = "never"))
installOrDie(remotes::install_version("RcppCNPy", "0.2.11", repos = "https://cloud.r-project.org", upgrade = "never"))

# rliger 2.2.0 + RcppPlanc 2.0.12 from CRAN (newer than the snapshot), with tools/R/install_rliger.R, which the conda
# install uses too. Their other dependencies come from the snapshot / Bioconductor 3.18.
toolsR <- Sys.getenv("TOOLS_R", "/opt/build/tools/R")
installOrDie(BiocManager::install(c("DelayedArray", "HDF5Array", "S4Vectors", "hdf5r", "hdf5r.Extra", "leidenAlg",
                                    "RANN", "uwot", "Rcpp", "RcppArmadillo", "RcppProgress"), ask = FALSE, update = FALSE))
if (system2(file.path(R.home("bin"), "Rscript"), file.path(toolsR, "install_rliger.R")) != 0) stop("rliger install failed")

# GitHub-only packages (checked 2026-11: none of these versions is on CRAN or Bioconductor), installed from the
# source tarballs in tools/R (built from the pinned GitHub commits, see tools/R/README.md), so no GitHub access is needed:
#  - SeuratDisk, kBET, SeuratData, Azimuth: never released on CRAN/Bioconductor
# Azimuth imports SeuratData and presto, so they go first.
# presto 1.1.0: first CRAN release (2026-09), newer than the snapshot; same as the GitHub 1.0.0 plus fixes (see NEWS)
installOrDie(remotes::install_version("presto", "1.1.0", repos = "https://cloud.r-project.org", upgrade = "never",
                                      dependencies = FALSE, type = "source"))
for (p in c("SeuratDisk_0.0.0.9021", "kBET_0.99.6", "SeuratData_0.2.2.9001", "Azimuth_0.5.0"))
  installOrDie(install.packages(file.path(toolsR, paste0(p, ".tar.gz")), repos = NULL, type = "source"))
}

if (stage == "rebuild") {
# The P3M binaries were built against the Matrix/TMB of their own day; packages using the Matrix or TMB C API
# must be built against the Matrix 1.6-5 / TMB installed here (cf. https://github.com/bwlewis/irlba/issues/70).
ip <- installed.packages(lib.loc = lib)
lnk <- ip[, "LinkingTo"]; lnk[is.na(lnk)] <- ""
rebuild <- union("irlba", rownames(ip)[grepl("\\b(Matrix|TMB)\\b", lnk, perl = TRUE)])
rebuild <- setdiff(rebuild, c(rownames(ip)[!is.na(ip[, "Priority"])]))
cat("Rebuilding from source:", rebuild, "\n")
installOrDie(install.packages(rebuild, repos = srcRepo, type = "source"))
}

if (stage == "check") {
# check the versions pinned in install/install.yml (rliger/RcppPlanc: see the extra stage)
pins <- c(sctransform = "0.4.1", Seurat = "5.0.3", SeuratObject = "5.0.1", SeuratDisk = "0.0.0.9021",
          ggplot2 = "3.5.0", patchwork = "1.2.0", harmony = "1.2.0", Matrix = "1.6.5", rliger = "2.2.0",
          rjson = "0.2.21", RcppCNPy = "0.2.11", readr = "2.1.5", devtools = "2.4.5", hdf5r = "1.3.10",
          foreach = "1.5.2", doParallel = "1.0.17", tidyverse = "2.0.0", TMB = "1.9.11", glmmTMB = "1.1.9",
          slam = "0.1.50", doMC = "1.3.8", emmeans = "1.10.1", Rfast = "2.1.0", future = "1.33.2",
          future.apply = "1.11.2", uwot = "0.1.16", igraph = "2.0.3", bookdown = "0.39", knitr = "1.46",
          kableExtra = "1.4.0", shinyjs = "2.1.0", shiny = "1.8.1.1", shinyBS = "0.61.1",
          shinydashboard = "0.7.2", presto = "1.1.0", DT = "0.33", doFuture = "1.0.1", doRNG = "1.8.6",
          trust = "0.1.8", globals = "0.16.3", ggrastr = "1.0.2", Signac = "1.13.0",
          nebula = "1.5.3", Azimuth = "0.5.0", RcppPlanc = "2.0.12")
bad <- Filter(Negate(is.null), lapply(names(pins), function(p) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")
  if (package_version(pins[[p]]) != package_version(if (v == "MISSING") "0" else v)) sprintf("%s: want %s, got %s", p, pins[[p]], v)
}))
if (length(bad)) stop("Version mismatch:\n  ", paste(bad, collapse = "\n  "))
cat("All pinned R package versions match.\n")
cat("Bioconductor:", as.character(BiocManager::version()), "\n")
}
