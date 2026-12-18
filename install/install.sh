#!/usr/bin/env bash

set -e
#Setting environment variables: https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html#setting-environment-variables
eval $condaEnv
mamba env update -f $(dirname $0)/install_variables.yml
conda deactivate
eval $condaEnv
echo -e "\t*** install packages ***"
if [[ "$useLock" == 1 ]]; then
  echo -e "\t\tconda packages already installed from install.lock"
else
  mamba env update -f $(dirname $0)/install.yml
fi

#export CBLAS_H_DIR=/edgehpc/apps/gb/anaconda3/4.9.2/include
#export PKG_CONFIG_PATH=/mnt/depts/dept04/compbio/edge_condaEnv/scRNAsequest_seurat5/lib/pkgconfig
# A failed R install only prints a warning, so each line ends with library(): if the package can't be loaded,
# R exits with an error and `set -e` stops the installation instead of finishing with the package missing.
R -q -e 'if(!require(peakRAM)) install.packages("peakRAM",repos="https://cran.rstudio.com/"); library(peakRAM)'
R -q -e 'if(!require(revealjs)) install.packages("revealjs",repos="https://cran.rstudio.com/"); library(revealjs)'
# GitHub-only packages: source tarballs in tools/R, built from the pinned GitHub commits (see tools/R/README.md)
export TOOLS_R="$(cd "$(dirname "$0")/../tools/R" && pwd)"
R -q -e 'if(!require(kBET)) install.packages(file.path(Sys.getenv("TOOLS_R"),"kBET_0.99.6.tar.gz"),repos=NULL,type="source"); library(kBET)'
# nebula 1.5.3 is on CRAN (archived): same version as the former GitHub tag v.1.5.3
R -q -e 'if(!require(nebula)) remotes::install_version("nebula","1.5.3",repos="https://cran.rstudio.com/",upgrade="never",dependencies=F); library(nebula)'
R -q -e 'if(!require(SeuratData)) install.packages(file.path(Sys.getenv("TOOLS_R"),"SeuratData_0.2.2.9001.tar.gz"),repos=NULL,type="source"); library(SeuratData)'
# presto 1.1.0 from CRAN (first CRAN release), same as the Docker image; replaces conda's r-presto 1.0.0. Azimuth imports it.
R -q -e 'if(tryCatch(as.character(packageVersion("presto")),error=function(e) "") != "1.1.0") remotes::install_version("presto","1.1.0",repos="https://cran.rstudio.com/",upgrade="never",dependencies=F,type="source"); stopifnot(packageVersion("presto") == "1.1.0")'
R -q -e 'if(!require(Azimuth)) install.packages(file.path(Sys.getenv("TOOLS_R"),"Azimuth_0.5.0.tar.gz"),repos=NULL,type="source"); library(Azimuth)'
# rliger 2.2.0 + RcppPlanc 2.0.12 from CRAN, same as the Docker image (replaces conda's r-liger 2.0.1 + RcppPlanc 1.0.0)
Rscript "$TOOLS_R/install_rliger.R"
# for all UMAP: https://github.com/bwlewis/irlba/issues/70
# irlba is already installed (conda binary) and is reinstalled from source, so library() can't detect a failure; treat the failed-install warning as an error instead.
R -q -e 'withCallingHandlers(install.packages("irlba", type = "source",repos="https://cran.rstudio.com/"), warning=function(w) if(grepl("non-zero exit status",conditionMessage(w))) stop(w)); library(irlba)'
