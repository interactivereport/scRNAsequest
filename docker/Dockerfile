# scRNAsequest image without conda: one environment (Ubuntu R 4.3.3 + Python 3.12 venv) replaces the two conda envs
# of docker/Dockerfile_conda (scRNAsequest + scRNAsequest_CB for CellBender).
# Each pipeline command runs with `docker run` and the container exits when it's done.
# Build from the repository root:
#   docker build -f docker/Dockerfile -t scrnasequest_seurat5 .
FROM ubuntu:24.04

ARG DEBIAN_FRONTEND=noninteractive
# PyTorch wheel index for CellBender (cu121 wheels also run on CPU-only hosts)
ARG TORCH_CUDA=cu121
# Posit Package Manager CRAN snapshot date, matching the R package pins (see install_R.R)
ARG CRAN_SNAPSHOT=2024-04-15

ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    TZ=Etc/UTC \
    OPENBLAS_NUM_THREADS=1 \
    MKL_NUM_THREADS=1 \
    PYTHONNOUSERSITE=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    VIRTUAL_ENV=/opt/venv \
    PATH=/opt/venv/bin:$PATH \
    RETICULATE_PYTHON=/opt/venv/bin/python

# R 4.3.3 is the Ubuntu 24.04 (noble) version; hold it so a later apt-get can't upgrade R under the installed packages
RUN apt-get update && apt-get install -y --no-install-recommends \
      r-base-core=4.3.3-* r-base-dev=4.3.3-* r-recommended=4.3.3-* \
      python3.12 python3.12-venv python3.12-dev \
      build-essential gfortran cmake git curl ca-certificates pkg-config patch binutils \
      libopenblas-dev liblapack-dev libhwloc-dev \
      libcurl4-openssl-dev libssl-dev libxml2-dev libgit2-dev libssh2-1-dev \
      libhdf5-dev libglpk-dev libgsl-dev libgmp-dev libmpfr-dev libfftw3-dev libudunits2-dev \
      libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
      libpng-dev libjpeg-dev libtiff-dev libwebp-dev libcairo2-dev libxt-dev libmagick++-dev \
      zlib1g-dev libbz2-dev liblzma-dev libzstd-dev libdeflate-dev libpcre2-dev libicu-dev libreadline-dev \
      pandoc poppler-utils procps less \
    && apt-mark hold r-base-core r-base-dev r-recommended \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/scRNAsequest

# ---- R packages (longest step; kept before Python so Python changes don't rebuild it) ----
# one layer per stage, so a failure in a later stage doesn't redo the long CRAN/Bioconductor install
COPY docker/install_R.R /opt/build/install_R.R
RUN CRAN_SNAPSHOT=$CRAN_SNAPSHOT Rscript /opt/build/install_R.R cran_bioc && rm -rf /tmp/Rtmp* /tmp/downloaded_packages
# GitHub-only R packages, as source tarballs built from their pinned commits (no GitHub access during the build)
COPY tools/R /opt/build/tools/R
RUN CRAN_SNAPSHOT=$CRAN_SNAPSHOT Rscript /opt/build/install_R.R extra && rm -rf /tmp/Rtmp* /tmp/downloaded_packages
RUN CRAN_SNAPSHOT=$CRAN_SNAPSHOT Rscript /opt/build/install_R.R rebuild && rm -rf /tmp/Rtmp* /tmp/downloaded_packages
RUN Rscript /opt/build/install_R.R check

# ---- Python 3.12 virtual environment (pipeline + CellBender in one env) ----
# requirements.txt pins the packages the pipeline uses; constraints.txt (PIP_CONSTRAINT, applies to every pip install below)
# pins all their dependencies, so a rebuild installs the same versions instead of the newest releases
COPY docker/requirements.txt docker/constraints.txt docker/install_multicoretsne.sh /tmp/build/
RUN python3.12 -m venv $VIRTUAL_ENV \
    && pip install --upgrade pip wheel \
    && export PIP_CONSTRAINT=/tmp/build/constraints.txt \
    && pip install "setuptools==69.5.1" "cython<3.1" \
    && pip install -r /tmp/build/requirements.txt \
    && bash /tmp/build/install_multicoretsne.sh \
    && pip install torch==2.5.1 \
         --index-url https://download.pytorch.org/whl/$TORCH_CUDA --extra-index-url https://pypi.org/simple \
    && pip install pyro-ppl==1.9.1 cellbender==0.4.0 \
    && pip check \
    && pip freeze > $VIRTUAL_ENV/requirements.lock \
    && rm -rf /tmp/build /root/.cache

COPY docker/verify.sh /opt/verify.sh
RUN chmod +x /opt/verify.sh && /opt/verify.sh

# ---- Pipeline source (src/.env and src/sys.yml are excluded by .dockerignore) ----
# Copied last, so editing pipeline code doesn't rebuild the R/Python environment.
COPY . .
# src/.env: what the pipeline sources before each step (no conda: condaEnv/condaEnvCB set the venv/R variables)
# sys.yml is supplied at run time: mount it at /config/sys.yml
# /bin/sh -> bash: the pipeline runs shell commands through Python subprocess (shell=True uses /bin/sh) with bash syntax
# (`&>`, `|& tee`); Ubuntu's default /bin/sh is dash, where `cmd &> log` runs cmd in the background and `|&` is a syntax error
RUN ln -sf bash /usr/bin/sh \
    && install -m 644 docker/scrnasequest.env src/.env \
    && ln -sfn /config/sys.yml src/sys.yml \
    && install -m 755 docker/docker-entrypoint.sh /usr/local/bin/docker-entrypoint.sh \
    && chmod -R a+rX /opt/scRNAsequest

ENV PATH=$PATH:/opt/scRNAsequest

ENTRYPOINT ["docker-entrypoint.sh"]
CMD ["scAnalyzer"]
