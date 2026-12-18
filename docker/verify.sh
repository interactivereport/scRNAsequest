#!/usr/bin/env bash
# Checks that the key Python/R packages of the image load (run at the end of the docker build)
set -e
python - <<'EOF'
import sys, warnings; warnings.filterwarnings("ignore")
print("python", sys.version.split()[0], sys.prefix)
import numpy, scipy, pandas, anndata, scanpy, matplotlib, h5py, tables, numba, sklearn, umap, scrublet, scanorama
import louvain, leidenalg, igraph, skmisc.loess, pyarrow, PyPDF2, pdf2image, plotly, yaml, seaborn, MulticoreTSNE, natsort
import rpy2.robjects as ro, anndata2ri, torch, pyro, cellbender
for m in [numpy, scipy, pandas, anndata, scanpy, matplotlib, h5py, tables, pyarrow, torch, pyro, cellbender]:
    print(f"  {m.__name__:12s}{m.__version__}")
print("  torch CUDA build", torch.version.cuda, "| GPU available:", torch.cuda.is_available())
print("  rpy2 ->", ro.r("R.version.string")[0])
print("python packages OK")
EOF
cellbender --version
Rscript -e 'pk <- c("Seurat","SeuratObject","SeuratDisk","harmony","rliger","RcppPlanc","glmGamPoi","DESeq2","edgeR","limma","MAST","scDblFinder","scater","Signac","Azimuth","SeuratData","kBET","nebula","peakRAM","revealjs","irlba","presto","glmmTMB","hdf5r","rhdf5","biomaRt","apeglm","emmeans","doMC","RcppCNPy","TFBSTools","JASPAR2020","BSgenome.Hsapiens.UCSC.hg38","EnsDb.Hsapiens.v86")
for(p in pk) suppressMessages(library(p, character.only=TRUE))
cat("R packages OK;", R.version.string, "; Seurat", as.character(packageVersion("Seurat")), "\n")'
