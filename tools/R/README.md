# GitHub-only R packages

These R packages have no CRAN or Bioconductor release at the pinned versions. Each tarball here is a source package, made with `R CMD build` from the pinned GitHub commit. Installing them only needs R and their dependencies: no GitHub access, `remotes` or `devtools`.

| Package | Version | Source commit |
|---|---|---|
| SeuratDisk | 0.0.0.9021 | [mojaveazure/seurat-disk@877d4e1](https://github.com/mojaveazure/seurat-disk/tree/877d4e18ab38c686f5db54f8cd290274ccdbe295) |
| kBET | 0.99.6 | [theislab/kBET@afc5f43](https://github.com/theislab/kBET/tree/afc5f431bcbefd73267acc066a0f2e4eaa10a355) |
| SeuratData | 0.2.2.9001 | [satijalab/seurat-data@4dc08e0](https://github.com/satijalab/seurat-data/tree/4dc08e022f51c324bc7bf785b1b5771d2742701d) |
| Azimuth | 0.5.0 | [satijalab/azimuth@51e8523](https://github.com/satijalab/azimuth/tree/51e852319b8ce79135d568308fa95efd4404291b) (tag v0.5.0) |

They are source packages, not prebuilt binaries, so the same files work with any R build: the Ubuntu R in `docker/Dockerfile` and the conda R in `install/install.sh` alike. SeuratDisk, kBET and SeuratData are pure R, so installing them just copies files into the library. Azimuth compiles a little C++.

## rliger and RcppPlanc
Both installs get rliger 2.2.0 and RcppPlanc 2.0.12 from CRAN through `install_rliger.R`. It also installs the CRAN dependencies the conda env lacks (hdf5r.Extra and the packages it needs), at the versions of the Docker image's CRAN snapshot. Two workarounds are needed for RcppPlanc 2.0.12:
- Its CMake build downloads HighFive 3.0.0-beta2, a C++ header library, from GitHub. `HighFive-3.0.0-beta2.tar.gz` here is that same archive (from `https://github.com/BlueBrain/HighFive/archive/refs/tags/v3.0.0-beta2.tar.gz`, SHA256 `e09bdf89…f602d`, as pinned in RcppPlanc's CMakeLists). The script hands it to CMake with `-DFETCHCONTENT_SOURCE_DIR_HIGHFIVE`, so nothing is downloaded.
- Its C++ sources use `std::unique_ptr` without `#include <memory>`, which only compiles with newer RcppArmadillo. The script adds `-include memory` for this one package.

## Where they're installed
- `docker/install_R.R`, `extra` stage: all five, in the order in the table (Azimuth imports SeuratData, so SeuratData goes first), and `install_rliger.R`.
- `install/install.sh` (conda): kBET, SeuratData and Azimuth, and `install_rliger.R`. SeuratDisk comes from conda there.
- presto isn't here: both installs take 1.1.0, its first CRAN release, from CRAN.
- nebula isn't here: 1.5.3 is in CRAN's archive, with the same R/C++ code as the GitHub tag v.1.5.3, so both installs take it from CRAN.

Each one is installed like this:

```r
install.packages("tools/R/kBET_0.99.6.tar.gz", repos = NULL, type = "source")
```

## Rebuilding
`tools/R/build.sh [repo ...]` (for example `tools/R/build.sh azimuth`; with no argument it rebuilds all of them) clones the commits above, rebuilds the R tarballs in a throwaway Ubuntu 24.04 + R 4.3.3 container (it needs docker) and rewrites `MD5SUMS`. To change a version, edit the commit list in `build.sh`, the table above, and the file names in `docker/install_R.R` and `install/install.sh`. Verify the files with:

```bash
cd tools/R && md5sum -c MD5SUMS
```
