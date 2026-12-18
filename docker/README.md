# Running scRNAsequest with Docker

Each pipeline command runs in its own `docker run`, and the container exits when the command finishes. You don't need a long-running container or `docker exec`.

```bash
docker run --rm scrnasequest_seurat5 scAnalyzer config.yml
```

The commands available in the image are `scAnalyzer`, `scDEG`, `scRef`, `scReport`, `scRMambient`, `scTool` and `sc2celldepot`.

## 1. Build the image

Run this from the repository root, not from `docker/`, because the build needs the whole repository:

```bash
docker build -f docker/Dockerfile -t scrnasequest_seurat5 .
```

The image is built on Ubuntu 24.04 without conda. It has a single environment for the whole pipeline, CellBender included: R 4.3.3 from Ubuntu, with the R packages installed by `docker/install_R.R` (CRAN snapshot `CRAN_SNAPSHOT`, Bioconductor 3.18, and the GitHub-only packages from the source tarballs in `tools/R`), and a Python 3.12 venv in `/opt/venv` built from `docker/requirements.txt`, plus PyTorch (`TORCH_CUDA` wheel index, default `cu121`) and CellBender 0.4.0. The build takes a while, mostly for the R packages. The environment is built before the pipeline code is copied in, so later changes to the pipeline code rebuild quickly. The exact Python package versions are in `/opt/venv/requirements.lock` inside the image.

The previous conda-based image (two conda envs created by `install.sh`) is still available as `docker/Dockerfile_conda`.

If the build can't reach the internet (`Temporary failure resolving 'archive.ubuntu.com'`), add `--network host`.

## 2. Run a command

### With the helper script (recommended)

`docker/scrnasequest-docker` adds the `docker run` options for you. It runs as your user, mounts the current folder at the same path, and mounts your `sys.yml`.

```bash
export PATH=/path/to/scRNAsequest_seurat5/docker:$PATH
export SCRNASEQUEST_SYS=/path/to/sys.yml

cd /path/to/my_project
scrnasequest-docker                           # list the settings and available tools
scrnasequest-docker scAnalyzer                # show usage
scrnasequest-docker scAnalyzer my_project/    # create config templates
scrnasequest-docker scAnalyzer config.yml     # run the pipeline
```

Before running a command, the script prints the settings, the mounted folders and the command, then waits 5 seconds so you can press Ctrl+C to cancel.

| Variable | Meaning |
|---|---|
| `SCRNASEQUEST_SYS` | Your `sys.yml` on this machine. |
| `SCRNASEQUEST_IMAGE` | Image to run. Default: `scrnasequest_seurat5`. |
| `SCRNASEQUEST_MOUNTS` | Extra folders to mount at the same path, separated by `:`. Example: `/share/data:/share/ref`. |
| `SCRNASEQUEST_GPU` | Set to `1` to pass `--gpus all` (CellBender). |
| `SCRNASEQUEST_DOCKER_ARGS` | Any other `docker run` options. Example: `--cpus 8 --memory 64g`. |
| `SCRNASEQUEST_WAIT` | Seconds to wait before starting. Default: `5`. Set to `0` to skip the wait, e.g. in scripts. |

### With plain `docker run`

The helper script runs the equivalent of:

```bash
docker run --rm -it --init \
  --user $(id -u):$(id -g) \
  -v $PWD:$PWD -w $PWD \
  -v /path/to/sys.yml:/config/sys.yml:ro \
  scrnasequest_seurat5 scAnalyzer config.yml
```

## 3. What to know

- **`sys.yml`:** most commands need one. Mount it at `/config/sys.yml`. Inside the image, `src/sys.yml` points there.
- **Paths:** `config.yml`, `sampleMeta.csv` and `sys.yml` use absolute paths, and the container can only see folders you mount. Mount each folder they refer to at the same path, for example with `SCRNASEQUEST_MOUNTS`. Then the same config files work both with Docker and with a local install. This includes data, the reference folder (`refDir`), the cellxgene folder (`celldepotDir`) and the output folder. A symlink inside a mounted folder that points outside it won't resolve unless its target is mounted too.
- **No cluster jobs:** the image has no `qsub` or `sbatch`, so set `parallel: False` in `config.yml`. Jobs run on the machine running Docker. `core:` sets how many cores are used. Use `--cpus` and `--memory` if you need to limit the container.
- **Output ownership:** with `--user $(id -u):$(id -g)`, which the helper script always passes, output files belong to you. Without it they belong to root.
- **GPU:** CellBender needs `--gpus all` (`SCRNASEQUEST_GPU=1`) and the NVIDIA Container Toolkit on the host.
- **Long runs:** the pipeline writes its log next to `config.yml`. To keep a run going after you log out, use `nohup scrnasequest-docker scAnalyzer config.yml &`, or `docker run -d ...` with plain Docker.

## 4. Demo

`demo/config.yml` uses `/demo/...` paths and `parallel: False`, so mount `demo/` at `/demo`. Run this from the repository root:

```bash
docker run --rm -it --init --user $(id -u):$(id -g) \
  -v $PWD/demo:/demo -w /demo \
  -v $PWD/demo/sys.yml:/config/sys.yml:ro \
  scrnasequest_seurat5 scAnalyzer /demo/config.yml
```

Results are written into `demo/`.
