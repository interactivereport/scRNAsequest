#!/usr/bin/env bash
# Rebuild the R source tarballs in this folder from their pinned GitHub commits (the only step that needs GitHub).
# Runs `R CMD build` in a throwaway Ubuntu 24.04 container (R 4.3.3, as in docker/Dockerfile), then refreshes MD5SUMS.
# usage: tools/R/build.sh [repo ...]   (needs docker; repo = GitHub repo name, e.g. `azimuth`; default: all)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
docker run --rm -i -e ONLY="$*" -v "$here":/out ubuntu:24.04 bash -s <<'EOF'
set -e
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq && apt-get install -y -qq --no-install-recommends r-base-core=4.3.3-* git ca-certificates >/dev/null
cd /tmp
while read -r repo ref; do
  d=$(basename "$repo")
  [[ -z "$ONLY" || " $ONLY " == *" $d "* ]] || continue
  git clone -q "https://github.com/$repo" "$d" && git -C "$d" checkout -q "$ref"
  echo "== $repo@$ref ($(git -C "$d" rev-parse HEAD))"
  R CMD build --no-build-vignettes --no-manual --no-resave-data "$d"
done <<'L'
mojaveazure/seurat-disk 877d4e18ab38c686f5db54f8cd290274ccdbe295
theislab/kBET afc5f431bcbefd73267acc066a0f2e4eaa10a355
satijalab/seurat-data 4dc08e022f51c324bc7bf785b1b5771d2742701d
satijalab/azimuth 51e852319b8ce79135d568308fa95efd4404291b
L
cp ./*.tar.gz /out/
chown "$(stat -c %u:%g /out)" /out/*.tar.gz
EOF
cd "$here" && md5sum ./*.tar.gz | sed 's| \./| |' > MD5SUMS && cat MD5SUMS
