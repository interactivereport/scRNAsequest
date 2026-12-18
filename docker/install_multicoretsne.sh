#!/usr/bin/env bash
# MulticoreTSNE 0.1 (PyPI sdist) passes a bare "--" to cmake, which cmake >= 3.x rejects ("Unknown argument --").
# conda-forge patches this; do the same and build it against the venv's numpy.
set -e
tmp=$(mktemp -d)
cd $tmp
pip download --no-deps --no-binary :all: MulticoreTSNE==0.1
tar xzf MulticoreTSNE-0.1.tar.gz
sed -i 's/self.cmake_args or "--"/self.cmake_args or "-Wno-dev"/' MulticoreTSNE-0.1/setup.py
grep -q -- '-Wno-dev' MulticoreTSNE-0.1/setup.py
pip install --no-build-isolation ./MulticoreTSNE-0.1
cd / && rm -rf $tmp
