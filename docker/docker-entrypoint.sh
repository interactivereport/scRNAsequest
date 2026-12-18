#!/usr/bin/env bash
# Runs the command given to `docker run <image> ...` (default: scAnalyzer).
set -e

if [[ ! -f /config/sys.yml ]]; then
  echo "WARNING: no sys.yml found at /config/sys.yml." >&2
  echo "         Mount one with: -v /path/to/sys.yml:/config/sys.yml:ro" >&2
fi

exec "$@"
