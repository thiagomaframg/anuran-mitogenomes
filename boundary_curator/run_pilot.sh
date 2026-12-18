#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
# New consolidated analysis only; refuses to overwrite an existing decisions.tsv.
exec python3 -m boundary_curator.consolidate_079 build "$@"
