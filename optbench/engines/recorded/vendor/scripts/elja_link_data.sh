#!/usr/bin/env bash
# usage: scripts/elja_link_data.sh <inflated-data-directory>
# The archived inputs (models, endpoints, references) are gitignored under
# data/. A checkout links each top-level entry of one inflated copy instead
# of duplicating 1.8 GB of home. Existing entries are left alone.
set -euo pipefail
source=$(cd "$1" && pwd)
repro=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$repro/data"
for entry in "$source"/*; do
    name=$(basename "$entry")
    [[ -e "$repro/data/$name" ]] || ln -s "$entry" "$repro/data/$name"
done
ls -l "$repro/data"
