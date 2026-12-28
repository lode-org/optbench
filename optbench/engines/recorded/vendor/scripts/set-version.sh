#!/usr/bin/env bash
# Write or check the version of this repository. pixi.toml is the source, and README.org
# and CHANGELOG.md name the same version.
#
# scripts/set-version.sh X.Y.Z | --check
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

if [[ "$#" -ne 1 ]]; then
  echo "usage: scripts/set-version.sh <X.Y.Z> | --check" >&2
  exit 2
fi
if [[ "$1" != "--check" ]]; then
  sed -i "s/^version = \".*\"$/version = \"$1\"/" pixi.toml
  sed -i "s/^\(\*Version of this repository:\*\) v[0-9.]*[0-9]/\1 v$1/" README.org
fi

version="$(sed -n 's/^version = "\(.*\)"$/\1/p' pixi.toml)"
grep -qF "*Version of this repository:* v$version." README.org || {
  echo "README.org does not name version $version" >&2
  exit 1
}
grep -qF "## [$version]" CHANGELOG.md || {
  echo "CHANGELOG.md has no section for $version" >&2
  exit 1
}
echo "version $version"
