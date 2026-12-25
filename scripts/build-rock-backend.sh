#!/bin/bash
# Optional polyhedral rock CFD-DEM: pinned openHFDIB-DEM, ported to OpenFOAM v1912.
# Builds libHFDIBDEM, HFDIBDEMFoam (dry) and interHFDIBFoam (free surface) into
# FOAM_USER_LIBBIN / FOAM_USER_APPBIN. Sources are downloaded, not vendored.
set -euo pipefail
source_dir=${1:?Usage: scripts/build-rock-backend.sh /absolute/empty/source/folder}
case "$source_dir" in /*) ;; *) echo 'Use an absolute source folder.' >&2; exit 1;; esac
if [ -d "$source_dir" ] && [ -n "$(ls -A "$source_dir")" ]; then
    echo 'Choose an empty source folder; existing files are protected.' >&2; exit 1
fi
case "${WM_PROJECT_VERSION:-}" in v1912|1912) ;; *) echo 'Activate OpenFOAM v1912 first.' >&2; exit 1;; esac
: "${FOAM_USER_LIBBIN:?}" "${FOAM_USER_APPBIN:?}"
commit=6ce246c7fa66d46f13ba01c4ffd09ce03b867d6c
patch_file=$(cd "$(dirname "$0")/patches" && pwd)/openhfdib-dem-v1912.patch
git init -q "$source_dir"
git -C "$source_dir" fetch -q --depth 1 https://github.com/techMathGroup/openHFDIB-DEM.git "$commit"
git -C "$source_dir" checkout -q FETCH_HEAD
git -C "$source_dir" apply "$patch_file"
mkdir -p "$FOAM_USER_LIBBIN" "$FOAM_USER_APPBIN"
(cd "$source_dir/src/HFDIBDEM" && wmake libso)
(cd "$source_dir/applications/solvers/pureDEM/HFDIBDEMFoam" && wmake)
(cd "$source_dir/applications/solvers/multiphase/interHFDIBFoam" && wmake)
echo "Built HFDIBDEMFoam and interHFDIBFoam in $FOAM_USER_APPBIN"
