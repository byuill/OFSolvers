#!/bin/bash
# OpenFOAM v1912 for Ubuntu 24.04: packaged binaries plus the matching source
# headers that solvers need. Needs root for apt. Writes FOLDER/env.sh to source.
set -euo pipefail
folder=${1:?Usage: scripts/setup-openfoam-ubuntu.sh /absolute/empty/folder}
case "$folder" in /*) ;; *) echo 'Use an absolute folder.' >&2; exit 1;; esac
mkdir -p "$folder"; [ -z "$(ls -A "$folder")" ] || { echo 'Choose an empty folder.' >&2; exit 1; }
sudo=; [ "$(id -u)" = 0 ] || sudo=sudo
sed 's/^Types: deb$/Types: deb-src/' /etc/apt/sources.list.d/ubuntu.sources | $sudo tee /etc/apt/sources.list.d/ofsolvers-src.sources >/dev/null
$sudo apt-get update -qq
$sudo apt-get install -y -qq --no-install-recommends openfoam libopenmpi-dev openmpi-bin g++ make flex
(cd "$folder" && apt-get source -qq --download-only openfoam && tar xf openfoam_1912*.orig.tar.bz2 && rm openfoam_1912*)
root=$(echo "$folder"/openfoam-OpenFOAM-v1912*)
cat > "$folder/env.sh" <<EOF
export WM_PROJECT_DIR=$root WM_PROJECT=OpenFOAM WM_PROJECT_VERSION=v1912
export WM_ARCH=linux64 WM_COMPILER=Gcc WM_COMPILER_TYPE=system WM_COMPILE_OPTION=Opt
export WM_PRECISION_OPTION=DP WM_LABEL_SIZE=32 WM_LABEL_OPTION=Int32 WM_MPLIB=SYSTEMOPENMPI WM_OPTIONS=linux64GccDPInt32Opt
export WM_CC=gcc WM_CXX=g++ WM_CFLAGS='-m64 -fPIC' WM_CXXFLAGS='-m64 -fPIC -std=c++11' WM_LDFLAGS=-m64
export WM_DIR=$root/wmake FOAM_SRC=$root/src LIB_SRC=$root/src FOAM_APP=$root/applications
export FOAM_SOLVERS=$root/applications/solvers FOAM_LIBBIN=/usr/lib FOAM_MPI=openmpi-system
export FOAM_ETC=/usr/share/openfoam/etc MPI_ARCH_PATH=/usr/lib/x86_64-linux-gnu/openmpi
export FOAM_USER_APPBIN=$folder/bin FOAM_USER_LIBBIN=$folder/lib
export PATH=$folder/bin:$root/wmake:$root/bin:\$PATH LD_LIBRARY_PATH=$folder/lib:\${LD_LIBRARY_PATH:-}
EOF
mkdir -p "$folder/bin" "$folder/lib"
set +u; source "$folder/env.sh"; set -u
make -s -C "$WM_DIR/src"
find "$LIB_SRC" -name Make -type d | while read -r d; do wmakeLnInclude -s "$(dirname "$d")" >/dev/null; done
echo "Ready: source $folder/env.sh"
