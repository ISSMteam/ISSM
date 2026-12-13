#!/bin/bash
set -eu


## Constants
#
VER="2.7.2"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/adolc/install}" # Set to location where external package should be installed
PETSC_ROOT="${EXT_PETSC:-${ISSM_DIR}/externalpackages/petsc/install}"
AMPI_ROOT="${EXT_ADJOINABLEMPI:-${ISSM_DIR}/externalpackages/adjoinablempi/install}"

# Keeping the following commented line for potential future use.
#git clone https://gitlab.com/adol-c/adol-c.git src

## Environment
#
export CFLAGS="-O2 -L${PETSC_ROOT}/lib -lmpi"
export CXXFLAGS="-O2 -std=c++11 -L${PETSC_ROOT}/lib -lmpi"

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Download source
${ISSM_DIR}/scripts/DownloadExternalPackage.sh "https://github.com/coin-or/ADOL-C/archive/refs/tags/releases/${VER}.tar.gz" "ADOL-C.tar.gz"

# Unpack source
tar -zxvf ADOL-C.tar.gz

# Move source to 'src' directory
mv ADOL-C-releases-${VER}/* src/
rm -rf ADOL-C-releases-${VER}

# Configure
cd src
./configure \
	--prefix=${PREFIX} \
	--libdir=${PREFIX}/lib \
	--with-mpi-root=${PETSC_ROOT} \
	--enable-ampi \
	--with-ampi=${AMPI_ROOT} \
	--with-soname=adolc \
	--disable-tapedoc-values

# Clean
make clean

# Compile
if [ $# -eq 0 ]; then
	make V=1
else
	make -j $1 V=1
fi

# Install
make V=1 install
