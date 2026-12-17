#!/bin/bash
set -eu


## Constants
#
PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/adjoinablempi/install}" # Set to location where external package should be installed
PETSC_ROOT="${EXT_PETSC:-${ISSM_DIR}/externalpackages/petsc/install}" # MPI is taken from PETSc

# Cleanup
rm -rf ${PREFIX} src

# Download source
$ISSM_DIR/scripts/DownloadExternalPackage.sh 'https://github.com/ISSMteam/ISSM-ExternalPackages/raw/refs/heads/main/adjoinablempi.tar.gz' 'adjoinablempi.tar.gz'

# Unpack source
tar -zxvf adjoinablempi.tar.gz

# Configure
cd src
./configure \
	--prefix="${PREFIX}" \
	--libdir="${PREFIX}/lib" \
	--with-mpi-root="${PETSC_ROOT}" \
	--enable-requestOnTrace

# Compile and install
if [ $# -eq 0 ]; then
	make
	make install
else
	make -j $1
	make -j $1 install
fi
