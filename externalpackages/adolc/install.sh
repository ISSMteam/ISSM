#!/bin/bash
set -eu


## Constants
#
VER="2.7.2"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/adolc/install}" # Set to location where external package should be installed

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Keeping the following commented line for potential future use.
#git clone https://gitlab.com/adol-c/adol-c.git src

# Download source
${ISSM_DIR}/scripts/DownloadExternalPackage.sh "https://github.com/coin-or/ADOL-C/archive/refs/tags/releases/${VER}.tar.gz" "ADOL-C.tar.gz"

# Unpack source
tar -zxvf ADOL-C.tar.gz

# Move source to 'src' directory
mv ADOL-C-releases-${VER}/* src/
rm -rf ADOL-C-releases-${VER}

# Configure and compile
cd src
./configure \
	--prefix=${PREFIX} \
	--libdir=${PREFIX}/lib 

if [ $# -eq 0 ]; then
	make V=1
else
	make -j $1 V=1
fi
make V=1 install
