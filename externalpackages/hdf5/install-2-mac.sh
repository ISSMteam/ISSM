#!/bin/bash
set -e


## Constants
#
VER="2.3.0"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/hdf5/install}" # Set to location where external package should be installed

## Environment
#
export CC=mpicc
export CFLAGS="${CFLAGS} -w"

# Download source
$ISSM_DIR/scripts/DownloadExternalPackage.sh "https://github.com/HDFGroup/hdf5/releases/download/${VER}/hdf5-${VER}.tar.gz" "hdf5-${VER}.tar.gz"

# Untar source
tar -zxvf hdf5-${VER}.tar.gz

# Cleanup
rm -rf install src
mkdir install src

# Move source to 'src' directory
mv hdf5-${VER}/* src/
rm -rf hdf5-${VER}

# Configure
#
# NOTE:
# - Built with CMake (rather than Autotools) so that the installation includes
#   CMake package files (lib/cmake/hdf5) that export the namespaced imported
#   targets (hdf5::hdf5, hdf5::hdf5_hl). NetCDF's CMake package files refer to
#   these targets, so GDAL (which finds NetCDF via its CMake package files)
#   cannot configure without them. HDF5 1.*.* does not export them.
#
cd src
mkdir build && cd build
cmake .. \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_STATIC_LIBS=OFF \
    -DBUILD_TESTING=OFF \
    -DHDF5_BUILD_EXAMPLES=OFF \
    -DHDF5_BUILD_TOOLS=ON \
    -DHDF5_BUILD_HL_LIB=ON \
    -DHDF5_BUILD_CPP_LIB=OFF \
    -DHDF5_BUILD_FORTRAN=OFF \
    -DHDF5_BUILD_JAVA=OFF \
    -DHDF5_ENABLE_PARALLEL=ON \
    -DHDF5_ENABLE_ZLIB_SUPPORT=ON \
    -DHDF5_ENABLE_SZIP_SUPPORT=OFF \
    -DZLIB_ROOT="${ZLIB_ROOT}" \
    -DZLIB_INCLUDE_DIR="${ZLIB_ROOT}/include" \
    -DZLIB_LIBRARY="${ZLIB_ROOT}/lib/libz.dylib"

# Compile and install
#
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi
