#!/bin/bash
set -e


# Dependencies
# - MPI implementation (for parallel I/O support)
# - hdf5 (1.8.9 / 1.10.1 or later, for netCDF-4 support)
# - zlib (1.2.5 or later, for netCDF-4 compression)
# - curl (7.18.0 or later, for DAP remote access client support)
#
# Sources:
# - https://www.unidata.ucar.edu/software/netcdf/documentation/NUG/getting_and_building_netcdf.html#building
#
# NOTE:
# - Certain configuration tests fail if libraries are not supplied explicitly
#
# TODO:
# - Compile and link curl statically (issue with DAP and system libs on macOS 
#   with more restrictive Gatekeeper; see also --disable-dap option in 
#   configuration)
#

# Constants
#
VER="4.10.1"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/netcdf/install}" # Set to location where external package should be installed

# Environment
#
export CC=mpicc
export CFLAGS="${CFLAGS} -w"
export CXX=mpicxx
export CXXFLAGS="${CXXFLAGS} -w"

# Download source
$ISSM_DIR/scripts/DownloadExternalPackage.sh "https://downloads.unidata.ucar.edu/netcdf-c/${VER}/netcdf-c-${VER}.tar.gz" "netcdf-c-${VER}.tar.gz"

# Unpack source
tar -zxvf netcdf-c-${VER}.tar.gz

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Move source to 'src' directory
mv netcdf-c-${VER}/* src
rm -rf netcdf-c-${VER}

# Configure
cd src
cmake \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DBUILD_SHARED_LIBS=OFF \
    -DCMAKE_FIND_LIBRARY_SUFFIXES=".a" \
    -DENABLE_NETCDF_4=ON \
    -DENABLE_DAP=OFF \
    -DENABLE_TESTS=OFF \
    -DENABLE_PARALLEL4=ON \
    -DENABLE_CDF5=ON \
    -DENABLE_PARALLEL_TESTS=OFF \
    -DH5Literate_vers=1 \
    -DHDF5_ROOT="${HDF5_ROOT}" \
    -DHDF5_DIR="${HDF5_ROOT}/lib/cmake/hdf5" \
    -DHDF5_USE_STATIC_LIBRARIES=ON \
    -DBlosc_RELEASE_LIBRARY="/opt/local/lib/libblosc.a" \
    -DZstd_RELEASE_LIBRARY="/opt/local/lib/libzstd.a" \
    -DLIBXML2_LIBRARY="/opt/local/lib/libxml2.a"

# Compile and install
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi
