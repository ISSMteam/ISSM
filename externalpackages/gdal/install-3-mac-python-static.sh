#!/bin/bash
set -e


# TODO
# - May want to supply path to Python instead of, effectively, using result 
#   of `which python`.
#

## Constants
#
VER="3.13.3"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/gdal/install}"

## Environment
#
export CFLAGS="${CFLAGS} -w"
export CXXFLAGS="${CXXFLAGS} -w"

# NOTE:
# - etc/environment.sh may add /opt/local/include (MacPorts) to these paths.
#   MacPorts' iconv.h then shadows the SDK header and its iconv() takes a
#   non-const second argument, which breaks port/cpl_recode_iconv.cpp.
#
unset C_INCLUDE_PATH CPLUS_INCLUDE_PATH

# NOTE:
# - Static libraries do not carry their own dependencies. libblosc.a needs
#   LZ4 and zstd symbols, which are not otherwise on the link line (zstd and
#   LZ4 are disabled as GDAL drivers). Without these, linking fails or
#   falls back to the shared copies in /opt/local/lib.
#
STATIC_EXTRA_LIBS="/opt/local/lib/liblz4.a /opt/local/lib/libzstd.a"

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Download source
${ISSM_DIR}/scripts/DownloadExternalPackage.sh "https://github.com/OSGeo/gdal/releases/download/v${VER}/gdal-${VER}.tar.gz" "gdal-${VER}.tar.gz"

# Unpack source
tar -zxvf gdal-${VER}.tar.gz

# Move source into 'src' directory
mv gdal-${VER}/* src
rm -rf gdal-${VER}

# Patch: gtiffdataset.h holds std::vector<std::unique_ptr<GTiffJPEGOverviewDS>>
# members but only forward-declares GTiffJPEGOverviewDS. With the libc++ in
# older Apple Command Line Tools (e.g. Apple clang 14 / MacOSX13.1 SDK), every 
# file that includes it and instantiates the vector destructor fails with 
# "invalid application of 'sizeof' to an incomplete type". Including the full 
# definition fixes it.
#
if ! grep -q 'gtiffjpegoverviewds.h' src/frmts/gtiff/gtiffdataset.h; then
    sed -i.orig 's/^class GTiffJPEGOverviewDS;/class GTiffJPEGOverviewDS;\n\n#include "gtiffjpegoverviewds.h"/' src/frmts/gtiff/gtiffdataset.h
    rm -f src/frmts/gtiff/gtiffdataset.h.orig
fi

# Patch: swig/python/setup.py.in passes the same 'extra_compile_args' list 
# object to every Extension. When the compiler does not default to C++11 (older 
# Apple clang), build_extensions() appends '-std=c++11' to each C++ extension,
# which, because the list is shared, also lands on the C-only osgeo._gdalconst 
# and fails with "invalid argument '-std=c++11' not allowed with 'C'". Give 
# each extension its own copy.
#
if ! grep -q 'GDAL_PYTHON_LDFLAGS' src/swig/python/setup.py.in; then
    sed -i.orig 's/extra_compile_args=extra_compile_args,/extra_compile_args=list(extra_compile_args),/; s/extra_link_args=extra_link_args)/extra_link_args=list(extra_link_args))/; s/^extra_link_args = \[\]/extra_link_args = os.environ.get("GDAL_PYTHON_LDFLAGS", "").split()/' src/swig/python/setup.py.in
    rm -f src/swig/python/setup.py.in.orig
fi

# Patch: gdal.cmake only adds the 'swig' subdirectory (Python bindings) when
# BUILD_SHARED_LIBS is ON, so with a static libgdal.a 
# -DBUILD_PYTHON_BINDINGS=ON is silently ignored and no osgeo package is built 
# or installed. Also add it when the bindings are requested.
#
if ! grep -q 'BUILD_SHARED_LIBS OR BUILD_PYTHON_BINDINGS' src/gdal.cmake; then
    sed -i.orig '/^# Bindings$/{n;s/^if (BUILD_SHARED_LIBS)$/if (BUILD_SHARED_LIBS OR BUILD_PYTHON_BINDINGS)/;}' src/gdal.cmake
    rm -f src/gdal.cmake.orig
fi

# Patch: if MacPorts' libiconv is installed, assume the build picks up its
# iconv.h (e.g., via C_INCLUDE_PATH/CPLUS_INCLUDE_PATH). That header renames 
# iconv() to libiconv() and declares the input buffer as a non-const 'char **', 
# which does not match the argument type GDAL derives from its configure check 
# (against the SDK's libiconv) in port/cpl_recode_iconv.cpp. The cast is valid 
# for either constness of the buffer. Also point CMake at MacPorts' libiconv so 
# that the 'libiconv' symbol resolves at link time. No-op if already patched.
#
ICONV_CMAKE_ARGS=""
if [ -f /opt/local/include/iconv.h ] && [ -f /opt/local/lib/libiconv.dylib ]; then
    ICONV_SRC="src/port/cpl_recode_iconv.cpp"
    if [ -f "${ICONV_SRC}" ]; then
        if ! grep -q 'const_cast<char \*\*>(&pszSrcBuf)' "${ICONV_SRC}"; then
            sed -i.bak 's|iconv(sConv, &pszSrcBuf,|iconv(sConv, const_cast<char **>(\&pszSrcBuf),|' "${ICONV_SRC}"
            rm -f "${ICONV_SRC}.bak"
        fi
    else
        echo "WARNING: ${ICONV_SRC} not found; patch not applied" >&2
    fi
    ICONV_CMAKE_ARGS="-DIconv_INCLUDE_DIR=/opt/local/include -DIconv_LIBRARY=/opt/local/lib/libiconv.dylib"
fi

# NOTE: The Python extension modules (osgeo/_gdal*.so) link only '-lgdal', 
# i.e., libgdal.a, and, as with any static library, none of its dependencies.
# Supply them (in the order GDAL's own executables link them) through
# GDAL_PYTHON_LDFLAGS, which the patched setup.py reads. The MPICH libraries 
# are needed because the MPI compiler wrappers build libgdal.a against MPI
# (without them: "symbol not found in flat namespace (_MPI_Aint_diff)" at
# import). The extensions are bundles linked with '-undefined dynamic_lookup', 
# so a missing library is not caught at link time; test with 'import 
# osgeo.gdal'.
#
export GDAL_PYTHON_LDFLAGS="-lm ${ZLIB_ROOT}/lib/libz.a ${CURL_ROOT}/lib/libcurl.a ${PROJ_ROOT}/lib/libproj.a ${NETCDF_ROOT}/lib/libnetcdf.a ${HDF5_ROOT}/lib/libhdf5_hl.a /opt/local/lib/libblosc.a /opt/local/lib/libzstd.a /opt/local/lib/libxml2.a ${HDF5_ROOT}/lib/libhdf5.a -ldl /opt/local/lib/libsqlite3.a /opt/local/lib/liblz4.a ${PETSC_ROOT}/lib/libmpi.a ${PETSC_ROOT}/lib/libpmpi.a"

# Configure
cd src
cmake \
    ${ICONV_CMAKE_ARGS} \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpicxx \
    -DBUILD_SHARED_LIBS=OFF \
    -DBUILD_PYTHON_BINDINGS=ON \
    -DGDAL_SET_INSTALL_RELATIVE_RPATH=ON \
    -DGDAL_USE_ARCHIVE=OFF \
    -DGDAL_USE_CRYPTOPP=OFF \
    -DCURL_INCLUDE_DIR="${CURL_ROOT}/include" \
    -DCURL_LIBRARY_RELEASE="${CURL_ROOT}/lib/libcurl.a" \
    -DCURL_USE_STATIC_LIBS=ON \
    -DGDAL_ENABLE_DRIVER_EXR=OFF \
    -DGDAL_USE_EXPAT=OFF \
    -DGDAL_USE_GEOTIFF_INTERNAL=ON \
    -DGDAL_USE_GIF_INTERNAL=ON \
    -DGDAL_USE_JPEG_INTERNAL=ON \
    -DGDAL_USE_JPEG12_INTERNAL=ON \
    -DGDAL_USE_JSONC=OFF \
    -DGDAL_USE_LIBAEC=OFF \
    -DGDAL_USE_LIBXML2=OFF \
    -DGDAL_USE_LIBLZMA=OFF \
    -DGDAL_USE_LZ4=OFF \
    -DNETCDF_INCLUDE_DIR="${NETCDF_ROOT}/include" \
    -DNETCDF_LIBRARY="${NETCDF_ROOT}/lib/libnetcdf.a" \
    -DGDAL_USE_OPENCL=OFF \
    -DGDAL_USE_OPENJPEG=OFF \
    -DGDAL_USE_OPENSSL=OFF \
    -DGDAL_USE_PNG_INTERNAL=ON \
    -DGDAL_USE_POSTGRESQL=OFF \
    -DPROJ_INCLUDE_DIR="${PROJ_ROOT}/include" \
    -DPROJ_LIBRARY_RELEASE="${PROJ_ROOT}/lib/libproj.a" \
    -DGDAL_USE_TIFF_INTERNAL=ON \
    -DZLIB_INCLUDE_DIR="${ZLIB_ROOT}/include" \
    -DZLIB_LIBRARY_RELEASE="${ZLIB_ROOT}/lib/libz.a" \
    -DZLIB_IS_STATIC=ON \
    -DGDAL_USE_ZSTD=OFF \
    -DHDF5_ROOT="${HDF5_ROOT}" \
    -DHDF5_DIR="${HDF5_ROOT}/lib/cmake/hdf5" \
    -DHDF5_USE_STATIC_LIBRARIES=ON \
    -DNetCDF_DIR="${NETCDF_ROOT}/lib/cmake/netCDF" \
    -DSQLite3_INCLUDE_DIR="/opt/local/include" \
    -DSQLite3_LIBRARY="/opt/local/lib/libsqlite3.a" \
    -DBLOSC_INCLUDE_DIR="/opt/local/include" \
    -DBLOSC_LIBRARY="/opt/local/lib/libblosc.a" \
    -DCMAKE_C_STANDARD_LIBRARIES="${STATIC_EXTRA_LIBS}" \
    -DCMAKE_CXX_STANDARD_LIBRARIES="${STATIC_EXTRA_LIBS}"

# Compile and install
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi
