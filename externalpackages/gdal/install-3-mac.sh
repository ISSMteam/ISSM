#!/bin/bash
set -e


## TODO
#   - May want to supply path to Python instead of, effectively, using result of `which python`
#

## Constants
#
VER="3.13.3"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/gdal/install}"

## Environment
#
export CFLAGS="${CFLAGS} -w"
export CXXFLAGS="${CXXFLAGS} -w"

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

# Patch: gtiffdataset.h has std::vector<std::unique_ptr<GTiffJPEGOverviewDS>>
# members but only forward-declares GTiffJPEGOverviewDS, so any file that
# instantiates the vector fails on older toolchains (e.g., Apple clang 14 /
# MacOSX13.1 SDK). Include the complete type. No-op if already present.
#
GTIFFDATASET="src/frmts/gtiff/gtiffdataset.h"
if [ -f "${GTIFFDATASET}" ]; then
    if ! grep -q 'gtiffjpegoverviewds.h' "${GTIFFDATASET}"; then
        if grep -q '^#include "gdal_pam.h"' "${GTIFFDATASET}"; then
            sed -i.bak 's|^#include "gdal_pam.h"|&\n#include "gtiffjpegoverviewds.h"|' "${GTIFFDATASET}"
            rm -f "${GTIFFDATASET}.bak"
        else
            echo "WARNING: anchor include not found in ${GTIFFDATASET}; patch not applied" >&2
        fi
    fi
else
    echo "WARNING: ${GTIFFDATASET} not found; patch not applied" >&2
fi

# Patch: swig/python/setup.py.in shares one extra_compile_args list between all
# extensions, so '-std=c++11' (added for C++ extensions) leaks into the
# C-only osgeo._gdalconst extension and clang rejects it. Give each extension
# its own copy. No-op if already patched.
#
SETUPPY="src/swig/python/setup.py.in"
if [ -f "${SETUPPY}" ]; then
    if grep -q 'extra_compile_args=extra_compile_args,' "${SETUPPY}"; then
        sed -i.bak 's|extra_compile_args=extra_compile_args,|extra_compile_args=list(extra_compile_args),|' "${SETUPPY}"
        rm -f "${SETUPPY}.bak"
    fi
else
    echo "WARNING: ${SETUPPY} not found; patch not applied" >&2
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

# Configure
cd src
cmake \
    ${ICONV_CMAKE_ARGS} \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER=mpicc \
    -DCMAKE_CXX_COMPILER=mpicxx \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_PYTHON_BINDINGS=OFF \
    -DGDAL_PYTHON_INSTALL_PREFIX="${PREFIX}" \
    -DGDAL_SET_INSTALL_RELATIVE_RPATH=ON \
    -DGDAL_USE_ARCHIVE=OFF \
    -DGDAL_USE_CRYPTOPP=OFF \
    -DCURL_DIR="${CURL_ROOT}" \
    -DGDAL_USE_JPEG_INTERNAL=ON \
    -DGDAL_USE_JPEG12_INTERNAL=ON \
    -DGDAL_USE_JSONC=OFF \
    -DNETCDF_DIR="${NETCDF_ROOT}" \
    -DGDAL_USE_OPENJPEG=OFF \
    -DGDAL_USE_OPENSSL=OFF \
    -DGDAL_USE_PNG_INTERNAL=ON \
    -DPROJ_DIR="${PROJ_ROOT}" \
    -DGDAL_USE_TIFF_INTERNAL=ON \
    -DZLIB_DIR="${ZLIB_ROOT}" \
    -DGDAL_USE_ZSTD=OFF

# Compile and install
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi

## Add path to certain libraries to rpath for libraries that need it
#
# TODO: Figure out how to reconfigure source to add to rpath at compile time
#
cd ${PREFIX}/lib
install_name_tool -add_rpath ${NETCDF_ROOT}/lib libgdal.dylib
install_name_tool -add_rpath ${PROJ_ROOT}/lib libgdal.dylib
