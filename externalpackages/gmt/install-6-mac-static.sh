#!/bin/bash
set -e


# NOTE: After GMT version 6.0.0, we must build a shared copy of libgmt for our 
# distributables as GMT moved from individual executables to a single 
# executable with modules. For example,
#
#   gmtselect -> gmt select
#
# These modules are not compiled into the static version of libgmt (and likely) 
# never will be.
#
# NOTE: GMT's optional multithreading support (the -x option of many modules) 
# is DISABLED by default in this build. It requires GLIB (libglib-2.0, 
# libgthread-2.0 and their dependencies libintl and libpcre2-8) to be available 
# as STATIC libraries, which a stock macOS install does not provide. To build 
# with multithreading support, install glib2 and pcre2 (e.g. with MacPorts,
#
#   sudo port install glib2 pcre2
#
# making sure that the static libraries, libglib-2.0.a, libgthread-2.0.a and
# libpcre2-8.a, end up under /usr or /opt), then run this script with,
#
#   GMT_USE_GLIB_THREADS=TRUE
#
# set in the environment. Without GLIB, the build fails at compile time with
# "'glib.h' file not found" if threading is left enabled.
#

## Constants
#
VER="6.6.0"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/gmt/install}"

# Check for MacPorts distribution of libiconv
if [ -f /opt/local/lib/libiconv.a ]; then
    LIBICONV="/opt/local/lib/libiconv.a"
else
    LIBICONV="-liconv"
fi

# Multithreading support (requires GLIB; see note above)
GMT_USE_GLIB_THREADS="${GMT_USE_GLIB_THREADS:-FALSE}"
GLIB_CMAKE_ARGS=()
if [ "${GMT_USE_GLIB_THREADS}" == "TRUE" ]; then
    echo "Finding libglib..."
    LIBGLIB=$(find /usr /opt -name libglib-2.0.* 2>/dev/null | egrep -n libglib-2.0.a | egrep -v i386 | sed "s/[0-9]*://g" | head -1)
    LIBGLIB_ROOT=${LIBGLIB%/*}
    GLIB_H=$(find /usr /opt -name glib.h 2>/dev/null | head -1)
    GLIB_H_DIR=${GLIB_H%/*}
    GLIBCONFIG_H=$(find /opt -name glibconfig.h 2>/dev/null | head -1)
    GLIBCONFIG_H_DIR=${GLIBCONFIG_H%/*}
    echo "Finding libintl..."
    LIBINTL=$(find /usr /opt -name libintl.* 2>/dev/null | egrep -n libintl.a | egrep -v i386 | sed "s/[0-9]*://g" | head -1)
    echo "Finding libpcre..."
    LIBPCRE=$(find /usr /opt -name libpcre2-8* 2>/dev/null | egrep -n libpcre2-8.a | egrep -v i386 | sed "s/[0-9]*://g" | head -1)
    GLIB_CMAKE_ARGS=(
        -DGLIB_INCLUDE_DIRS="${GLIB_H_DIR};${GLIBCONFIG_H_DIR}"
        -DGLIB_LIBRARY="${LIBGLIB} ${LIBGLIB_ROOT}/libgthread-2.0.a ${LIBINTL} ${LIBICONV} ${LIBPCRE} -framework Foundation"
    )
fi

# NOTE: libgdal.a (see ../gdal) is linked statically against MacPorts' SQLite3 and
# Blosc, which it needs for sqlite3_load_extension() (omitted from the macOS SDK's
# libsqlite3.tbd) and blosc_list_compressors(). Blosc in turn needs LZ4 and zstd.
# They must be listed explicitly, as static libraries do not carry their own
# dependencies.
GDAL_EXTRA_LIBS="-lm ${HDF5_ROOT}/lib/libhdf5_hl.a ${HDF5_ROOT}/lib/libhdf5.a ${ZLIB_ROOT}/lib/libz.a -ldl /opt/local/lib/libsqlite3.a ${PROJ_ROOT}/lib/libproj.a /opt/local/lib/libblosc.a /opt/local/lib/liblz4.a /opt/local/lib/libzstd.a ${LIBICONV} ${MPI_ROOT}/lib/libmpicxx.a -lc++" # See also patch for configuration file ./configs/${VER%.*}/static/cmake/modules/FindGDAL.cmake
NETCDF_EXTRA_LIBS="${CURL_ROOT}/lib/libcurl.a ${HDF5_ROOT}/lib/libhdf5_hl.a ${HDF5_ROOT}/lib/libhdf5.a ${ZLIB_ROOT}/lib/libz.a" # See also patch for configuration file ./configs/${VER%.*}/static/cmake/modules/FindNETCDF.cmake)

# Environment
#
export CC=mpicc
export CFLAGS="${CFLAGS} -w"

# Download source
$ISSM_DIR/scripts/DownloadExternalPackage.sh "https://github.com/GenericMappingTools/gmt/archive/refs/tags/${VER}.tar.gz" "gmt-${VER}.tar.gz"

# Unpack source
tar -zxvf gmt-${VER}.tar.gz

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Move source to 'src' directory
mv gmt-${VER}/* src
rm -rf gmt-${VER}

# Copy custom configuration files to source
cp ./src/cmake/ConfigUserAdvancedTemplate.cmake ./src/cmake/ConfigUser.cmake

# Patch source
patch ./src/cmake/ConfigUser.cmake < ./configs/${VER%.*}/static/cmake/ConfigUserAdvancedTemplate.cmake.patch
patch ./src/cmake/modules/FindGDAL.cmake < ./configs/${VER%.*}/static/cmake/modules/FindGDAL.cmake.patch
patch ./src/cmake/modules/FindGLIB.cmake < ./configs/${VER%.*}/static/cmake/modules/FindGLIB.cmake.patch
patch ./src/cmake/modules/FindGSHHG.cmake < ./configs/${VER%.*}/static/cmake/modules/FindGSHHG.cmake.patch
patch ./src/cmake/modules/FindNETCDF.cmake < ./configs/${VER%.*}/static/cmake/modules/FindNETCDF.cmake.patch

# Disable multithreading unless GLIB is available (see note above)
if [ "${GMT_USE_GLIB_THREADS}" != "TRUE" ]; then
    sed -i.orig "s/^set (GMT_USE_THREADS TRUE)/set (GMT_USE_THREADS FALSE)/" ./src/cmake/ConfigUser.cmake
    if ! grep -q "^set (GMT_USE_THREADS FALSE)" ./src/cmake/ConfigUser.cmake; then
        echo "ERROR: could not disable GMT_USE_THREADS in ConfigUser.cmake" >&2
        exit 1
    fi
fi

# Configure
cd src
mkdir build
cd build

# NOTE:
# - The CMake modules used to find and probe the BLAS and LAPACK libraries do
#   not seem to handle the situation where BLAS_LIBRARY and LAPACK_LIBRARY are
#   set but we are working with static libraries
#   (see customized ConfigUser.static.cmake). Using BLAS_LIBRARIES and
#   LAPACK_LIBRARIES is a workaround.
#
cmake \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DBLAS_LIBRARIES="-lblas;${LIBGFORTRAN_STATIC};${LIBQUADMATH_STATIC};${LIBGCC_STATIC}" \
    -DCURL_INCLUDE_DIR="${CURL_ROOT}/include" \
    -DCURL_LIBRARY="${CURL_ROOT}/lib/libcurl.a" \
    -DGDAL_EXTRA_LIBS="${GDAL_EXTRA_LIBS}" \
    "${GLIB_CMAKE_ARGS[@]}" \
    -DLAPACK_LIBRARIES="-llapack;${LIBGFORTRAN_STATIC};${LIBQUADMATH_STATIC};${LIBGCC_STATIC}" \
    -DNETCDF_EXTRA_LIBS="${NETCDF_EXTRA_LIBS}" \
    ..

# Compile and install
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi
