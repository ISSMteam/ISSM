#!/bin/bash
set -eu


## Constants
#
VER="7.0.0"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/dakota/install}" # Set to location where external package should be installed

# PETSc (BLAS, LAPACK, MPI) is built by a different ext package project and may
# not be in this workspace; etc/environment.sh sets PETSC_ROOT to wherever it
# resolved it (and MPI_HOME if PETSc provides MPI)
PETSC_DIR_INSTALL="${PETSC_ROOT:-${ISSM_DIR}/externalpackages/petsc/install}"
if [ -z "${MPI_HOME:-}" ]; then
    echo "ERROR: MPI_HOME is not set; PETSc (with MPICH) was not found at '${PETSC_DIR_INSTALL}'." >&2
    echo "       Build the Basic external packages first (ISSM_EXT_ROOTS='${ISSM_EXT_ROOTS:-}')." >&2
    exit 1
fi

# Find libgfortran and libgcc so we do not have to hardcode them
#
# TODO:
# - Move this to etc/environment.sh
# - Test if -static-libgfortran flag will avoid all of this.
# - Otherwise, refactor this to work with other gfortran installations.
#
echo "Finding libgfortran..."
LIBGFORTRAN=$(find /usr /opt -name libgfortran* 2>/dev/null | egrep -n libgfortran.a | egrep -v i386 | sed "s/[0-9]*://g" | head -1)
LIBGFORTRAN_ROOT=${LIBGFORTRAN%/*}
LIBGCC=$(find ${LIBGFORTRAN_ROOT} -name libgcc* 2>/dev/null | egrep -n libgcc.a | egrep -v i386 | sed "s/[0-9]*://g" | head -1)

## Environment
#
export BLAS_LIBS="${PETSC_DIR_INSTALL}/lib/libfblas.a;${LIBGFORTRAN_ROOT}/libgfortran.a;${LIBGFORTRAN_ROOT}/libquadmath.a;${LIBGCC}" # CMake list (semicolon-separated), NOT a space-separated string; read by configs/7.0/cmake/BuildDakotaCustom.cmake via $ENV{BLAS_LIBS}
export DAK_BUILD=${ISSM_DIR}/externalpackages/dakota/build # DO NOT CHANGE THIS
export DAK_INSTALL=${PREFIX} # DO NOT CHANGE THIS
export DAK_SRC=${ISSM_DIR}/externalpackages/dakota/src # DO NOT CHANGE THIS
export LAPACK_LIBS="${PETSC_DIR_INSTALL}/lib/libflapack.a;${LIBGFORTRAN_ROOT}/libgfortran.a;${LIBGFORTRAN_ROOT}/libquadmath.a;${LIBGCC}" # CMake list (see BLAS_LIBS)

# Cleanup
rm -rf ${DAK_BUILD} ${DAK_INSTALL} ${DAK_SRC}
mkdir -p ${DAK_BUILD} ${DAK_INSTALL} ${DAK_SRC}

# Download source
${ISSM_DIR}/scripts/DownloadExternalPackage.sh "https://github.com/snl-dakota/dakota/releases/download/v${VER}/dakota-${VER}-public-src-cli.tar.gz" "dakota-${VER}-public-src-cli.tar.gz"

# Unpack source
tar -zxvf dakota-${VER}-public-src-cli.tar.gz

# Move source to 'src' directory
mv dakota-${VER}-public-src-cli/* ${DAK_SRC}
rm -rf dakota-${VER}-public-src-cli

# On case-insensitive file systems (default for macOS), the top-level VERSION
# file in the source root is also visible as "version". Because the source
# root is on the include path, libc++ (C++20) <version> resolves to it and the
# build fails with "unknown type name DakotaVersion". Rename it; Dakota
# then generates its own version/build info (revision recorded as Unknown).
mv ${DAK_SRC}/VERSION ${DAK_SRC}/VERSION.dakota

# Copy customized source and configuration files to 'src' directory
cp configs/${VER%.*}/cmake/BuildDakotaCustom.cmake ${DAK_SRC}/cmake
cp configs/${VER%.*}/cmake/DakotaDev.cmake ${DAK_SRC}/cmake

# Patch source
patch ${DAK_SRC}/packages/dakota_parser/dakota_parser/tools/generate_validation_metadata.py configs/${VER%.*}/mac/intel/packages/dakota_parser/dakota_parser/tools/generate_validation_metadata.py.patch # AppleClang < 16 cannot capture structured bindings in lambdas; patched generator uses std::pair members instead

# Configure
#
cd ${DAK_BUILD}
cmake \
    -DBUILD_SHARED_LIBS=OFF \
    -DBUILD_STATIC_LIBS=ON \
    -DCMAKE_C_COMPILER=${MPI_HOME}/bin/mpicc \
    -DCMAKE_CXX_COMPILER=${MPI_HOME}/bin/mpicxx \
    -DCMAKE_CXX_FLAGS="-fPIC" \
    -DCMAKE_Fortran_COMPILER="${MPI_HOME}/bin/mpif77" \
    -DENABLE_DAKOTA_DOCS=FALSE \
    -DBoost_USE_STATIC_RUNTIME=ON \
    -DTPL_ENABLE_BLAS=ON \
    -DTPL_ENABLE_LAPACK=ON \
    -DBLAS_LIBRARY_DIRS="${PETSC_DIR_INSTALL}/lib" \
    -DTPL_BLAS_LIBRARIES="${BLAS_LIBS}" \
    -DBLAS_LIBRARIES="${BLAS_LIBS}" \
    -DLAPACK_LIBRARY_DIRS="${PETSC_DIR_INSTALL}/lib" \
    -DTPL_LAPACK_LIBRARIES="${LAPACK_LIBS}" \
    -DLAPACK_LIBRARIES="${LAPACK_LIBS};${BLAS_LIBS}" \
    -C${DAK_SRC}/cmake/BuildDakotaCustom.cmake \
    -C${DAK_SRC}/cmake/DakotaDev.cmake \
    ${DAK_SRC}

# Compile and install
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi

# Dakota's installed headers include nlohmann/json.hpp, but it is not 
# installed; copy it so that ISSM can find it
cp -R ${DAK_SRC}/packages/external/json/include/nlohmann ${DAK_INSTALL}/include
mkdir -p ${DAK_INSTALL}/include/util
cp ${DAK_SRC}/src/util/*.hpp ${DAK_INSTALL}/include/util # Installed model_utils.hpp/generic_factory.hpp include these, but they are not installed
cp ${DAK_BUILD}/generated/src/ir/generated_ir_types.hpp ${DAK_INSTALL}/include # Also included by installed headers (IRStore.hpp), but not installed
