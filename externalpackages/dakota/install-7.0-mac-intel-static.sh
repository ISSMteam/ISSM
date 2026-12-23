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

## Environment
#
export BLAS_LIBS="${PETSC_DIR_INSTALL}/lib/libfblas.a;${LIBGFORTRAN_STATIC};${LIBQUADMATH_STATIC};${LIBGCC_STATIC}" # CMake list (semicolon-separated), NOT a space-separated string; read by configs/7.0/cmake/BuildDakotaCustom.cmake via $ENV{BLAS_LIBS}
export DAK_BUILD=${ISSM_DIR}/externalpackages/dakota/build # DO NOT CHANGE THIS
export DAK_INSTALL=${PREFIX} # DO NOT CHANGE THIS
export DAK_SRC=${ISSM_DIR}/externalpackages/dakota/src # DO NOT CHANGE THIS
export LAPACK_LIBS="${PETSC_DIR_INSTALL}/lib/libflapack.a;${LIBGFORTRAN_STATIC};${LIBQUADMATH_STATIC};${LIBGCC_STATIC}" # CMake list (see BLAS_LIBS)

# Cleanup
rm -rf ${DAK_BUILD} ${DAK_INSTALL} ${DAK_SRC}
mkdir -p ${DAK_BUILD} ${DAK_INSTALL} ${DAK_SRC}

# Directory that contains only the STATIC Fortran runtime. The linker picks the
# first directory on the search path that has either a .a or a .dylib of the
# requested name, and the gcc15 directory has both (libgfortran.dylib next to
# libgfortran.a), so '-lgfortran' would otherwise bind to the shared copy and the
# executables would load @rpath/libgfortran.5.dylib at run time. CMake also emits
# '-lgcc_s.1.1' (the name of the shared libgcc); libgcc.a is provided under that
# name here so that it resolves to the static libgcc as well.
STATIC_RUNTIME_DIR="${DAK_BUILD}/static-runtime"
mkdir -p ${STATIC_RUNTIME_DIR}
ln -sf ${LIBGFORTRAN_STATIC} ${STATIC_RUNTIME_DIR}/libgfortran.a
ln -sf ${LIBQUADMATH_STATIC} ${STATIC_RUNTIME_DIR}/libquadmath.a
ln -sf ${LIBGCC_STATIC} ${STATIC_RUNTIME_DIR}/libgcc.a
ln -sf ${LIBGCC_STATIC} ${STATIC_RUNTIME_DIR}/libgcc_s.1.1.a
if [ -f ${LIBGCC_ROOT}/libgcc_eh.a ]; then
    ln -sf ${LIBGCC_ROOT}/libgcc_eh.a ${STATIC_RUNTIME_DIR}/libgcc_eh.a
fi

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
# NOTE:
# - -DDAKOTA_NO_FIND_TRILINOS=TRUE makes Dakota build its own (static) copies of
#	Teuchos and ROL. Without it, find_package(Trilinos) searches the parent
#	prefix of every directory on PATH, and with several ext workspaces on
#	PATH (see ISSM_EXT_ROOTS) it can find a shared Trilinos from another
#	workspace (e.g., Ext-Full/dakota/standard). The resulting binaries then
#	load librol/libteuchos*.dylib through @rpath, which are not installed
#	alongside them, so they fail to start.
#
cd ${DAK_BUILD}
cmake \
    -DBUILD_SHARED_LIBS=OFF \
    -DBUILD_STATIC_LIBS=ON \
    -DCMAKE_C_COMPILER=${MPI_HOME}/bin/mpicc \
    -DCMAKE_CXX_COMPILER=${MPI_HOME}/bin/mpicxx \
    -DCMAKE_CXX_FLAGS="-fPIC" \
    -DCMAKE_EXE_LINKER_FLAGS="-L${STATIC_RUNTIME_DIR}" \
    -DCMAKE_SHARED_LINKER_FLAGS="-L${STATIC_RUNTIME_DIR}" \
    -DCMAKE_MODULE_LINKER_FLAGS="-L${STATIC_RUNTIME_DIR}" \
    -DCMAKE_Fortran_COMPILER="${MPI_HOME}/bin/mpif77" \
    -DENABLE_DAKOTA_DOCS=FALSE \
    -DDAKOTA_NO_FIND_TRILINOS=TRUE \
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

# libdakota_ir.a (InstructionMaterializer, used by libdakota_src.a for JSON
# input) is built but not installed by 'make install'; copy it so that ISSM can
# link against it
cp ${DAK_BUILD}/src/libdakota_ir.a ${DAK_INSTALL}/lib

# Dakota's installed headers include nlohmann/json.hpp, but it is not 
# installed; copy it so that ISSM can find it
cp -R ${DAK_SRC}/packages/external/json/include/nlohmann ${DAK_INSTALL}/include
mkdir -p ${DAK_INSTALL}/include/util
cp ${DAK_SRC}/src/util/*.hpp ${DAK_INSTALL}/include/util # Installed model_utils.hpp/generic_factory.hpp include these, but they are not installed
cp ${DAK_BUILD}/generated/src/ir/generated_ir_types.hpp ${DAK_INSTALL}/include # Also included by installed headers (IRStore.hpp), but not installed
