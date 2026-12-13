
#!/bin/bash
set -eu


## Constants
#
VER="7.0.0"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/dakota/install}" # Set to location where external package should be installed

# Find libgfortran so that we do not have to hardcode it.
#
# TODO:
# - Move this to etc/environment.sh
#
echo "Finding libgfortran..."
LIBGFORTRAN=$(find /usr -name libgfortran* 2>/dev/null | egrep -n libgfortran.a | sed "s/[0-9]*://g" | head -1)
LIBGFORTRAN_ROOT=${LIBGFORTRAN%/*}

## Environment
#
export BLAS_LIBS="${ISSM_DIR}/externalpackages/petsc/install/lib/libfblas.a;-lgfortran" # CMake list (semicolon-separated), NOT a space-separated string; read by configs/7.0/cmake/BuildDakotaCustom.cmake via $ENV{BLAS_LIBS}
export DAK_BUILD=${ISSM_DIR}/externalpackages/dakota/build # DO NOT CHANGE THIS
export DAK_INSTALL=${PREFIX} # DO NOT CHANGE THIS
export DAK_SRC=${ISSM_DIR}/externalpackages/dakota/src # DO NOT CHANGE THIS
export LAPACK_LIBS="${ISSM_DIR}/externalpackages/petsc/install/lib/libflapack.a;${ISSM_DIR}/externalpackages/petsc/install/lib/libfblas.a;-lgfortran" # CMake list (see BLAS_LIBS)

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

# Copy customized source and configuration files to 'src' directory
cp configs/${VER%.*}/cmake/BuildDakotaCustom.cmake ${DAK_SRC}/cmake
cp configs/${VER%.*}/cmake/DakotaDev.cmake ${DAK_SRC}/cmake

# Copy customized source and configuration files specific to Mac to 'src' directory
# cp configs/${VER}/mac/cmake/InstallDarwinDylibs.cmake ${DAK_SRC}/cmake

# Patch source
# patch ${DAK_SRC}/src/dakota_data_io.hpp configs/${VER}/src/dakota_data_io.hpp.patch

# Disable requirement of Python 2 for TriBITS
# sed -i'' -e 's|SET(PythonInterp_FIND_VERSION|#SET(PythonInterp_FIND_VERSION|' ${DAK_SRC}/packages/teuchos/cmake/tribits/package_arch/TribitsFindPythonInterp.cmake

# Configure
#
cd ${DAK_BUILD}
cmake \
    -DBUILD_SHARED_LIBS=ON \
    -DBUILD_STATIC_LIBS=OFF \
    -DCMAKE_C_COMPILER=${MPI_HOME}/bin/mpicc \
    -DCMAKE_CXX_COMPILER=${MPI_HOME}/bin/mpicxx \
    -DCMAKE_Fortran_COMPILER=${MPI_HOME}/bin/mpif77 \
    -DENABLE_DAKOTA_DOCS=FALSE \
    -DDAKOTA_INSTALL_DYNAMIC_DEPS=OFF \
    -DTPL_ENABLE_BLAS=ON \
    -DTPL_ENABLE_LAPACK=ON \
    -DBLAS_LIBRARY_DIRS=${ISSM_DIR}/externalpackages/petsc/install/lib \
    -DTPL_BLAS_LIBRARIES="${ISSM_DIR}/externalpackages/petsc/install/lib/libfblas.a;-lgfortran" \
    -DBLAS_LIBRARIES="${ISSM_DIR}/externalpackages/petsc/install/lib/libfblas.a;-lgfortran" \
    -DLAPACK_LIBRARY_DIRS=${ISSM_DIR}/externalpackages/petsc/install/lib \
    -DTPL_LAPACK_LIBRARIES="${ISSM_DIR}/externalpackages/petsc/install/lib/libflapack.a;${ISSM_DIR}/externalpackages/petsc/install/lib/libfblas.a;-lgfortran" \
    -DLAPACK_LIBRARIES="${ISSM_DIR}/externalpackages/petsc/install/lib/libflapack.a;${ISSM_DIR}/externalpackages/petsc/install/lib/libfblas.a;-lgfortran" \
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
