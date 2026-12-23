#!/bin/bash
set -e


# TODO:
# - Add support for,
#   - MUMPS
#   - PETSc
# 
# See Also:
# - configs/4/static/CMakeLists.txt
# - http://gmsh.info/doc/texinfo/gmsh.html#Compiling-the-source-code
#
# NOTE: Currently downloading master development branch to overcome the issue 
# described here: https://gitlab.onelab.info/gmsh/gmsh/-/issues/3158. Revert 
# changes once version 4.13.2 has been released.
#

## Constants
#
VER="4.12.2"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/gmsh/install}" # Set to location where external package should be installed

# Environment
#
# NOTE:
# - CMake' FindMPI fails its test compile when the plain Apple compiler is 
#   used, so MPI is reported as not found (even with -DENABLE_MPI=1). Using the
#   MPI compiler wrappers makes it pass. This also matters because HDF5 2.x
#   installs CMake package files that require MPI (parallel build).
#
export CC=mpicc
export CXX=mpicxx
export CXXFLAGS="${CXXFLAGS} -w"

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Download source
#$ISSM_DIR/scripts/DownloadExternalPackage.sh "https://gmsh.info/src/gmsh-${VER}-source.tgz" "gmsh-${VER}-source.tgz"
$ISSM_DIR/scripts/DownloadExternalPackage.sh https://github.com/gmsh-project/gmsh/archive/refs/tags/gmsh_${VER//./_}.tar.gz "gmsh-${VER}-source.tgz" # Read-only mirror of the official Gmsh Git repository hosted on https://gitlab.onelab.info/gmsh/gmsh.git

# Unpack source
tar -xvzf gmsh-${VER}-source.tgz

# Move source to 'src' directory
#mv gmsh-${VER}-source/* src
#rm -rf gmsh-${VER}-source
mv gmsh-gmsh_${VER//./_}/* src
rm -rf gmsh-gmsh_${VER//./_}

# Apply patches
patch src/CMakeLists.txt < configs/${VER}/static/CMakeLists.txt.patch
patch src/CMakeLists.txt < configs/${VER}/static/mac/CMakeLists.txt.patch

# Configure
#
# NOTE:
# - Option -DENABLE_FLTK=0 is used because we do not need GUI.
# - Option -DENABLE_MPEG_ENCODE=0 is used because we do not need to record MPEG 
#   movies.
# - Option -DENABLE_OCC=0 is used because we do not need CAD kernel and are not 
#   importing STEP/IGES files.
# - Option -DENABLE_TOUCHBAR=0 is used because we do not have GUI, therefore we 
#   do not need to support Apple Touch bar (does not affect compilation on 
#   Linux).
#
cd src
cmake \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DENABLE_BUILD_LIB=1 \
    -DBLAS_LAPACK_LIBRARIES="-llapack -lblas ${LIBGFORTRAN_STATIC} ${LIBQUADMATH_STATIC} ${LIBGCC_STATIC}" \
    -DENABLE_BLAS_LAPACK=1 \
    -DENABLE_EIGEN=0 \
    -DENABLE_FLTK=0 \
    -DENABLE_MPEG_ENCODE=0 \
    -DENABLE_MPI=1 \
    -DENABLE_OCC=0 \
    -DENABLE_TOUCHBAR=0 \
    -DMETIS_ROOT="${METIS_ROOT}"

# Compile and install
if [ $# -eq 0 ]; then
    make
    make install
else
    make -j $1
    make -j $1 install
fi
