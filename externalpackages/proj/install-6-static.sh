#!/bin/bash
set -eu


# Constants
#
VER="6.3.2"

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/proj/install}" # Set to location where external package should be installed

## Environment
#
export CC=mpicc
export CXX=mpicxx

# NOTE: On macOS, SQLite3 should be installed by default, but PROJ currently
# requires,
#
#	SQLITE3_LIBS="-lsqlite3".
#
# On Ubuntu Linux, install the SQLite3 binary, libraries and headers with,
#
#	apt-get install sqlite3 libsqlite3-dev
#
# NOTE:
# - To link SQLite3 statically (so the distributable does not depend on
#	MacPorts), -lsqlite3 is resolved against a directory that contains only the
#	static library. Passing the path to libsqlite3.a directly does not work:
#	libtool treats it as a convenience library and packs it into libproj.a as
#	an archive member, which produces an unusable libproj.a.
#
SQLITE3_STATIC_DIR="${PWD}/sqlite3-static"
rm -rf ${SQLITE3_STATIC_DIR}
mkdir -p ${SQLITE3_STATIC_DIR}
ln -s /opt/local/lib/libsqlite3.a ${SQLITE3_STATIC_DIR}/libsqlite3.a
export SQLITE3_LIBS="-L${SQLITE3_STATIC_DIR} -lsqlite3"

# Cleanup
rm -rf ${PREFIX} src
mkdir -p ${PREFIX} src

# Download source
$ISSM_DIR/scripts/DownloadExternalPackage.sh "https://download.osgeo.org/proj/proj-${VER}.tar.gz" "proj-${VER}.tar.gz"

# Unpack source
tar -zxvf proj-${VER}.tar.gz

# Move source into 'src' directory
mv proj-${VER}/* src
rm -rf proj-${VER}

# Configure
cd src
./configure \
	--prefix="${PREFIX}" \
	--disable-dependency-tracking \
	--enable-fast-install \
	--disable-shared \
	--disable-tiff

# Compile and install
if [ $# -eq 0 ]; then
	make
	make install
else
	make -j $1
	make -j $1 install
fi
