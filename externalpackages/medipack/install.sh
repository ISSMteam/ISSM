#!/bin/bash
set -eu

PREFIX="${PREFIX:-${ISSM_DIR}/externalpackages/medipack/install}" # Set to location where external package should be installed

#Some cleanup
rm -rf ${PREFIX}

#Download development version
git clone https://github.com/SciCompKL/MeDiPack.git ${PREFIX}
