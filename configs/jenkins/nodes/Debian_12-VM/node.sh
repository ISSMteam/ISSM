# Node definitions for Debian_12-VM.
#
# Jenkins ext-package workspaces are siblings of the ISSM workspaces and are
# found by fixed convention: ../<workspace>/externalpackages/<slug>/<variant>/install
# ('dist' = distributable, i.e. statically linked).
# Sourced by ext_driver.sh and project_driver.sh.

EXTDIR_MAIN="${ISSM_DIR}/../Debian-Linux-Ext-Pkgs-Main/externalpackages"
EXTDIR_DIST="${ISSM_DIR}/../Debian-Linux-Ext-Pkgs-Main-Dist/externalpackages"
EXTDIR_ADOLC="${ISSM_DIR}/../Debian-Linux-Ext-Pkgs-ADOL-C/externalpackages"
EXTDIR_CODIPACK="${ISSM_DIR}/../Debian-Linux-Ext-Pkgs-CoDiPack/externalpackages"
EXTDIR_JAVASCRIPT="${ISSM_DIR}/../Debian-Linux-Ext-Pkgs-JavaScript/externalpackages"

# MATLAB installation on this node (MATLAB.app on macOS; directory containing
# bin/matlab otherwise). The version differs between nodes, so it is set here
# rather than in the project configs. Used by project_driver.sh, the project
# configs (--with-matlab-dir), and bin/matlab_license_check.sh. Can be
# overridden by setting MATLAB_PATH in the environment.
MATLAB_PATH="${MATLAB_PATH:-/usr/local/MATLAB/R2023b}"

# Number of CPUs passed to external package install scripts (and used for the
# ISSM build unless a project config sets its own NUMCPUS_INSTALL). This only
# affects parallelism *within* a package; ext_driver.sh always installs the
# packages in an ext list one at a time, in order.
NUMCPUS_INSTALL=8
