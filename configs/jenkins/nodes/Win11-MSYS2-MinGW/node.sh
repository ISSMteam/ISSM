# Node definitions for Win11-MSYS2-MinGW.
#
# Jenkins ext-package workspaces are siblings of the ISSM workspaces and are
# found by fixed convention: ../<workspace>/externalpackages/<slug>/<variant>/install
# ('dist' = distributable, i.e. statically linked).
# Sourced by ext_driver.sh and project_driver.sh.

EXTDIR_MAIN="${ISSM_DIR}/../Windows-Ext-Pkgs-Main/externalpackages"
EXTDIR_DIST="${ISSM_DIR}/../Windows-Ext-Pkgs-Main-Dist/externalpackages"

# MATLAB installation on this node (MATLAB.app on macOS; directory containing
# bin/matlab otherwise). The version differs between nodes, so it is set here
# rather than in the project configs. Used by project_driver.sh, the project
# configs (--with-matlab-dir), and bin/matlab_license_check.sh. Can be
# overridden by setting MATLAB_PATH in the environment.
MATLAB_PATH="${MATLAB_PATH:-$(cygpath -u $(cygpath -ms "/c/Program Files/MATLAB/R2026b"))}"
