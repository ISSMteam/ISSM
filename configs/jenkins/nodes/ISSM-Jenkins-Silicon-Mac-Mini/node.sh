# Node definitions for ISSM-Jenkins-Silicon-Mac-Mini.
#
# Jenkins external package projects are siblings of the ISSM build projects and 
# are found by fixed convention:
#
#	${JENKINS_WORKSPACE}/<PROJECT>/externalpackages/<SLUG>/<VARIANT>/install
#
# so the Jenkins ext projects must be named exactly as below.
#
# 'Dist' = distributable, i.e., statically linked.
#
# This files is sourced by ext_driver.sh and project_driver.sh.
#

# Paths to required libraries.
LIBGFORTRAN_ROOT="/opt/local/lib/gcc15"

export LIBGCC_ROOT="${LIBGFORTRAN_ROOT}/gcc/aarch64-apple-darwin27/15.3.0"
export LIBGFORTRAN_STATIC="${LIBGFORTRAN_ROOT}/libgfortran.a"
export LIBQUADMATH_STATIC="${LIBGFORTRAN_ROOT}/libquadmath.a"
export LIBGCC_STATIC="${LIBGCC_ROOT}/libgcc.a"

JENKINS_WORKSPACE="/Users/jenkins/workspace"
EXTDIR_BASIC="${JENKINS_WORKSPACE}/macOS-Silicon-Ext-Basic/externalpackages"
EXTDIR_FULL="${JENKINS_WORKSPACE}/macOS-Silicon-Ext-Full/externalpackages"
EXTDIR_DIST="${JENKINS_WORKSPACE}/macOS-Silicon-Ext-Dist/externalpackages"
EXTDIR_JAVASCRIPT="${JENKINS_WORKSPACE}/macOS-Silicon-Ext-JavaScript/externalpackages"

# MATLAB installation on this node (MATLAB.app on macOS; directory containing
# bin/matlab otherwise). The version differs between nodes, so it is set here
# rather than in the project configs. Used by project_driver.sh, the project
# configs (--with-matlab-dir), and bin/matlab_license_check.sh. Can be
# overridden by setting MATLAB_PATH in the environment.
MATLAB_PATH="${MATLAB_PATH:-/Applications/MATLAB_R2023b.app}"

# Number of CPUs passed to external package install scripts (and used for the
# ISSM build unless a project config sets its own NUMCPUS_INSTALL). This only
# affects parallelism *within* a package; ext_driver.sh always installs the
# packages in an ext list one at a time, in order.
NUMCPUS_INSTALL=4
