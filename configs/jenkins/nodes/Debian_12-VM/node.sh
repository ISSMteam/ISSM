# Node definitions for Debian_12-VM.
#
# Jenkins ext-package workspaces are siblings of the ISSM project workspaces
# (i.e., they all live directly in the Jenkins user's workspace directory, one
# level up from ${ISSM_DIR}) and are found by fixed convention:
#
#	${ISSM_DIR}/../<workspace>/externalpackages/<slug>/<variant>/install
#
# so the Jenkins ext projects must be named exactly as below. 'Dist' =
# distributable, i.e., statically linked. Sourced by ext_driver.sh and
# project_driver.sh.

JENKINS_WORKSPACE="/home/jenkins/workspace"
EXTDIR_BASIC="${JENKINS_WORKSPACE}/Debian-Linux-Ext-Basic/externalpackages"
EXTDIR_FULL="${JENKINS_WORKSPACE}/Debian-Linux-Ext-Full/externalpackages"
EXTDIR_DIST="${JENKINS_WORKSPACE}/Debian-Linux-Ext-Dist/externalpackages"
EXTDIR_ADOLC="${JENKINS_WORKSPACE}/Debian-Linux-Ext-ADOL-C/externalpackages"
EXTDIR_CODIPACK="${JENKINS_WORKSPACE}/Debian-Linux-Ext-CoDiPack/externalpackages"
EXTDIR_JAVASCRIPT="${JENKINS_WORKSPACE}/Debian-Linux-Ext-JavaScript/externalpackages"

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
NUMCPUS_INSTALL=4
