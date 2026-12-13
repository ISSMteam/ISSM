#!/bin/bash

################################################################################
# Wrapper script to build, package, (on macOS) send for signing, and transfer
# to the ISSM Web site an ISSM distributable package.
#
# Usage: dist_driver.sh <node> <dist> [option]
#
#	<node>	Name of this node's directory in configs/jenkins/nodes/ (e.g.,
#			Debian_12-VM).
#	<dist>	Name of a settings file in that node's dist/ directory (e.g.,
#			matlab or python-3), which defines the package (PKG), the project
#			used to build it (PROJECT), the platform (PLATFORM), and test
#			options.
#
# Normally, we would put this directly into the project configuration under
# 'Build' -> 'Execute shell', but because it is a bit more involved, it is a
# good idea to version it.
#
# When no failures/errors occur, performs the following:
# - Builds ISSM according to the project configuration.
# - Packages executables and libraries.
# - Runs test suite against package.
# - (macOS) Commits compressed package to repository to be signed by JPL
#	Cybersecurity, which retrieves the signed package and transmits it to the
#	ISSM Web site for distribution (see NOTE below).
# - (Linux, Windows) Transmits package to ISSM Web site for distribution.
#
# Options:
# -b/--skipbuild		Skip ISSM compilation.
# -r/--resign			(macOS only) Skip ISSM compilation and packaging. Use to
#						retrigger signing/notarization if it fails but build and
#						package are valid.
# -s/--skiptests		Skip ISSM compilation and testing during packaging
#						step. Use if packaging fails for some reason but build
#						is valid.
# -t/--transferonly		Transfer package to ISSM Web site only. Use if transfer
#						fails for some reason to skip building, packaging, and
#						signing.
# -u/--unlock			(macOS only) Remove lock file from signed package
#						repository. Use if build is aborted to allow for
#						subsequent fresh build.
#
# Debugging (macOS):
# - Relies on a very tight handshake with project on remote JPL Cybersecurity
#	Jenkins server. Debugging may be performed locally by running,
#
#		packagers/mac/sign-issm-mac-dist.sh
#
#	with "AD_IDENTITY", "AD_USERNAME", and "ASC_PROVIDER" hardcoded to Apple
#	Developer credentials (make sure to also set keychain password in
#	"ALTOOL_PASSWORD") and "PKG" and "VARIANT_REPO_SUBPATH" properly set for
#	the package signing to be tested (should match constants "PKG" and
#	"VARIANT_REPO_SUBPATH" in the node's dist/ settings file).
# - Removing stdout/stderr redirections to null device (> /dev/null 2>&1) can
#	help debug potential SVN issues.
#
# NOTE:
# - Use only *one* of the above options at a time, and make sure it is removed
#	again after a single run.
# - Builds will fail when any of the above options are used on a clean
#	workspace. For example, if 'Source Code Management' -> 'Check-out Strategy'
#	select menu is set to "Always check out a fresh copy".
# - (macOS) Assumes that "ISSM_BINARIES_USER" and "ISSM_BINARIES_PASS" are set
#	up in the 'Bindings' section under a 'Username and password (separated)'
#	binding (requires 'Credentials Binding Plugin') with 'Credentials' select
#	menu set to "jenkins/****** (SVN repository for ISSM binaries)". (The
#	variable names and the credential name are defined in Jenkins and are
#	unchanged so that existing bindings continue to work.)
# - (macOS) Because Mac build nodes are no longer directly connected to UCI
#	network and because remote access requires a VPN connection, we can no
#	longer transfer signed distributables via SSH. For now, there is a cron job
#	running every five minutes under user jenkins on ross.ics.uci.edu that runs
#	/home/jenkins/bin/update-issm-mac-binaries.sh (a script on that server, so
#	it keeps its name), which checks for updated, signed distributables in the
#	ISSM distributions SVN repository (named 'issm-binaries' on the server) and
#	if they are available, copies them to the public directory.
################################################################################

if [ $# -lt 2 ] || [ $# -gt 3 ]; then
	echo "Usage: $0 <node> <dist> [option]" >&2
	exit 1
fi

NODE="${1}"
DIST="${2}"
shift 2

NODE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../nodes/${NODE}" 2>/dev/null && pwd)"
if [ -z "${NODE_DIR}" ] || [ ! -f "${NODE_DIR}/dist/${DIST}" ]; then
	echo "Cannot find configs/jenkins/nodes/${NODE}/dist/${DIST}" >&2
	exit 1
fi

if [ -z "${ISSM_DIR+x}" ]; then
	echo "ISSM_DIR is not set" >&2
	exit 1
fi
cd "${ISSM_DIR}"

## Constants
#
# MATLAB_PATH comes from this node's definitions (the MATLAB version differs
# between nodes)
source "${NODE_DIR}/node.sh"
source "${NODE_DIR}/dist/${DIST}"

COMPRESSED_PKG="${PKG}.tar.gz"
if [ "${PLATFORM}" == "mac" ]; then
	COMPRESSED_PKG="${PKG}.zip"
	SIGNING_REPO_BASE_URL="https://issm.ess.uci.edu/svn/issm-macos-signing"
	SIGNING_REPO_URL="${SIGNING_REPO_BASE_URL}/${VARIANT_REPO_SUBPATH}"
	SIGNED_REPO_COPY="./signed"
	UNSIGNED_REPO_COPY="./unsigned"
	SIGNED_REPO_URL="${SIGNING_REPO_URL}/signed"
	UNSIGNED_REPO_URL="${SIGNING_REPO_URL}/unsigned"
fi

PACKAGERS="./packagers/${PLATFORM}"
PACKAGE_SCRIPT="${PACKAGERS}/package-issm-${PLATFORM}-dist-${API}.sh"

## Environment
#
export COMPRESSED_PKG
export PKG
[ -n "${MATLAB_NROPTIONS+x}" ] && export MATLAB_NROPTIONS
[ -n "${PYTHON_NROPTIONS+x}" ] && export PYTHON_NROPTIONS
[ "${API}" == "matlab" ] && export MATLAB_PATH
if [ "${PLATFORM}" == "mac" ]; then
	export SIGNED_REPO_COPY SIGNED_REPO_URL UNSIGNED_REPO_COPY UNSIGNED_REPO_URL
fi

## Parse options
#
if [ $# -gt 1 ]; then
	echo "Can use only one option at a time"
	exit 1
fi

# NOTE: We could do this with binary switching (i.e. 0011 to sign and transfer,
#		but the following is self-documenting).
#
build=1
package=1
sign=0
transfer=1
[ "${PLATFORM}" == "mac" ] && sign=1

if [ $# -eq 1 ]; then
	case $1 in
		-b|--skipbuild)		build=0;							shift	;;
		-s|--skiptests)		build=0;									;;
		-t|--transferonly)	build=0;	package=0;	sign=0;				;;
		-r|--resign)
			[ "${PLATFORM}" == "mac" ] || { echo "Option $1 is only valid on macOS"; exit 1; }
			build=0; package=0;
			;;
		-u|--unlock)
			[ "${PLATFORM}" == "mac" ] || { echo "Option $1 is only valid on macOS"; exit 1; }
			build=0; package=0; transfer=0;
			;;
		*) echo "Unknown parameter passed: $1"; exit 1 					;;
	esac
fi

# Build
if [ ${build} -eq 1 ]; then
	./configs/jenkins/project_driver.sh "${NODE_DIR}/projects/${PROJECT}"

	if [ $? -ne 0 ]; then
		echo "Failure while compiling"
		exit 1
	fi
fi

# Package
if [ ${package} -eq 1 ]; then
	bash "${PACKAGE_SCRIPT}" $1

	if [ $? -ne 0 ]; then
		echo "Failure during packaging"
		exit 1
	fi

	shift # Clear $1 so that it is not passed to commit_for_signing script
fi

# Commit for signing (macOS)
if [ ${sign} -eq 1 ]; then
	bash "${PACKAGERS}/commit_for_signing-issm-mac-dist.sh" $1

	if [ $? -ne 0 ]; then
		echo "Failure while committing package for signing"
		exit 1
	fi
fi

# Transfer distributable package to ISSM Web site (Linux, Windows). On macOS,
# signed distributables are copied to the public directory by a cron job (see
# NOTE above).
if [ ${transfer} -eq 1 ] && [ "${PLATFORM}" != "mac" ]; then
	bash "${PACKAGERS}/transfer-issm-${PLATFORM}-dist.sh"

	if [ $? -ne 0 ]; then
		echo "Failure while transferring package"
		exit 1
	fi
fi
