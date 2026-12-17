#!/bin/bash
################################################################################
# Tests whether the MATLAB license on this build node will expire soon. Works on
# Linux, macOS, and Windows (MSYS2/MinGW); the platform is detected
# automatically.
#
# Usage: matlab_license_check.sh <node>
#
#	<node>	Name of this node's directory in configs/jenkins/nodes/ (e.g.,
#			Debian_12-VM) or the path to its node.sh. MATLAB_PATH is taken from
#			node.sh (it differs between nodes). If MATLAB_PATH is already set in
#			the environment, it takes precedence and <node> is not needed.
#
# NOTE:
# - MATLAB_PATH should point to a MATLAB installation (i.e., MATLAB.app on macOS
#	or the directory containing bin/matlab on Linux and Windows).
# - Writes matlab.log to the current directory.
################################################################################

if [ -z "${MATLAB_PATH:-}" ]; then
	if [ $# -ne 1 ]; then
		echo "Usage: $0 <node name or path to node.sh> (or set MATLAB_PATH)" >&2
		exit 1
	fi
	NODE_SH="${1}"
	if [ ! -f "${NODE_SH}" ]; then
		NODE_SH="$(cd "$(dirname "${BASH_SOURCE[0]}")/../nodes" && pwd)/${1}/node.sh"
	fi
	if [ ! -f "${NODE_SH}" ]; then
		echo "Cannot find node definitions for '${1}'" >&2
		exit 1
	fi
	source "${NODE_SH}"
fi

if [[ "$(uname -s)" == MINGW* ]]; then
	WINDOWS=1
	# Convert MATLAB_PATH to Windows format
	MATLAB_PATH=$(cygpath -u $(cygpath -ms "${MATLAB_PATH}"))
else
	WINDOWS=0
fi

# Check if MATLAB exists
if ! [ -d "${MATLAB_PATH}" ]; then
	echo "${MATLAB_PATH} does not point to a MATLAB installation! Please modify MATLAB_PATH in this node's node.sh (configs/jenkins/nodes/<NODE>/node.sh) and try again."
	exit 1
fi

# Start MATLAB
if [ ${WINDOWS} -eq 0 ]; then
	"${MATLAB_PATH}/bin/matlab" -nojvm -nosplash -r "exit;" &> matlab.log
else
	# Redirect output to logfile and suppress output to console
	"${MATLAB_PATH}/bin/matlab" -nodesktop -nosplash -nojvm -r "exit;" -logfile matlab.log &

	# Wait for MATLAB to exit
	#
	# TODO:
	# - Replace by adding -wait option to above calls to matlab?
	#
	sleep 5
	echo "Waiting for MATLAB to exit"
	pid=$(ps -W | grep MATLAB | awk '{print $1}')

	# Time out after $max_time seconds because sometimes multiple MATLAB processes get locked in race condition
	timer=0
	max_time=7200
	while [[ $timer -lt $max_time && -n "${pid}" ]]; do
		pid=$(ps -W | grep MATLAB | awk '{print $1}')
		timer=$((timer + 1))
		sleep 1
	done

	# Check if timer hit $max_time
	if [ $timer -eq $max_time ]; then
		echo "Testing timed out at ${timer} seconds"
		# Kill MATLAB processes
		pid=$(ps -W | grep MATLAB | awk '{print $1}')
		echo "${pid}" | xargs /bin/kill -f
		exit 1
	fi

	# Filter out Windows characters
	cat matlab.log | tr -cd '\11\12\40-\176' > matlab.log2 && mv matlab.log2 matlab.log
fi

# Check log for license expiration message
matlabLicenseExpiring=$(grep -c -E "Your license will expire in" matlab.log)

if [ ${matlabLicenseExpiring} -ne 0 ]; then
	cat matlab.log
	echo "Login to build node to update MATLAB license."
	exit 1
fi
