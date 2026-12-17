#!/bin/bash
################################################################################
# This script manages installation of ISSM on a given Jenkins node using a
# configuration file passed as the only argument. This file also contains
# details about which nightly run tests should be executed after the build has
# been completed. Finally, results of the build and tests are emailed to the
# members of the ISSM development team.
#
# NOTE:
# - Variable OS is set in environment by running 
#	`source $ISSM_DIR/etc/environment.sh`.
#
# TODO:
# - Investigate refactoring parsing of list of changed files
################################################################################

# Override certain aliases
alias grep=$(which grep)

echo "Cleaning up execution directory"
rm -rf ${ISSM_DIR}/execution/*
rm -rf ${ISSM_DIR}/nightlylog
mkdir ${ISSM_DIR}/nightlylog

# JUnit reports (published by Jenkins). Remove reports from any previous build
# so that stale results are not picked up if this build fails early.
JUNIT_DIR="${ISSM_DIR}/test/JUnit"
mkdir -p ${JUNIT_DIR}
rm -f ${JUNIT_DIR}/*.xml

# Get configuration
# Source config file {{{
if [ $# -ne 1 ]; then
	#no config file specified: exit
	echo "No config file specified. Exiting..." >&2 # Error message to stderr.
	exit 1
fi
if [ ! -f "${1}" ]; then
	echo "File ${1} not found!" >&2 # Error message to stderr.
	exit 1
fi

# Initialize test suite variables (to avoid "-eq: unary operator expected")
MATLAB_TEST=0
PYTHON_TEST=0
JAVASCRIPT_TEST=0
EXAMPLES_TEST=0

# Initialize resource variables (to avoid "i<=: syntax error: operand expected" in for loops)
NUMCPUS_INSTALL=1
NUMCPUS_RUN=1

# Source node definitions (locations of external package workspaces), then the
# configuration script
CONFIG_DIR="$(cd "$(dirname "${1}")" && pwd)"
source "${CONFIG_DIR}/../node.sh"
source $1;
# }}}

if [[ ${EXAMPLES_TEST} -eq 1 && ${MATLAB_TEST}+${PYTHON_TEST}+${JAVASCRIPT_TEST} -ne 0 ]]; then
	echo "When running examples tests, set *only* EXAMPLES_TEST=1"
	exit 1
fi

# Install ISSM
# Determining installation type depending on last changes to repository {{{
echo "======================================================";
echo "             Determining installation type            "
echo "======================================================";
if [ -f ${ISSM_DIR}/.PREV_COMMIT ]; then
	# Fetch main branch from remote origin (this does not affect local files 
	# like `git pull` would)
	git fetch --quiet origin main

	# Retrieve previous commit SHA
	PREV_COMMIT=$(cat ${ISSM_DIR}/.PREV_COMMIT)

	# Get list of changed files
	CHANGES=$(git diff --name-only ${PREV_COMMIT} FETCH_HEAD)

	if [ ! "${CHANGES}" == "" ]; then
		# Print list of changed files
		echo "   "
		echo "List of changed files"
		echo "---------------------"
		echo "${CHANGES}"
		echo "   "
	fi

	# External packages are built by separate Jenkins ext jobs (see ext_driver.sh).
	# Whether any of the ones we use have been rebuilt is determined below,
	# once they have been resolved.

	# If the Makefile or m4 directory were changed in any way or if certain
	# binary files from a previous compilation do not exist, reconfigure
	if [ ! -z "$(echo ${CHANGES}| grep -e "Makefile.am" -e "m4" )" ] ||
		[ ! -f "${ISSM_DIR}/bin/issm.exe" ] && [ ! -f "${ISSM_DIR}/bin/issm-bin.js" ]; then
		echo "-- checking for reconfiguration... yes"
		ISSM_RECONFIGURE="yes"
	else
		echo "-- checking for reconfiguration... no"
		ISSM_RECONFIGURE="no"
	fi

	# If source files were changed in any way, recompile
	if [ ! -z "$(echo ${CHANGES} | grep -e "\.cpp" -e "\.h" )" ] ||
		[ "$ISSM_RECONFIGURE" == "yes" ]; then
		echo "-- checking for recompilation... yes"
		ISSM_COMPILATION="yes"
	else
		echo "-- checking for recompilation... no"
		ISSM_COMPILATION="no"
	fi
else
	echo "Fresh copy of repository; building everything"
	echo "-- checking for reconfiguration... yes"
	echo "-- checking for recompilation... yes"
	ISSM_RECONFIGURE="yes"
	ISSM_COMPILATION="yes"
fi

# Write out hidden file containing this commit's SHA
git rev-parse HEAD > ${ISSM_DIR}/.PREV_COMMIT

# }}}

## External Packages
#
# External packages are *not* built here; they are built once per node by the
# ext jobs (see configs/jenkins/ext_driver.sh and nodes/<NODE>/ext/). Here we only
# resolve the ones this configuration requires from the workspaces in
# ISSM_EXT_ROOTS and fail early if any is missing. ISSM_EXT_REQUIRED is a
# list of "<slug> <variant>" pairs; for each, the resolved location is exported
# as EXT_<SLUG> for use in ISSM_CONFIG.

export ISSM_EXT_ROOTS
EXT_REQUIRED=$(echo "${ISSM_EXT_REQUIRED}" | sed -e 's/#.*//' | awk 'NF')
while read -r PACKAGENAME PACKAGEVARIANT; do
	export EXT_VARIANT_$(echo ${PACKAGENAME} | tr 'a-z-' 'A-Z_')="${PACKAGEVARIANT}"
done <<< "${EXT_REQUIRED}"
source ${ISSM_DIR}/etc/environment.sh
source ${CONFIG_DIR}/../../../lib/ext.sh

EXTERNAL_TEST_FILE="${JUNIT_DIR}/external.xml"
NUMPACKAGES=$(echo "${EXT_REQUIRED}" | wc -l | tr -d ' ')
echo "<testsuite tests=\"${NUMPACKAGES}\">" > ${EXTERNAL_TEST_FILE}

EXTERNALPACKAGES_FAILED=0
while read -r PACKAGENAME PACKAGEVARIANT; do
	EXT_DIR=$(ext_root ${PACKAGENAME})
	if [ -d "${EXT_DIR}" ]; then
		echo "-- external package ${PACKAGENAME} (${PACKAGEVARIANT}): ${EXT_DIR}"
		echo "<testcase classname=\"externalpackages\" name=\"${PACKAGENAME}\"/>" >> ${EXTERNAL_TEST_FILE}
	else
		echo "ERROR: external package ${PACKAGENAME} (variant '${PACKAGEVARIANT}') not found in: ${ISSM_EXT_ROOTS}" >&2
		echo "<testcase classname=\"externalpackages\" name=\"${PACKAGENAME}\"><failure message=\"not found\">Not found in ${ISSM_EXT_ROOTS}. Run the external packages build for this node.</failure></testcase>" >> ${EXTERNAL_TEST_FILE}
		EXTERNALPACKAGES_FAILED=1
	fi
	export EXT_$(echo ${PACKAGENAME} | tr 'a-z-' 'A-Z_')="${EXT_DIR}"
done <<< "${EXT_REQUIRED}"
echo '</testsuite>' >> ${EXTERNAL_TEST_FILE}
if [ ${EXTERNALPACKAGES_FAILED} -ne 0 ]; then
	exit 1
fi

# If any of the external packages we use were rebuilt (or switched) since the
# last ISSM build, we need to reconfigure and recompile ISSM
EXT_STATE="$(ext_state $(echo ${EXT_REQUIRED}))"
if [ "${EXT_STATE}" != "$(cat ${ISSM_DIR}/.EXT_STATE 2>/dev/null)" ]; then
	echo "-- checking for changed externalpackages... yes"
	ISSM_RECONFIGURE="yes"
	ISSM_COMPILATION="yes"
else
	echo "-- checking for changed externalpackages... no"
fi
echo "${EXT_STATE}" > ${ISSM_DIR}/.EXT_STATE

# Source here to include any newly-installed external packages on the path
source ${ISSM_DIR}/etc/environment.sh

if [ "${OS}" == CYGWIN* ]; then
	echo " == WINDOWS ENVIRONMENT DETECTED =="
	source ${ISSM_DIR}/externalpackages/windows/windows_environment.sh
fi

# Set CXX/CC flags for JS runs after external packages to avoid conflicts 
# during their compilation
#
# TODO:
# - Check a different boolean variable as compiling for JavaScript should be
#	independent from running JavaScript tests (one should be able to do the
#	former without having to do the latter).
# - Revisit environment variables (especially EMCC_CFLAGS) once support for
#	Fortran has been accomplished.
#
CXX_PREVIOUS=${CXX}
CC_PREVIOUS=${CC}
if [ ${JAVASCRIPT_TEST} -eq 1 ]; then
	export CC=emcc
	export CXX=em++
	export AR=emar
	export RANLIB=emranlib
	#export EMCC_DEBUG=1 # Uncomment to enable debugging
	export EMCC_CFLAGS="-sERROR_ON_UNDEFINED_SYMBOLS=0" # Required after v1.38.14 to avoid undefined symbol warnings from our Fortran object files being treated as errors
	source ${EMSCRIPTEN_ROOT}/emsdk_env.sh
fi

# }}}
# ISSM compilation yes/no (ISSM_COMPILATION) {{{
if [ "${ISSM_COMPILATION}" == "yes" ]; then
	cd ${ISSM_DIR}
	if [ "${ISSM_RECONFIGURE}" == "yes" ]; then
		echo "======================================================";
		echo "             Cleaning up and reconfiguring            "
		echo "======================================================";
		make uninstall
		make distclean
		./scripts/automakererun.sh
		if [ $? -ne 0 ]; then
			echo "autoreconf failed!"
			exit 1
		fi
		eval "./configure ${ISSM_CONFIG}"
		if [ $? -ne 0 ]; then
			echo "ISSM configuration failed (see options below)"
			echo ${ISSM_CONFIG}
			echo "ISSM configuration failed!"
			exit 1
		fi
	fi

	# Compile and install ISSM
	echo "======================================================"
	echo "                    Compiling ISSM                    "
	echo "======================================================"
	if [ ${NUMCPUS_INSTALL} -gt 1 ]; then
		echo "Making with ${NUMCPUS_INSTALL} CPUs"

		# To debug compilation/linking, add 'V=1' option to the call to make
		#make -j ${NUMCPUS_INSTALL} V=1
		make -j ${NUMCPUS_INSTALL}
	else
		#make V=1
		make
	fi
	if [ $? -ne 0 ] && [ ${NUMCPUS_INSTALL} -gt 1 ]; then
		echo " "
		echo "Compilation failed, trying to compile with only one thread"
		echo " "
		make
	fi
	if [ $? -ne 0 ]; then
		echo "ISSM_COMPILATION failed!"
		exit 1
	fi
	make install
elif [ "${ISSM_COMPILATION}" == "no" ]; then
	echo "Skipping ISSM compilation"
else
	echo "ISSM_COMPILATION supported values are: yes and no. Exiting..." >&2 # Redirect error messages to stderr
	exit 1
fi
# }}}

# Restore CC/CXX to their previous values
export CC=${CC_PREVIOUS}
export CXX=${CXX_PREVIOUS}

# MATLAB tests {{{
if [ ${MATLAB_TEST} -eq 1 ]; then
	MINGW=0
	if [[ $(uname -s) == MINGW* ]]; then
		MINGW=1
		if [ -z "${ISSM_DIR_WIN+x}" ]; then
			export ISSM_DIR_WIN=$(cygpath -ms "${ISSM_DIR}")
		fi
	fi

	# Launch all tests on different CPUs
	for (( i=1;i<=${NUMCPUS_RUN};i++ )); do
		# Launch MATLAB and the nightly run script
		cat > ${ISSM_DIR}/nightlylog/matlab_run$i.m << EOF
warning off %necessary to avoid a log of several Go for parallel runs
try,
	$(if [ "${MATLAB_NROPTIONS}" = "" ]; then
		echo "runme('output','nightly','rank',${i},'numprocs',${NUMCPUS_RUN});"
	else
		echo "runme(${MATLAB_NROPTIONS},'output','nightly','rank',${i},'numprocs',${NUMCPUS_RUN});"
	fi)
catch me,
	%An error occured, get report and exit
	message=getReport(me)
	directory=strsplit(pwd,'/');
	fid=fopen([issmdir '/nightlylog/matlaberror.log'], 'at');
	fprintf(fid,'\nMatlab error occured in: %s\n\n',directory{end});
	fprintf(fid,'%s',message);
	fclose(fid);
end
disp('MATLABEXITEDCORRECTLY');
exit
EOF
		cd ${ISSM_DIR}/test/NightlyRun

		# NOTE: We redirect all output to logfile in order to catch certain errors. For some reason, this does not work under Windows: the logfile option must be used and process must be run in background
		if [[ ${MINGW} -eq 1 ]]; then
			$MATLAB_PATH/bin/matlab -nodesktop -nosplash -nojvm -r "addpath ${ISSM_DIR_WIN}/src/m/dev; devpath; addpath ${ISSM_DIR_WIN}/nightlylog; matlab_run$i" -logfile ${ISSM_DIR_WIN}/nightlylog/matlab_log$i.log &
		else
			$MATLAB_PATH/bin/matlab -nodisplay -nosplash -r "addpath ${ISSM_DIR}/src/m/dev; devpath; addpath ${ISSM_DIR}/nightlylog; matlab_run$i" &> ${ISSM_DIR}/nightlylog/matlab_log$i.log &
		fi
	done

	# Wait for MATLAB to exit
	#
	# TODO:
	# - Replace by adding -wait option to above calls to MATLAB?
	#
	if [[ ${MINGW} -eq 1 ]]; then
		sleep 5;
		echo "Waiting for MATLAB to exit"
		pid=$(ps -W | grep MATLAB | awk '{print $1}')
		echo '-----------------------------'
		echo "pid: ${pid}"
		echo '-----------------------------'

		# Time out after $max_time seconds because sometimes multiple MATLAB processes get locked in race condition
		timer=0
		max_time=7200
		while [[ ${timer} -lt ${max_time} && -n "${pid}" ]]; do
			pid=$(ps -W | grep MATLAB | awk '{print $1}')
			timer=$((timer + 1))
			sleep 1;
		done

		# Check if timer hit $max_time
		if [ ${timer} -eq ${max_time} ]; then
			echo "Testing timed out at ${timer} seconds"
			# Kill MATLAB processes
			pid=$(ps -W | grep MATLAB | awk '{print $1}')
			echo "${pid}" | xargs /bin/kill -f
			exit 1
		fi
	else
		wait
	fi

	# Concatenate logs
	cd ${ISSM_DIR}/nightlylog

	if [ -f matlab_log.log ]; then
		rm matlab_log.log
	fi

	for job in `jobs -p`; do
		#echo "Waiting on: ${job}" # Commented out because it really has nothing to do with MATLAB processes
		wait ${job}
	done

	for (( i=1;i<=${NUMCPUS_RUN};i++ )); do
		cat matlab_log$i.log >> matlab_log.log
	done

	# Filter out Windows characters
	cat matlab_log.log | tr -cd '\11\12\40-\176' > matlab_log.log2 && mv matlab_log.log2 matlab_log.log
fi
# }}}

# Python tests # {{{
#
# TODO: Figure out why "Running Python test for Rank $i" is printed twice for each CPU
#
if [ ${PYTHON_TEST} -eq 1 ]; then
	# Launch all tests on different CPUs
	if [ -z ${PYTHONPATH} ]; then
		export PYTHONPATH="${ISSM_DIR}/src/m/dev"
	else
		export PYTHONPATH="${ISSM_DIR}/src/m/dev:${PYTHONPATH}"
	fi
	export PYTHONSTARTUP="${ISSM_DIR}/src/m/dev/devpath.py"
	export PYTHONUNBUFFERED=1 # We don't want Python to buffer otherwise issm.exe output is not captured
	for (( i=1;i<=${NUMCPUS_RUN};i++ ))
	do
		cd ${ISSM_DIR}/test/NightlyRun
		echo "--------------Running Python test for Rank ${i}--------------"
		./runme.py --output=nightly --rank=$i --numprocs=${NUMCPUS_RUN} ${PYTHON_NROPTIONS} &> ${ISSM_DIR}/nightlylog/python_log${i}.log &
		echo "--------------Running Python test for Rank ${i}--------------"
	done

	# Concatenate logs
	cd ${ISSM_DIR}/nightlylog
	if [ -f python_log.log ]; then
		rm python_log.log
	fi

	for job in `jobs -p`
	do
		echo "Waiting on: ${job}"
		wait ${job}
	done

	for (( i=1;i<=${NUMCPUS_RUN};i++ ))
	do
		echo "This is the concatenation phase for rank: python_log${i}.log"
		cat python_log${i}.log >> python_log.log
	done
fi
# }}}

# Clean up ADOL-C tape files.
rm -f ${ISSM_DIR}/execution/*/ADOLC-*

# Examples Tests # {{{
if [ ${EXAMPLES_TEST} -eq 1 ]; then
	export MATLAB_PATH

	# Download examples datasets if they are not already present
	if [[ -z $(ls -A1q ${ISSM_DIR}/examples/Data | grep -vw -E "download.sh") ]]; then
		${ISSM_DIR}/scripts/DownloadExamplesDatasets.sh
	fi

	${ISSM_DIR}/configs/jenkins/bin/run_examples_tests.sh
fi
# }}}

# Process logs to be JUnit compatible # {{{
# NOTE: In-place edits use perl because 'sed -i' differs between GNU (Linux, Windows)
#	and BSD (macOS) sed; on macOS, 'sed -i -E ...' treats '-E' as a backup suffix
#	(leaving 'file-E') and does not enable extended regular expressions.
cd ${ISSM_DIR}/nightlylog
source ${EXT_SHELL2JUNIT}/bin/sh2ju.sh
juDIR="${JUNIT_DIR}" # sh2ju writes to ./results by default
rmdir results 2>/dev/null # Remove the (empty) directory sh2ju just created in nightlylog
juLogClean

if [ ${MATLAB_TEST} -eq 1 ]; then
	# Strip ANSI color codes
	perl -pi -e 's/\x1B\[[0-9;]*[[:alpha:]]//g' matlab_log.log

	# Number tests
	numtests=`cat matlab_log.log | grep "\-\-\-\-\-\-\-\-starting" | wc -l`
	testlist=`cat matlab_log.log | grep "\-\-\-\-\-\-\-\-starting" | sed 's/----------------starting://g' | sed 's/-//g'`

	# NOTE: Matching pattern is "----------------starting:<TEST_NUM>-". Note trailing hyphen, which guards against greedy matching of, for example, "2010" when searching for "201".
	for i in `echo ${testlist}`; do
		juLog -test=MATLAB-$i -name=Error -error=ERROR awk "/starting:${i}-/{flag=1;next}/finished:${i}-/{flag=0} flag{print}" matlab_log.log
		juLog -test=MATLAB-$i -name=Failure -error=FAILURE awk "/starting:${i}-/{flag=1;next}/finished:${i}-/{flag=0} flag{print}" matlab_log.log
	done

	# Check that MATLAB did not exit in error
	matlabExitedInError=`grep -E "Activation cannot proceed|Error in|Illegal|Invalid MEX-file|Warning: Name is nonexistent or not a directory" matlab_log.log | wc -l`

	if [ ${matlabExitedInError} -ne 0 ]; then
		echo "----------MATLAB exited in error!----------"
		cat matlab_log.log
		echo "-----------End of matlab_log.log-----------"

		# Clean up execution directory
		rm -rf ${ISSM_DIR}/execution/*

		exit 1
	fi
fi

if [ ${PYTHON_TEST} -eq 1 ]; then
	# Strip ANSI color codes
	perl -pi -e 's/\x1B\[[0-9;]*[[:alpha:]]//g' python_log.log

	# Number tests
	numtests=`cat python_log.log | grep "\-\-\-\-\-\-\-\-starting" | wc -l`
	testlist=`cat python_log.log | grep "\-\-\-\-\-\-\-\-starting" | sed 's/----------------starting://g' | sed 's/-//g'`

	# NOTE: Matching pattern is "----------------starting:<TEST_NUM>-". Note trailing hyphen, which guards against greedy matching of, for example, "2010" when searching for "201".
	for i in `echo ${testlist}`; do
		juLog -test=PYTHON-$i -name=Error -error=ERROR awk "/starting:${i}-/{flag=1;next}/finished:${i}-/{flag=0} flag{print}" python_log.log
		juLog -test=PYTHON-$i -name=Failure -error=FAILURE awk "/starting:${i}-/{flag=1;next}/finished:${i}-/{flag=0} flag{print}" python_log.log
	done

	# Check that Python did not exit in error
	pythonExitedInError=`grep -c -E "Error|No such file or directory|Permission denied|Standard exception|Traceback|bad interpreter|syntax error|error:" python_log.log`

	if [ ${pythonExitedInError} -ne 0 ]; then
		echo "----------Python exited in error!----------"
		cat python_log.log
		echo "-----------End of python_log.log-----------"

		# Clean up execution directory
		rm -rf ${ISSM_DIR}/execution/*

		exit 1
	fi
fi

if [ ${EXAMPLES_TEST} -eq 1 ]; then
	# Strip ANSI color codes
	perl -pi -e 's/\x1B\[[0-9;]*[[:alpha:]]//g' matlab_log_examples.log

	# Inexplicably, there are backspace characters in the error output; remove them
	perl -pi -e 's/\x08//g' matlab_log_examples.log

	numtests=`cat matlab_log_examples.log | grep "starting: " | wc -l`
	testlist=`cat matlab_log_examples.log | grep "starting: " | sed 's/starting: //'`

	for i in `echo ${testlist}`; do
		juLog -test=Example-$i -name=Error -error=ERROR awk "/^starting: ${i}$/{flag=1;next}/^finished: ${i}$/{flag=0} flag{print}" matlab_log_examples.log
		juLog -test=Example-$i -name=Failure -error=FAILURE awk "/^starting: ${i}$/{flag=1;next}/^finished: ${i}$/{flag=0} flag{print}" matlab_log_examples.log
	done

	# Check that MATLAB did not exit in error
	matlabExitedInError=`grep -E "Activation cannot proceed|Error in|Illegal|Invalid MEX-file|Warning: Name is nonexistent or not a directory" matlab_log_examples.log | wc -l`

	if [ ${matlabExitedInError} -ne 0 ]; then
		echo "----------MATLAB exited in error!----------"
		cat matlab_log_examples.log
		echo "-----------End of matlab_log.log-----------"

		# Clean up execution directory
		rm -rf ${ISSM_DIR}/execution/*

		exit 1
	fi
fi

# sh2ju.sh (third-party) edits its reports with 'sed -i -e', which on macOS
# leaves a backup named 'TEST-<suite>.xml-e' next to each report. Remove them so
# that only reports remain in the JUnit directory.
rm -f ${JUNIT_DIR}/*.xml-e

# Clean up execution directory
rm -rf ${ISSM_DIR}/execution/*
# }}}
