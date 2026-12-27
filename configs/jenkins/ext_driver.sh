#!/bin/bash
################################################################################
# Builds the external packages listed in an ext list (see
# configs/jenkins/nodes/<NODE>/ext/) into this workspace:
#
#	${ISSM_DIR}/externalpackages/<slug>/<variant>/install
#
# Each line of the ext list gives a package, its variant, and the install script
# (and therefore version) to use. A package is (re)built only if its
# stamp, ${ISSM_DIR}/externalpackages/<slug>/<variant>/.installer-<N>, does
# not match the script currently registered; i.e. when it has never been built,
# when a previous build failed, or when its install script in the list changed.
#
# Usage: ext_driver.sh <ext list>
#
# Environment:
#	EXT_DRYRUN=1	print what would be done without building anything
################################################################################

if [ $# -ne 1 ] || [ ! -f "${1}" ]; then
	echo "Usage: $0 <ext list>" >&2
	exit 1
fi
if [ -z "${ISSM_DIR+x}" ]; then
	echo "ISSM_DIR is not set" >&2
	exit 1
fi

EXT_LIST="$(cd "$(dirname "${1}")" && pwd)/$(basename "${1}")"
NUMCPUS_INSTALL=1 # Default; overridden by node.sh

# Node definitions (workspace names), then the list itself
source "$(dirname "${EXT_LIST}")/../node.sh"
EXT_LAYERS=""
source "${EXT_LIST}"

if [[ "$(uname -s)" == MINGW* ]] && [ -z "${ISSM_DIR_WIN+x}" ]; then
	export ISSM_DIR_WIN=$(cygpath -ms "${ISSM_DIR}")
fi

export ISSM_EXT_DIR="${ISSM_DIR}/externalpackages"
export ISSM_EXT_ROOTS="${ISSM_EXT_DIR} ${EXT_LAYERS}"

# Pin each package in this list to the variant(s) it is built as, so that the
# environment only exposes packages of this list that have actually been built,
# and never a package of the same name from a lower-priority workspace.
# ISSM_EXT_ROOTS is ordered highest priority first (this workspace, then Full,
# then Basic). Without this pin, while one package builds, every package of the
# list that has not been built yet resolves to its 'standard' install in
# another workspace (e.g., Ext-Full), and auto-detecting build systems (CMake
# find_package, configure) link against it or record its path. A package listed
# with more than one variant resolves to its '*-python' variant first only while
# a '*-python' variant is being built (e.g., 'dist-python dist'); otherwise the
# non-python variants come first (see pin_variants below). Packages that are
# NOT in this list (build tools, data) still fall back to lower-priority
# workspaces.
# pin_variants <variant being built>
#
# A package listed with both a '*-python' variant and others resolves to the
# '*-python' variant first only when the variant being built is itself
# '*-python' (e.g., building 'gdal python'). Otherwise, the non-python variants
# come first so that, for example, GMT is built against the standard GDAL
# rather than the one that only exists to compile the Python wrappers. The
# python variant stays as a trailing fallback.
pin_variants(){ # {{{
	local CURRENT_VARIANT="${1:-}"
	local PIN_ENTRIES PIN_SLUG PIN_PYTHON PIN_OTHER PIN_VARIANTS
	PIN_ENTRIES=$(echo "${EXT_PACKAGES}" | sed -e 's/#.*//' | awk 'NF')
	for PIN_SLUG in $(echo "${PIN_ENTRIES}" | awk '!seen[$1]++ {print $1}'); do
		PIN_PYTHON=$(echo "${PIN_ENTRIES}" | awk -v s="${PIN_SLUG}" '$1 == s && $2 ~ /(^|-)python$/ && !seen[$2]++ {print $2}' | tr '\n' ' ')
		PIN_OTHER=$(echo "${PIN_ENTRIES}" | awk -v s="${PIN_SLUG}" '$1 == s && $2 !~ /(^|-)python$/ && !seen[$2]++ {print $2}' | tr '\n' ' ')
		case "${CURRENT_VARIANT}" in
			*python) PIN_VARIANTS="${PIN_PYTHON}${PIN_OTHER}";;
			*) PIN_VARIANTS="${PIN_OTHER}${PIN_PYTHON}";;
		esac
		export "EXT_VARIANT_$(echo "${PIN_SLUG}" | tr 'a-z-' 'A-Z_')=${PIN_VARIANTS% }"
	done
} #}}}
pin_variants ""
# }}} end pin variants
source "${ISSM_DIR}/etc/environment.sh"
source "$(dirname "${EXT_LIST}")/../../../lib/ext.sh"

# Packages that other install scripts build against (e.g., AD scripts use
# PETSc's MPI; PETSc reconfiguration uses MUMPS)
export_ext_deps(){
	export EXT_PETSC=$(ext_root petsc)
	export EXT_ADJOINABLEMPI=$(ext_root adjoinablempi)
}
export_ext_deps

# Normalize list: drop comments and blank lines
ENTRIES=$(echo "${EXT_PACKAGES}" | sed -e 's/#.*//' | awk 'NF')
NUMPACKAGES=$(echo "${ENTRIES}" | wc -l | tr -d ' ')

JUNIT_DIR="${ISSM_DIR}/test/JUnit" # JUnit reports (published by Jenkins)
EXTERNAL_TEST_FILE="${JUNIT_DIR}/external.xml"
mkdir -p "${JUNIT_DIR}"
echo "<testsuite tests=\"${NUMPACKAGES}\">" > "${EXTERNAL_TEST_FILE}"

# Verify that every install script in the list exists before building anything
PREFLIGHT_ERRORS=""
while IFS=$'\t ' read -r SLUG VARIANT SCRIPT; do
	if [ -z "${SCRIPT}" ]; then
		PREFLIGHT_ERRORS="${PREFLIGHT_ERRORS}ERROR: no install script given for ${SLUG}/${VARIANT} in ${EXT_LIST}
"
	elif [ ! -f "${ISSM_DIR}/externalpackages/${SLUG}/${SCRIPT}" ]; then
		PREFLIGHT_ERRORS="${PREFLIGHT_ERRORS}ERROR: ${SLUG}/${SCRIPT} (from ${EXT_LIST}) does not exist
"
	fi
done <<< "${ENTRIES}"
if [ -n "${PREFLIGHT_ERRORS}" ]; then
	printf '%s' "${PREFLIGHT_ERRORS}" >&2
	echo '<testcase classname="externalpackages" name="preflight">' >> "${EXTERNAL_TEST_FILE}"
	echo '<failure message="missing install script">' >> "${EXTERNAL_TEST_FILE}"
	printf '%s' "${PREFLIGHT_ERRORS}" >> "${EXTERNAL_TEST_FILE}"
	echo '</failure>' >> "${EXTERNAL_TEST_FILE}"
	echo '</testcase>' >> "${EXTERNAL_TEST_FILE}"
	echo '</testsuite>' >> "${EXTERNAL_TEST_FILE}"
	exit 1
fi

# How many times each package/variant has appeared so far; the Nth occurrence
# runs (e.g., Windows PETSc is installed, then reconfigured against MUMPS)
REBUILT=0 # Set once anything has been (re)built in this run
PROCESSED=0 # Number of list entries handled so far
SEEN="" # Newline-separated list of "<slug>/<variant>" processed so far (bash 3.2 has no associative arrays)

while IFS=$'\t ' read -r SLUG VARIANT SCRIPT; do
	KEY="${SLUG}/${VARIANT}"
	N=$(( $(echo "${SEEN}" | grep -c -x -F "${KEY}") + 1 ))
	SEEN="${SEEN}
${KEY}"
	NAME="${KEY}"
	[ ${N} -gt 1 ] && NAME="${KEY} (step ${N})"
	PROCESSED=$((PROCESSED + 1))
	echo "Starting package ${PROCESSED} of ${NUMPACKAGES}: ${NAME}"

	if [ -z "${SCRIPT}" ]; then
		echo "ERROR: no install script given for ${KEY} in ${EXT_LIST}" >&2
		echo "<testcase classname=\"externalpackages\" name=\"${NAME}\"><failure message=\"no install script\"/></testcase>" >> "${EXTERNAL_TEST_FILE}"
		echo '</testsuite>' >> "${EXTERNAL_TEST_FILE}"
		exit 1
	fi
	if [ ! -f "${ISSM_DIR}/externalpackages/${SLUG}/${SCRIPT}" ]; then
		echo "ERROR: ${SLUG}/${SCRIPT} (from ${EXT_LIST}) does not exist" >&2
		echo '</testsuite>' >> "${EXTERNAL_TEST_FILE}"
		exit 1
	fi

	VARIANT_DIR="${ISSM_DIR}/externalpackages/${SLUG}/${VARIANT}"
	STAMP=$(ext_stamp_file "${VARIANT_DIR}" "${N}")
	CURRENT=$(cut -d'|' -f1 "${STAMP}" 2>/dev/null)

	# Later steps (e.g., reconfiguring PETSc against MUMPS) must be redone if
	# anything before them was rebuilt in this run
	UP_TO_DATE=0
	if [ "${CURRENT}" == "${SCRIPT}" ] && [ -d "${VARIANT_DIR}/install" ]; then
		UP_TO_DATE=1
		if [ ${N} -gt 1 ] && [ ${REBUILT} -eq 1 ]; then
			UP_TO_DATE=0
		fi
	fi

	if [ ${UP_TO_DATE} -eq 1 ]; then
		echo "======================================================"
		echo "       Skipping ${NAME} (${SCRIPT} is up to date)"
		echo "======================================================"
		echo "<testcase classname=\"externalpackages\" name=\"${NAME}\"/>" >> "${EXTERNAL_TEST_FILE}"
		continue
	fi

	echo "======================================================"
	echo "       Installing ${NAME} with ${SCRIPT}"
	echo "======================================================"
	if [ -n "${EXT_DRYRUN+x}" ]; then
		echo "[dry run] PREFIX=${VARIANT_DIR}/install ./${SCRIPT} ${NUMCPUS_INSTALL}"
		echo "<testcase classname=\"externalpackages\" name=\"${NAME}\"/>" >> "${EXTERNAL_TEST_FILE}"
		REBUILT=1
		continue
	fi

	mkdir -p "${VARIANT_DIR}"
	rm -f "${STAMP}"
	if [ ${N} -eq 1 ]; then
		# A fresh install invalidates any later steps
		rm -f "${VARIANT_DIR}"/.installer-*
	fi

	# Resolve other packages of the same variant first (e.g., MUMPS_ROOT)
	export EXT_VARIANT_DEFAULT="${VARIANT}"
	case "${VARIANT}" in *-python) export EXT_VARIANT_DEFAULT="${VARIANT} ${VARIANT%-python}";; esac # Let 'dist-python' fall back to 'dist'
	pin_variants "${VARIANT}"
	source "${ISSM_DIR}/etc/environment.sh"
	export_ext_deps

	cd "${ISSM_DIR}/externalpackages/${SLUG}"
	# NOTE: The install script must not inherit the loop's stdin (the here-string
	# below); otherwise it can consume the remaining entries and the loop would end
	# early, silently skipping the rest of the list
	PREFIX="${VARIANT_DIR}/install" ./${SCRIPT} ${NUMCPUS_INSTALL} < /dev/null &> compil.log
	STATUS=$?

	# NOTE: Boost's install script has always been tolerated to return non-zero
	if [ ${STATUS} -ne 0 ] && [ "${SLUG}" != "boost" ]; then
		cat compil.log
		echo "======================================================"
		echo "    ERROR: Running ${SCRIPT} for ${NAME} failed"
		echo "======================================================"
		echo "<testcase classname=\"externalpackages\" name=\"${NAME}\">" >> "${EXTERNAL_TEST_FILE}"
		echo '<failure message="failure">External packages did not install right. Check it.' >> "${EXTERNAL_TEST_FILE}"
		cat compil.log >> "${EXTERNAL_TEST_FILE}"
		echo '</failure>' >> "${EXTERNAL_TEST_FILE}"
		echo '</testcase>' >> "${EXTERNAL_TEST_FILE}"
		echo '</testsuite>' >> "${EXTERNAL_TEST_FILE}"
		exit 1
	fi

	echo "${SCRIPT}|$(date +%Y%m%d%H%M%S)" > "${STAMP}"
	echo "<testcase classname=\"externalpackages\" name=\"${NAME}\"/>" >> "${EXTERNAL_TEST_FILE}"
	REBUILT=1
	cd "${ISSM_DIR}"
done <<< "${ENTRIES}"

if [ ${PROCESSED} -ne ${NUMPACKAGES} ]; then
	echo "ERROR: processed ${PROCESSED} of ${NUMPACKAGES} packages in ${EXT_LIST}; the list was not fully read" >&2
	echo '<testcase classname="externalpackages" name="list"><failure message="list not fully processed"/></testcase>' >> "${EXTERNAL_TEST_FILE}"
	echo '</testsuite>' >> "${EXTERNAL_TEST_FILE}"
	exit 1
fi

echo '</testsuite>' >> "${EXTERNAL_TEST_FILE}"
