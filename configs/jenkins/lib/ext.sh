#!/bin/bash
# Helpers shared by configs/jenkins/ext.sh (builds external packages) and
# configs/jenkins/main.sh (builds ISSM against them).
#
# Requires ISSM_DIR. Source etc/environment.sh before using ext_root-based
# helpers.


# ext_stamp_file <variant dir> <n>   (n = 1 for the first script run for this
# package/variant in an ext list, 2 for the second, ...)
ext_stamp_file(){ # {{{
	echo "${1}/.installer-${2}"
} #}}}

# ext_state <slug> <variant> [<slug> <variant> ...]
#
# Prints, for each package, its resolved install directory and the contents of
# its stamp files. Used to detect when an external package has been rebuilt or
# switched.
#
ext_state(){ # {{{
	local dir
	while [ $# -ge 2 ]; do
		dir=$(EXT_VARIANT_DEFAULT="${2}" ext_root "${1}")
		echo "${1} ${dir}"
		cat "$(dirname "${dir}")"/.installer-* 2>/dev/null
		shift 2
	done
} #}}}
