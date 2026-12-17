#!/usr/bin/env bash
set -o pipefail

MSG_ERR_NO_GET_CMD="No supported file download command was found"

URL=$1
OUT_FILE=$2

if [[ $# -ne 2 ]]; then
    echo "usage: $(basename "$0") URL file"
    exit 2
fi

if [[ -f "$OUT_FILE" ]]; then
    echo "File $OUT_FILE already exists and will not be downloaded..."
    exit 0
fi

# NOTE: Unset both LD_LIBRARY_PATH (Linux) and DYLD_LIBRARY_PATH (macOS) so
# that the system download tool does not load incompatible libraries from
# external packages (e.g. ISSM's own libcurl, which may lack HTTPS support).
if command -v curl >/dev/null 2>&1; then
    env -u LD_LIBRARY_PATH -u DYLD_LIBRARY_PATH curl --fail --show-error --silent --location \
        "$URL" -o "$OUT_FILE"
elif command -v wget >/dev/null 2>&1; then
    env -u LD_LIBRARY_PATH -u DYLD_LIBRARY_PATH wget --quiet -O "$OUT_FILE" "$URL"
else
    echo "$MSG_ERR_NO_GET_CMD" >&2
    exit 127
fi
status=$?

# Do not leave a partial file behind (it would be skipped on the next run)
if [[ $status -ne 0 ]] || [[ ! -s "$OUT_FILE" ]]; then
    echo "ERROR: failed to download $URL (exit code $status)" >&2
    rm -f "$OUT_FILE"
    exit $(( status != 0 ? status : 1 ))
fi
