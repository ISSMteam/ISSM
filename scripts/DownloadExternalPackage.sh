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

if command -v curl >/dev/null 2>&1; then
    env -u LD_LIBRARY_PATH curl --fail --show-error --silent --location \
        "$URL" -o "$OUT_FILE"
elif command -v wget >/dev/null 2>&1; then
    env -u LD_LIBRARY_PATH wget --quiet -O "$OUT_FILE" "$URL"
else
    echo "$MSG_ERR_NO_GET_CMD" >&2
    exit 127
fi
