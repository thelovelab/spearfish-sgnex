#!/usr/bin/env bash
# usage: fetch.sh URL OUTFILE
# resumable download with retries: connections from Longleaf drop mid-file
set -euo pipefail
url=$1; out=$2
for i in 1 2 3 4 5 6 7 8 9 10; do
    if curl -fsSL -C - -o "$out.part" "$url"; then
        mv "$out.part" "$out"
        exit 0
    fi
    sleep 5
done
echo "download failed: $url" >&2
exit 1
