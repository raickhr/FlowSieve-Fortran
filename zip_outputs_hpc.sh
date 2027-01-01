#!/usr/bin/env bash
# Run on any cluster: ./zip_outputs_hpc.sh [build/tests/PLATFORM-JOBID.RANDOM.zip]
set -euo pipefail
cd "$(dirname "$0")"
umask 077
# Optionally carry the exact checked job archive alongside all NetCDF files.
# Never guess which job generated the current tree.
job=""
if (( $# )); then
    job=${1#"$PWD/"}
    if [[ $# != 1 || ! $job =~ ^build/tests/[[:alnum:]][[:alnum:]_-]*-[0-9]+\.[[:alnum:]]+\.zip$ || ! -f $job || -L $job ]]; then
        echo "Expected the build/tests/PLATFORM-JOBID.RANDOM.zip printed by the job" >&2
        exit 2
    fi
fi

# Keep paths relative to the repository, including Analytical/Production.
outputs=()
while IFS= read -r -d '' dir; do
    outputs+=("$dir")
done < <(find tests -type d -name OUTPUT -prune -print0)
(( ${#outputs[@]} )) || { echo "No OUTPUT directories under $PWD/tests" >&2; exit 1; }

# Do not accidentally follow links to data outside the run directory.
link=$(find "${outputs[@]}" -type l -print -quit)
[[ -z "$link" ]] || { echo "Cannot archive a symlink: $link" >&2; exit 1; }

mkdir -p build/tests
work=$(mktemp -d "$PWD/build/tests/hpc-outputs.XXXXXXXX")
archive="$work/flowsieve-outputs.zip"
printf 'Packing %s\n' "${outputs[@]}"
# A fresh ZIP avoids retaining stale files from an earlier run. Info-ZIP
# automatically uses ZIP64 for large NetCDF files and archives.
# Omit local UID/GID and other extra filesystem metadata.
zip -X -q -1 -MM -r "$archive" "${outputs[@]}" ${job:+"$job"}
printf '\nPacked %d OUTPUT directories.\n' "${#outputs[@]}"
ls -lh "$archive"
# A compute node's hostname may not be reachable from the Mac.
if [[ -n ${FLOWSIEVE_TRANSFER_HOST:-} ]]; then
    printf '\nRun on the Mac from the project root:\n./restore_outputs_macos.sh %q\n' \
        "$FLOWSIEVE_TRANSFER_HOST:$archive"
else
    printf '\nDownload %s, then run on the Mac:\n./restore_outputs_macos.sh /local/path/to/%s\n' \
        "$archive" "${archive##*/}"
fi
