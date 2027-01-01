#!/usr/bin/env bash
# ./restore_outputs_macos.sh USER@TRANSFER_HOST:/path/to/flowsieve-outputs.zip
# ./restore_outputs_macos.sh /path/to/already-downloaded.zip
set -euo pipefail
if [[ $# != 1 || $1 == -* ]]; then
    echo "Usage: $0 [USER@TRANSFER_HOST:]/path/to/flowsieve-outputs.zip" >&2
    exit 2
fi
source_zip=$1
[[ $source_zip == *:* || $source_zip == /* ]] || source_zip="$PWD/$source_zip"
cd "$(dirname "$0")"
root=$PWD
umask 077
mkdir -p build/tests
work=$(mktemp -d "$PWD/build/tests/hpc-import.XXXXXXXX")
echo "Import directory: $work"
if [[ $source_zip == *:* ]]; then
    scp "$source_zip" "$work/flowsieve-outputs.zip.part"
    mv "$work/flowsieve-outputs.zip.part" "$work/flowsieve-outputs.zip"
    source_zip="$work/flowsieve-outputs.zip"
fi

# macOS bsdtar reads ZIP64. Stage the whole download before changing results.
stage="$work/stage"
mkdir "$stage"
tar -tf "$source_zip" > "$work/entries.txt"
awk '
    /^build\/tests\/[[:alnum:]][[:alnum:]_-]*-[0-9]+\.[[:alnum:]]+\.zip$/ {reports++; next}
    /^tests\// {outputs++}
    !/^tests\/(Analytical\/Production|[[:alnum:]_]+_test)\/[AC]to[AC]\/OUTPUT(\/|$)/ &&
    !/^tests\/Analytical\/Standalone\/OUTPUT(\/|$)/ {bad=1}
    /(^|\/)\.\.?($|\/)/ {bad=1}
    END {exit (bad || !outputs || reports>1)}
' "$work/entries.txt" || { echo "Expected a full OUTPUT archive, not the report ZIP." >&2; exit 1; }
tar -xf "$source_zip" -C "$stage"
special=$(find "$stage" ! -type f ! -type d -print -quit)
[[ -z "$special" ]] || { echo "Unexpected archive entry: $special" >&2; exit 1; }

# Only install files in known cases. Never follow an existing destination link.
cd "$stage"
find tests -type d -print0 > "$work/dirs"
find tests -type f -print0 > "$work/files"
while IFS= read -r -d '' dir; do
    dest="$root/$dir"
    if [[ -L "$dest" || ( -e "$dest" && ! -d "$dest" ) ]]; then
        echo "Unsafe destination: $dest" >&2; exit 1
    fi
    if [[ $dir == */OUTPUT && ! -f ${dest%/OUTPUT}/flowsieve.in ]]; then
        echo "Unknown case: $dir" >&2; exit 1
    fi
done < "$work/dirs"
while IFS= read -r -d '' file; do
    if [[ -L "$root/$file" || -d "$root/$file" ]]; then
        echo "Unsafe destination: $file" >&2; exit 1
    fi
done < "$work/files"

while IFS= read -r -d '' dir; do
    mkdir -p "$root/$dir"
done < "$work/dirs"
count=0
while IFS= read -r -d '' file; do
    if [[ -f "$root/$file" ]]; then
        mkdir -p "$work/previous/${file%/*}"
        mv "$root/$file" "$work/previous/$file"
    fi
    mv "$file" "$root/$file"
    count=$((count+1))
done < "$work/files"
echo "Restored $count files under $root/tests. Unrelated local files were left in place."
if [[ -d $work/previous ]]; then echo "Previous versions: $work/previous"; fi

for report in "$stage"/build/tests/*.zip; do
    if [[ -f $report ]]; then
        mv "$report" "$work/"
        case ${report##*/} in
            stellar-[0-9]*|gaea-[0-9]*)
                printf 'Generate the report from the Mac project root:\nconda run -n mpiNetCDF python tests/common/python_scripts/results.py review %q\n' "$work/${report##*/}"
                ;;
            *) printf 'Embedded report: %s\n' "$work/${report##*/}" ;;
        esac
    fi
done
