#!/usr/bin/env bash
# Stage a fresh scratch copy; only submit a prebuilt executable.
set -euo pipefail
cd "$(dirname "$0")/.."

platform=${1:-}
case $platform in
    stellar|gaea) ;;
    *) echo "Usage: $0 stellar|gaea [--stage-only | sbatch options]" >&2; exit 2 ;;
esac
shift
scratch=${FLOWSIEVE_SCRATCH:?Set FLOWSIEVE_SCRATCH to a shared scratch directory}
input_root=${FLOWSIEVE_INPUT_ROOT:-"$PWD/tests"}
builder="build_in_${platform}.sh"
runner="tests/run_all_tests_${platform}.sh"

stage_only=false
if [[ ${1:-} == --stage-only ]]; then
    stage_only=true
    shift
else
    command -v sbatch >/dev/null || { echo "Submit from $platform, or use --stage-only" >&2; exit 1; }
    exe=build/FlowSieve_Fortran/FlowSieve_Fortran
    [[ -x "$exe" ]] || { echo "Run ./$builder first" >&2; exit 1; }
fi

inputs=(ERA5_test/INPUT/ERA5_test.nc ROMS_test/INPUT/ROMS_test.nc
        MOM6_test/INPUT/MOM6_ocean_out_test.nc GLORYS_test/INPUT/GLORYS_test.nc)
for input in "${inputs[@]}"; do
    [[ -s "$input_root/$input" ]] || { echo "Missing input: $input_root/$input" >&2; exit 1; }
done
for tool in mkmf list_paths; do
    [[ -x tools/mkmf/bin/$tool ]] || { echo "Run git submodule update --init --recursive first" >&2; exit 1; }
done

mkdir -p "$scratch"
run=$(mktemp -d "$scratch/run-1500km.XXXXXXXX")
run=$(cd "$run" && pwd -P)
echo "Run directory: $run"
mkdir -p "$run/tools/mkmf" "$run/tests" "$run/source"
export COPYFILE_DISABLE=1
cp -R LICENSE Makefile config src scripts zip_outputs_hpc.sh restore_outputs_macos.sh "$run/"
cp -R tools/mkmf/bin tools/mkmf/LICENSE.md tools/mkmf/COPYING.md "$run/tools/mkmf/"
cp "$builder" "$run/"
cp "$runner" tests/requirements.txt tests/README.md tests/HPC.md "$run/tests/"
cp source/Building-this-code.md source/Running.md "$run/source/"
# Preserve case-local symlinks to shared Python helpers, but no old runs or caches.
tar --exclude=INPUT --exclude=OUTPUT --exclude=__pycache__ --exclude=.ipynb_checkpoints \
    -cf - tests/unit_tests tests/common tests/Analytical/Production tests/{ERA5,ROMS,MOM6,GLORYS}_test |
    tar -xf - -C "$run"
for input in "${inputs[@]}"; do
    mkdir -p "$run/tests/${input%/*}"
    cp "$input_root/$input" "$run/tests/$input"
done

if "$stage_only"; then
    echo "Source only. On $platform: cd '$run' && ./$builder"
    exit 0
fi
mkdir -p "$run/${exe%/*}"
cp "$exe" "$run/$exe"
if [[ -s build/tests/$platform-build.out ]]; then
    mkdir -p "$run/build/tests"
    cp "build/tests/$platform-build.out" "$run/build/tests/"
fi
cd "$run"
if [[ $platform == gaea ]]; then
    set -- --cluster c6 "$@"
fi
sbatch "$@" "$runner"
