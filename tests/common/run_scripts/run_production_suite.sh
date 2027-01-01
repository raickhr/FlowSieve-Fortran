#!/usr/bin/env bash
# All platform launchers enter here with the production binary already built.
set -eo pipefail
cd "$(dirname "$0")/../../.."
unset TEST_DIR MPI_OUTPUT GRID_TYPE PRODUCTION_CASES
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Resolve the launcher before the case scripts activate Conda.
launcher=$(command -v "$MPIEXEC_PATH") || { echo "Missing MPI launcher: $MPIEXEC_PATH" >&2; exit 1; }
export MPIEXEC_PATH="$launcher"
export LENGTH_KM=1500 MPLBACKEND=Agg PYTHONUNBUFFERED=1
export FILTER_TIMEOUT_SECONDS=${FILTER_TIMEOUT_SECONDS:-86400}
export FLOWSEIVE_EXE="$PWD/build/FlowSieve_Fortran/FlowSieve_Fortran"
[[ -x "$FLOWSEIVE_EXE" ]] || { echo "Missing executable: $FLOWSEIVE_EXE" >&2; exit 1; }
for input in ERA5_test/INPUT/ERA5_test.nc ROMS_test/INPUT/ROMS_test.nc \
             MOM6_test/INPUT/MOM6_ocean_out_test.nc GLORYS_test/INPUT/GLORYS_test.nc; do
    [[ -s "tests/$input" ]] || { echo "Missing input: tests/$input" >&2; exit 1; }
done

# This target only dispatches case launchers. It has no build prerequisites.
make production-test

shopt -s nullglob
filters=(tests/{Analytical/Production,*_test}/{AtoA,CtoC}/OUTPUT/run_filt_only_test.out)
reports=(tests/{Analytical/Production,*_test}/{AtoA,CtoC}/OUTPUT/filtering_*_1500km.csv)
curls=(tests/{Analytical/Production,*_test}/{AtoA,CtoC}/OUTPUT/curl_*_1500km.csv)
solves=(tests/{Analytical/Production,*_test}/{AtoA,AtoC,CtoA,CtoC}/OUTPUT/run.out)
[[ ${#solves[@]} == 16 && ${#filters[@]} == 10 && ${#reports[@]} == 12 && ${#curls[@]} == 12 ]] ||
    { echo 'Incomplete production outputs' >&2; exit 1; }
[[ $(grep -h 'Ending program' "${solves[@]}" | wc -l) -eq 16 &&
   $(grep -h 'Ending program' "${filters[@]}" | wc -l) -eq 40 ]] ||
    { echo 'Expected 16 completed solver runs and 40 completed filtering runs' >&2; exit 1; }
awk 'NR==1 || FNR>1' "${reports[@]}" > build/tests/fortran-filter-checks.csv
awk 'NR==1 || FNR>1' "${curls[@]}" > build/tests/fortran-curl-checks.csv
echo "Completed 16 Helmholtz configurations and 40 filter runs: 12 divergence and 12 curl comparisons at 1500 km."
