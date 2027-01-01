#!/bin/bash -l
# Build once on stellar-amd, never inside a Slurm allocation.
set -eo pipefail
cd "$(dirname "$0")"
if [[ -n ${SLURM_JOB_ID:-} ]]; then
    echo "Build on the stellar-amd login node, outside the allocation." >&2
    exit 1
fi
mkdir -p build/tests
exec > >(tee build/tests/stellar-build.out) 2>&1
source config/stellar-amd-env.sh
command -v mpif90
"$NF_CONFIG" --version
[[ -d "$PETSC_DIR/include/petsc" ]] && compgen -G "$PETSC_DIR/lib/libpetsc.*" >/dev/null ||
    { echo "Missing PETSc installation: $PETSC_DIR" >&2; exit 1; }
make clean
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-stellar-amd.mk
test -x build/FlowSieve_Fortran/FlowSieve_Fortran
echo "Built FlowSieve-Fortran. Submit with sbatch tests/run_all_tests_stellar.sh or run ./tests/run_all_tests_stellar.sh inside an allocation."
