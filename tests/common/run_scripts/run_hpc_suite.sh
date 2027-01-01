#!/usr/bin/env bash
# Called from the repository root after loading the platform's Slurm environment.
set -eo pipefail
platform=$1
nodes=${SLURM_JOB_NUM_NODES:-${SLURM_NNODES:?Missing Slurm node count}}
export FLOWSIEVE_REPORT_JPEG=1
mkdir -p build/tests
run=$(mktemp -d "build/tests/${platform}-${SLURM_JOB_ID}.XXXXXXXX")
touch "$run/start"
echo "$platform job $SLURM_JOB_ID: $nodes allocated nodes, $MPI_NPROCS MPI ranks, working directory: $PWD"
echo "Results archive: $PWD/$run.zip"
status=0
bash tests/common/run_scripts/run_production_suite.sh 2>&1 | tee "$run/suite.out" || status=$?

# Preserve the evidence from a failed run too. No MPI calls after activation.
source config/conda-runtime.sh
conda activate "${CONDA_ENV:-mpiNetCDF}"
if ! python tests/common/python_scripts/results.py pack "$run" "$status" \
        --nodes "$nodes" --ranks "$MPI_NPROCS" --launcher "${MPIEXEC_PATH##*/}"; then
    if (( status == 0 )); then status=1; fi
fi
if (( status == 0 )); then
    printf 'Optional full OUTPUT transfer including the report: ./zip_outputs_hpc.sh %q\n' "$run.zip"
fi
exit "$status"
