#!/usr/bin/env bash
# Run the production suite once, without rebuilding or launching this script under MPI.
set -eo pipefail
cd "$(dirname "$0")/.."

source config/kumo-whoi-env.sh
export MPIEXEC_PATH="${MPIEXEC_PATH:-${MPIEXEC:-mpirun}}"
export MPI_NPROCS=${MPI_NPROCS:-18} OMP_PROC_BIND=close OMP_PLACES=cores
if [[ -n ${SLURM_JOB_ID:-} ]]; then source config/slurm-ranks.sh; fi
export MKL_DYNAMIC=FALSE I_MPI_PIN=1 I_MPI_PIN_DOMAIN=core

exec bash tests/common/run_scripts/run_production_suite.sh
