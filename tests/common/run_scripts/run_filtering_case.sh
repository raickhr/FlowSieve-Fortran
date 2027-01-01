#!/usr/bin/env bash
# Resolve MPI outside Conda so the Fortran executable uses the build's MPI.
set -eo pipefail
case_dir=$1
shift
driver="$case_dir/python_scripts_for_diagnostics_input_preparation_and_plotting/run_filtering.py"
if [[ $(uname -s) == Darwin && -z ${MPIEXEC_PATH:-} && -z ${MPIEXEC:-} ]]; then
    source "$(dirname "$0")/../../../config/macos-env.sh"
fi
export MPIEXEC_PATH=${MPIEXEC_PATH:-$(command -v "${MPIEXEC:-mpirun}" || true)}
export MPI_NPROCS=${MPI_NPROCS:-4}
if [[ -n ${SLURM_JOB_ID:-} ]]; then source "$(dirname "$0")/../../../config/slurm-ranks.sh"; fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
source "$(dirname "$0")/../../../config/conda-runtime.sh"
conda activate "${CONDA_ENV:-mpiNetCDF}"
# The driver spawns several MPI commands. Pin its interpreter, then remove
# both Conda layers so none of those commands inherit Conda's MPI libraries.
interpreter=$(command -v "${PYTHON:-python}")
deactivate_for_mpi
exec "$interpreter" "$driver" "$@"
