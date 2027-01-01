#!/bin/bash -l
#SBATCH --cluster c6
#SBATCH --ntasks=64
# Run the production suite once, without rebuilding or launching this script under MPI.
set -eo pipefail
# Slurm spools the script outside the checkout; submit from the repository root.
if [[ -f "$(dirname "$0")/../config/gaea-c6-env.sh" ]]; then
    cd "$(dirname "$0")/.."
elif [[ ! -f config/gaea-c6-env.sh ]]; then
    echo "Submit from the FlowSieve-Fortran repository root." >&2
    exit 1
fi

[[ -n ${SLURM_JOB_ID:-} ]] || { echo "Run inside a Gaea C6 Slurm allocation." >&2; exit 1; }
source config/gaea-c6-env.sh
module load miniforge3
export CONDA_ENV=${CONDA_ENV:-mpiNetCDF}
if [[ -z ${CONDA_INIT_SCRIPT:-} ]]; then
    conda_base=$(conda info --base)
    export CONDA_INIT_SCRIPT="$conda_base/etc/profile.d/conda.sh"
fi
unset PYTHON
if ! (source "$CONDA_INIT_SCRIPT" && conda activate "$CONDA_ENV"); then
    echo "Run ./scripts/setup_gaea_conda.sh on the login node before submitting." >&2
    exit 1
fi
source config/slurm-ranks.sh
export MPIEXEC_PATH=${MPIEXEC_PATH:-srun}

exec bash tests/common/run_scripts/run_hpc_suite.sh gaea
