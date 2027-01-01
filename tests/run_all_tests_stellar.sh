#!/bin/bash -l
#SBATCH --job-name=flowsieve-1500
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4000M
#SBATCH --time=24:00:00
#SBATCH --output=flowsieve-%j.log

# Submit from the repository root, or run once in an interactive allocation.
set -eo pipefail
if [[ -z ${SLURM_JOB_ID:-} ]]; then
    echo "Use sbatch or start an interactive allocation on stellar-amd first." >&2
    exit 1
fi
# Slurm spools this script away from its original directory for batch jobs.
if [[ -f "$(dirname "$0")/../config/stellar-amd-env.sh" ]]; then
    cd "$(dirname "$0")/.."
elif [[ ! -f config/stellar-amd-env.sh ]]; then
    echo "Submit from the FlowSieve-Fortran repository root." >&2
    exit 1
fi
source config/slurm-ranks.sh
export FLOWSEIVE_EXE="$PWD/build/FlowSieve_Fortran/FlowSieve_Fortran"
[[ -x "$FLOWSEIVE_EXE" ]] || { echo "Run ./build_in_stellar.sh on the login node first." >&2; exit 1; }
source config/stellar-amd-env.sh
MPIEXEC_PATH=$(command -v srun)
export MPIEXEC_PATH SLURM_CPU_BIND=cores SRUN_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-1}
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export CONDA_ENV=${CONDA_ENV:-mpiNetCDF} CONDA_DEACTIVATE_COUNT=${CONDA_DEACTIVATE_COUNT:-2}
unset PYTHON
exec bash tests/common/run_scripts/run_hpc_suite.sh stellar
