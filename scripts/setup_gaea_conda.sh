#!/bin/bash -l
# Run once on a Gaea login node, not in the Slurm job.
set -eo pipefail
cd "$(dirname "$0")/.."
module load miniforge3

env_name=${CONDA_ENV:-mpiNetCDF}
action=create
if conda env list | awk -v name="$env_name" '$1 == name {found=1} END {exit !found}'; then
    action=install
fi
conda "$action" -n "$env_name" --override-channels -c conda-forge \
    python libnetcdf --file tests/requirements.txt
conda run -n "$env_name" python -c 'import numpy, netCDF4, matplotlib, PIL, cmocean, nbconvert, ipykernel'
conda run -n "$env_name" bash -c 'command -v ncdump'
