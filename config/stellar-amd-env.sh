# Shared by the Stellar AMD build and production test runner.
# Do not mix Conda MPI with site Open MPI.
if (( ${CONDA_SHLVL:-0} > 0 )); then
    source "$(dirname "${BASH_SOURCE[0]}")/conda-runtime.sh"
    deactivate_for_mpi
    [[ ${CONDA_SHLVL:-0} == 0 ]] || { echo "Start from a shell outside Conda" >&2; exit 1; }
fi
module load aocl/gcc/3.0_6 openmpi/gcc/4.1.6 \
    netcdf/gcc/hdf5-1.14.4/openmpi-4.1.6/4.9.2 hdf5/gcc/openmpi-4.1.6/1.14.4
export PETSC_DIR="${PETSC_DIR:-$HOME/software/petsc_amd_openmpi}"
export NF_CONFIG="${NF_CONFIG:-nf-config}"
export LD_LIBRARY_PATH="${PETSC_DIR}/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
