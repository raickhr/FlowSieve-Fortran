# Shared by Homebrew builds and production runs. Prefer the selected MPI to Conda.
if [[ -z ${HOMEBREW_PREFIX:-} ]]; then
    HOMEBREW_PREFIX=$(brew --prefix) || {
        echo "Put brew on PATH or set HOMEBREW_PREFIX." >&2
        return 1
    }
fi
export HOMEBREW_PREFIX
if [[ $PATH != "$HOMEBREW_PREFIX/bin:"* ]]; then
    export PATH="$HOMEBREW_PREFIX/bin:$PATH"
fi
export PETSC_DIR="${PETSC_DIR:-$HOMEBREW_PREFIX/opt/petsc}"
export NF_CONFIG="${NF_CONFIG:-$HOMEBREW_PREFIX/bin/nf-config}"
export NC_CONFIG="${NC_CONFIG:-$HOMEBREW_PREFIX/bin/nc-config}"
export HDF5_MPI_DIR="${HDF5_MPI_DIR:-$HOMEBREW_PREFIX/opt/hdf5-mpi}"
export MPIEXEC_PATH="${MPIEXEC_PATH:-$HOMEBREW_PREFIX/bin/mpirun}"
