# Shared by the Gaea C6 build and production test runner.
module unload PrgEnv-pgi PrgEnv-intel PrgEnv-gnu
module unload darshan-runtime
module load craype-x86-genoa
module load PrgEnv-intel
module unload intel-classic intel-oneapi intel gcc
module load intel-classic/2023.2.0
# Keep cray-libsci loaded instead if PETSc uses it for BLAS/LAPACK.
module unload cray-libsci
module load cray-hdf5/1.12.2.11
module load cray-netcdf/4.9.0.9
module load craype-hugepages4M

if [[ -n ${CRAY_LD_LIBRARY_PATH:-} ]]; then
    export LD_LIBRARY_PATH="${CRAY_LD_LIBRARY_PATH}${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi
# An explicitly empty prefix lets ftn supply PETSc from a loaded module.
export PETSC_DIR="${PETSC_DIR-$HOME/mylibs/petsc}"
