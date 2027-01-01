#!/usr/bin/env bash
set -eu

ROOT_DIR=$(cd "$(dirname "$0")/.." && pwd)
BUILD_DIR=${BUILD_DIR:-$ROOT_DIR/build/tests/Analytical/Standalone}
PETSC_DIR=${PETSC_DIR:-${PETSC_PREFIX:-}}
if [[ $(uname -s) == Darwin ]]; then
    source "$ROOT_DIR/config/macos-env.sh"
fi
FC=${FC:-mpifort}
: "${PETSC_DIR:?Set PETSC_DIR or PETSC_PREFIX to your PETSc installation}"
NF_CONFIG=${NF_CONFIG:-nf-config}
NC_CONFIG=${NC_CONFIG:-nc-config}

link_flags=("-L${NETCDF_PREFIX:-$("$NC_CONFIG" --prefix)}/lib")
if [[ -n ${HDF5_MPI_DIR:-} && -d "$HDF5_MPI_DIR/lib" ]]; then
    link_flags+=("-L$HDF5_MPI_DIR/lib")
fi

mkdir -p "$BUILD_DIR"
"$FC" -cpp $("$NF_CONFIG" --fflags) -I"$PETSC_DIR/include" \
    "$ROOT_DIR/tests/Analytical/Standalone/source_code/analytical_full_sphere_helmholtz_test.F90" \
    -o "$BUILD_DIR/analytical_full_sphere_helmholtz_test" \
    -L"$PETSC_DIR/lib" -lpetsc $("$NF_CONFIG" --flibs) \
    "${link_flags[@]}"

echo "Built $BUILD_DIR/analytical_full_sphere_helmholtz_test"
