#!/usr/bin/env bash
# Homebrew GNU Fortran and Open MPI. The template uses HOMEBREW_PREFIX
# for PETSc, NetCDF and HDF5 unless their paths are overridden.
set -eo pipefail
cd "$(dirname "$0")"

source config/macos-env.sh

make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk OPTFLAGS="${OPTFLAGS:--O3}"
