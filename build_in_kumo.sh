#!/usr/bin/env bash
# WHOI Kumo: Intel oneAPI, Intel MPI and NetCDF-Fortran.
set -eo pipefail
cd "$(dirname "$0")"

source config/kumo-whoi-env.sh

make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
