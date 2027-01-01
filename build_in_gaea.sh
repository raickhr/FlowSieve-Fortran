#!/bin/bash
# Run from a Gaea C6 login environment with the module command available.
set -eo pipefail
cd "$(dirname "$0")"
source config/gaea-c6-env.sh

echo "CRAY_CPU_TARGET=${CRAY_CPU_TARGET:-unset} PETSC_DIR=$PETSC_DIR"
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-gaea-c6.mk
