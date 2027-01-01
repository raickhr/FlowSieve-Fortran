#!/usr/bin/env bash
# Run the production suite once, without rebuilding or launching this script under MPI.
set -eo pipefail
cd "$(dirname "$0")/.."

source config/macos-env.sh
export MPI_NPROCS=${MPI_NPROCS:-4} OMP_PROC_BIND=false

exec bash tests/common/run_scripts/run_production_suite.sh
