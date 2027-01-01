#!/usr/bin/env bash
set -eo pipefail
case_dir=$(cd "$(dirname "$0")/.." && pwd)
exec bash "$case_dir/../../common/run_scripts/run_filtering_case.sh" "$case_dir" "$@"
