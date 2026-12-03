#!/usr/bin/env bash
set -euo pipefail
farm_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
cmake -S "$farm_dir" -B "$farm_dir/build" -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build "$farm_dir/build" --parallel "${FARM_BUILD_JOBS:-2}"
