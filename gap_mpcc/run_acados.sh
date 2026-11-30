#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export ACADOS_SOURCE_DIR="${ACADOS_SOURCE_DIR:-$(python3 -c 'import acados_template; from pathlib import Path; print(Path(acados_template.__file__).resolve().parents[3])')}"
export LD_LIBRARY_PATH="${ACADOS_SOURCE_DIR}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
exec python3 "${script_dir}/benchmark.py" "$@"
