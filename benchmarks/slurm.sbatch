#!/usr/bin/env bash
#SBATCH --job-name=dataplug-bench
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=dataplug-%A_%a.log

set -euo pipefail

# Run from the repository root, or set BENCHMARK_ROOT to that checkout.
cd "${BENCHMARK_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
: "${SLURM_ARRAY_TASK_ID:?Submit as an array, even for one object}"

# Keep numerical dependencies from starting nested compute pools.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
if [[ -n "${SLURM_TMPDIR:-}" ]]; then
    export TMPDIR="$SLURM_TMPDIR"
fi

manifest=${1:?Supply the manifest path as the first argument}
shift
exec "${PYTHON:-python}" benchmarks/run.py "$manifest" --index "$SLURM_ARRAY_TASK_ID" "$@"
