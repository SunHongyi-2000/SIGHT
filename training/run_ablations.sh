#!/usr/bin/env bash
# Run after building the CUDA sampler. Each configuration writes its own folder.
set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo 'Usage: bash training/run_ablations.sh PROJECT NORMALIZED_INPUTS NEW_OUTPUT' >&2
  exit 2
fi
here="$(cd "$(dirname "$0")" && pwd)"
project="$(cd "$1" && pwd)"
inputs="$(cd "$2" && pwd)"
mkdir "$3"
out="$(cd "$3" && pwd)"
cd "$project"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
for mode in full node2vec unbiased unbiased_ht no_human_ppi no_mouse_ppi no_walk_ppi; do
  python -u "$here/ablate.py" --mode "$mode" --check --dest "$out" --epochs 79 --seeds {1..10} | tee "$out/$mode.log"
done
python "$here/magma_rwr.py" --project "$project" --inputs "$inputs" --out "$out"
