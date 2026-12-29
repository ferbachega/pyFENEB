#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
: "${PDYNAMO3_HOME:?Set PDYNAMO3_HOME to a configured installation with pyFENEB}"
export PDYNAMO3_PARAMETERS="$PDYNAMO3_HOME/parameters" PYTHONPATH="$PDYNAMO3_HOME:${PYTHONPATH:-}" OMP_NUM_THREADS=1
export PDYNAMO3_SCRATCH="$(mktemp -d)"

jobs=()
for s in 1 2 3; do
  jobs+=("--variant executable --no-align --seed $s" "--variant executable --align --seed $s" "--variant text --align --seed $s" "--variant fire --align --seed $s")
done
for j in "${jobs[@]}"; do
  python3 run_alad_equivalence.py $j
done
