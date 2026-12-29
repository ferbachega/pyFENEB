#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export MPLBACKEND=Agg MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/feneb-plot}"
python3 scripts/calibration_stats.py
(cd data/calibration && python3 ../../scripts/qeval_final.py qall.json)
for s in scripts/collect_validation.py scripts/fig[1234578]*py scripts/audit.py scripts/toc.py; do python3 "$s"; done
python3 scripts/audit.py --include-ends
python3 scripts/extra.py
python3 scripts/umbrella.py
python3 scripts/persistence4.py
python3 scripts/replicas.py
python3 scripts/fig6_transverse.py
python3 scripts/verify.py
python3 scripts/enzyme.py
