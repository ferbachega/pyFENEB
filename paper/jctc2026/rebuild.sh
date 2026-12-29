#!/usr/bin/env bash
# Level 1: rebuild every table and figure of the article from the archived results (no simulation).
# Needs python3 with numpy and matplotlib. Run fetch_data.py first.
set -euo pipefail
cd "$(dirname "$0")"
test -f archive/rebuild.sh || { echo "archive/ missing: run python3 fetch_data.py"; exit 1; }
(cd archive && sha256sum -c SHA256SUMS --quiet)
# . the analysis scripts kept in git (analysis/) are the ones the archive carries
diff -rq analysis/scripts archive/scripts -x __pycache__ && diff -q analysis/rebuild.sh archive/rebuild.sh
bash archive/rebuild.sh
