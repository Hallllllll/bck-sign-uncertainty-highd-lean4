#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
report=${1:?pass an absolute path for replay logs}
case "$report" in /*) ;; *) echo 'Use an absolute replay directory' >&2; exit 2;; esac
export PYTHON=${2:-python3}
cd "$(dirname "$0")/.."
mkdir "$report"
sh evidence/routeA-exact/replay-final.sh "$report"
"$PYTHON" verify.py --search-log data/search-winner.log > "$report/baseline-witness.log"
"$PYTHON" audit_verify.py data/witness.json > "$report/baseline-audit.log"
"$PYTHON" comparison/records.py > "$report/records.tsv"
"$PYTHON" comparison/degree22.py > "$report/degree22.log"
"$PYTHON" comparison/prior_degrees.py > "$report/prior-degrees.log"
"$PYTHON" audit/route_a/check.py > "$report/source-and-evidence.log"
