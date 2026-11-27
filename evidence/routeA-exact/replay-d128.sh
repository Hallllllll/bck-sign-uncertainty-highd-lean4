#!/bin/sh
# Run from the repository root. Optional FLINT accelerates the independent audit.
set -eu
evidence=evidence/routeA-exact
destination=${1:-"$evidence/replay-d128"}
report=${2:-"$destination"}
mkdir -p "$destination" "$report"
python=${PYTHON:-python3}
source="$evidence/d128-source.log"
sos="$evidence/d128-squares.log"
data="$destination/d128-lifted.json"
module="$destination/RouteDataD2.lean"
timed() {
    label=$1
    shift
    /usr/bin/time -v -o "$report/d128-$label.time" "$python" "$@" \
        > "$report/d128-$label.log" 2>&1
}
timed export route_a/export.py "$source" "$data" --digits 34 --pi-digits 60 --record
timed verify route_a/verify.py "$data" --record
timed audit route_a/audit_verify.py "$data" --record
timed sos route_a/check_sos_data.py "$data" "$sos"
timed lean-data route_a/export_lean_data.py "$data" "$module"
