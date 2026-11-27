#!/bin/sh
# Run from the repository root. Set PYTHONPATH to enable the optional FLINT path.
set -eu
evidence=evidence/routeA-exact
report=${1:-"$evidence"}
python=${PYTHON:-python3}
mkdir -p "$report"
for d in 2 3 4; do
    case "$d" in
        2) data=route_a/data/d2/degree128-lp-lifted.json; stem=d128 ;;
        3) data=route_a/data/d3/degree112-hermite.json; stem=d3 ;;
        4) data=route_a/data/d4/degree144-hermite.json; stem=d4 ;;
    esac
    "$python" route_a/check_sos_data.py "$data" "$evidence/$stem-squares.log" \
        > "$report/final-d$d-sos.log" 2>&1
    for checker in verify audit_verify; do
        log="$report/final-d$d-$checker"
        /usr/bin/time -v -o "$log.time" "$python" "route_a/$checker.py" "$data" --record \
            > "$log.log" 2>&1
    done
done
