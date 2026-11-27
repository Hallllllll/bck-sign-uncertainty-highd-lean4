#!/usr/bin/env bash
# Run from tmux on Linux, after check.sh completes its build step.
set -euo pipefail
project=$(realpath "${1:?verified project}")
scratch=$(realpath -m "${2:?new private scratch directory}")
d=${3:?dimension}
cpu=${4:?CPU number}
case "$d" in 2|3|4) ;; *) exit 2;; esac
test -f "$project/.lake/build/lib/lean/HighD/Main.olean"
mkdir -p "$(dirname "$scratch")"
mkdir "$scratch"
checker=$(realpath "$(dirname "$0")/mutate.py")
mkdir "$scratch/project" "$scratch/logs"
out="$scratch/logs"
trap 'rc=$?; echo "$rc" > "$out/exit"; exit "$rc"' EXIT
cd "$scratch/project"
cp -a "$project"/{HighD,HighD.lean,lake-manifest.json,lakefile.toml,lean-toolchain} .
mkdir .lake
ln -s "$(realpath "$project/.lake/packages")" .lake/packages
cp -a --reflink=auto "$project/.lake/build" .lake/build
if test -d "$project/.lake/config"; then cp -a --reflink=auto "$project/.lake/config" .lake/config; fi
file="HighD/RouteDataD$d.lean"
cp "$file" "$scratch/original"
export LEAN_NUM_THREADS=1
for k in weight cutoff; do
  cp "$scratch/original" "$file"
  python3 "$checker" "$file" "$k" > "$out/$k-mutation.log"
  rc=0
  /usr/bin/time -v -o "$out/$k.time" taskset -c "$cpu" lake build > "$out/$k.log" 2>&1 || rc=$?
  printf '%s\t%d\n' "$k" "$rc" >> "$out/status.tsv"
  test "$rc" = 1
  grep -q "HighD/WinnerD$d.lean" "$out/$k.log"
  grep -q "decide" "$out/$k.log"
done
cp "$scratch/original" "$file"
cmp "$file" "$project/$file"
# Force a fresh concrete theorem check after restoration.
find .lake/build -type f -name "WinnerD$d.*" -delete
/usr/bin/time -v -o "$out/restored.time" taskset -c "$cpu" lake build > "$out/restored.log" 2>&1
printf 'restored\t0\n' >> "$out/status.tsv"
sha256sum "$file" > "$out/restored.sha256"
