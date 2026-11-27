#!/usr/bin/env bash
# Run in a dedicated checkout with the pinned dependencies already populated.
set -euo pipefail
umask 077
export LC_ALL=C
src=$(cd "$(dirname "$0")/.." && pwd -P)
project="$src/lean_proof"
out=$(realpath -m "${1:?pass a new directory for evidence logs}")
mkdir -p "$(dirname "$out")"
mkdir "$out"
cd "$project"
exec 9>".lake/highd-verification.lock"
flock -n 9
trap 'rc=$?; echo "$rc" > "$out/exit"; exit "$rc"' EXIT
export LEAN_NUM_THREADS=${LEAN_NUM_THREADS:-4}
timed() {
  local label=$1 rc=0
  shift
  /usr/bin/time -v -o "$out/$label.time" -- "$@" > "$out/$label.log" 2>&1 || rc=$?
  printf '%s\t%d\n' "$label" "$rc" >> "$out/status.tsv"
  return "$rc"
}
{
  lscpu | grep -E '^(Architecture:|CPU\(s\):|On-line CPU\(s\) list:|Model name:|Thread\(s\) per core:|Core\(s\) per socket:|Socket\(s\):)'
  head -1 /proc/meminfo
  grep '^PRETTY_NAME' /etc/os-release
  uname -sr
  lean --version
  lake --version
  tmux -V
  taskset -pc $$ | sed 's/.*: /CPU affinity: /'
} > "$out/environment.txt"
find HighD -name '*.lean' -type f -print | sort > "$out/files.txt"
echo HighD.lean >> "$out/files.txt"
xargs sha256sum < "$out/files.txt" > "$out/sources.sha256"
sha256sum lakefile.toml lake-manifest.json lean-toolchain >> "$out/sources.sha256"
if test -e .lake/build; then
  saved=$(mktemp -d .lake/previous-build.XXXXXXXX)
  mv .lake/build "$saved/build"
fi
test ! -e .lake/build
timed build lake build
timed axioms lake env lean "$src/verification/Axioms.lean"
# Verify the complete list requested by this checkout's axiom query.
sed -n 's/^#print axioms //p' "$src/verification/Axioms.lean" > "$out/axiom-theorems.txt"
test -s "$out/axiom-theorems.txt"
while IFS= read -r thm; do
  grep -Fxq "'$thm' depends on axioms: [propext, Classical.choice, Quot.sound]" "$out/axioms.log"
done < "$out/axiom-theorems.txt"
sed -e 's/\.lean$//' -e 's|/|.|g' "$out/files.txt" | sort > "$out/modules.txt"
(cd .lake/build/lib/lean && find . -name '*.olean' -type f) |
  sed -e 's|^\./||' -e 's/\.olean$//' -e 's|/|.|g' | sort > "$out/compiled.txt"
diff -u "$out/modules.txt" "$out/compiled.txt"
# A directory called HighD coexists with the root module HighD. Include its
# directory when replaying that root, as required by leanchecker 4.36.
basepath=$(lake env printenv LEAN_PATH)
export LEAN_NUM_THREADS=1
while read -r mod; do
  child="$PWD/.lake/build/lib/lean/${mod//./\/}"
  if [[ -d "$child" ]]; then
    timed "replay-$mod" lake env env "LEAN_PATH=$child:$basepath" leanchecker -v "$mod"
  else
    timed "replay-$mod" lake env leanchecker -v "$mod"
  fi
  test "$(grep '^replaying ' "$out/replay-$mod.log")" = "replaying $mod"
done < "$out/modules.txt"
