#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
out="$(mktemp -d)"
trap 'rm -rf -- "$out"' EXIT
{ python3 -I residues.py; python3 -I characters.py; } > "$out/legacy"
diff -u verification.log "$out/legacy"
python3 -I velocities.py > "$out/velocities"
diff -u velocity-reference.log "$out/velocities"
python3 -I five_doublets.py > "$out/five"
diff -u five-doublets-reference.log "$out/five"
python3 -I winding.py > "$out/winding"
diff -u winding-reference.log "$out/winding"
cat "$out/legacy" "$out/velocities" "$out/five" "$out/winding"
