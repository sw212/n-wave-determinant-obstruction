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
python3 -I seams.py > "$out/seams"
diff -u seams-reference.log "$out/seams"
python3 -I finite_packets.py > "$out/finite-packets"
diff -u finite-packets-reference.log "$out/finite-packets"
python3 -I tower.py > "$out/tower"
diff -u tower-reference.log "$out/tower"
python3 -I sign_costs.py > "$out/sign-costs"
diff -u sign-costs-reference.log "$out/sign-costs"
cat "$out/sign-costs" "$out/tower" "$out/finite-packets" "$out/seams" "$out/legacy" "$out/velocities" "$out/five" "$out/winding"
