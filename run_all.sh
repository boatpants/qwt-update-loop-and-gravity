#!/usr/bin/env bash
# Runs every main script and writes its output to outputs/<script>.txt.
# review3_yukawa_big.py (a 255^3 lattice, about 10 minutes) is skipped unless --all is given.
set -euo pipefail
cd "$(dirname "$0")/scripts"
mkdir -p ../outputs
for f in *.py; do
  if [[ "$f" == "review3_yukawa_big.py" && "${1:-}" != "--all" ]]; then continue; fi
  echo "running $f"
  python3 "$f" > "../outputs/${f%.py}.txt" 2>&1
done
echo "done; compare with the committed outputs using: git diff outputs/"
