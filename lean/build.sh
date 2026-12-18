#!/bin/bash
# Rebuild every file in dependency order and print the axiom report.
set -e
cd "$(dirname "$0")"
mkdir -p olean/Mehiri
for f in Seqs ThmE AnchorArith Puzzle ThreePeg Defs Parity Upper Anchor AnchorStep Main ThmI; do
  echo "== $f"
  ./lc.sh Mehiri/$f.lean --olean 2>&1 | grep -E "error|sorry" || true
done
echo "== Axioms"
./lc.sh Mehiri/Axioms.lean
