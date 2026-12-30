#!/bin/bash
# Score all scans (smallest first, resumable), one process per scan.
cd "$(dirname "$0")"
REF=OpenScanBenchy/benchmarks/OpenScanBenchy/OpenScanBenchy_reference.stl
mkdir -p results/_logs
for f in $(ls -S scans/*.stl | tac); do
  s=$(basename "${f%.stl}")
  grep -q "\"scan\": \"$s\"" results/sword/scores.json 2>/dev/null && continue
  echo "=== $(date +%T) $s ($(du -h "$f" | cut -f1))"
  nice .venv/bin/python -u lumo_score.py "$REF" "$f" results > "results/_logs/$s.log" 2>&1
  echo "    exit $? $(grep -E '\[(head_front|sword)\]' "results/_logs/$s.log" | tr -s ' ' | tr '\n' '|')"
done
echo "ALL DONE $(date +%T)"
