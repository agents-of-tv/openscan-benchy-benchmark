#!/bin/bash
# Build the ranking PNGs (one at a time; each montage needs ~1 GB).
cd "$(dirname "$0")"
REF=OpenScanBenchy/benchmarks/OpenScanBenchy/OpenScanBenchy_reference.stl
for reg in head_front sword; do
  if [ $reg = head_front ]; then ROI="113 137 95 106 42 62"; T="front of head (back excluded: print supports)"
  else ROI="97 111 93 114 24 39"; T="sword"; fi
  for k in iou fscore@0.1; do
    sfx=$([ $k = iou ] && echo _iou || echo _fscore)
    echo "=== $(date +%T) $reg $k"
    nice .venv/bin/python montage.py "$REF" "results/$reg" --sort "$k" --roi $ROI --title "$T" \
      --names names.json --notes notes.json --ref-results "results_ref/$reg" --out "ranking_${reg}${sfx}_all.png"
    echo "    exit $?"
  done
done
echo "ALL DONE $(date +%T)"
