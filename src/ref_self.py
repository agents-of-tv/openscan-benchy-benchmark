#!/usr/bin/env python3
"""Score the CAD reference against itself on the two regions -> results_ref/<region>/.
Row 0 of each ranking. Uses the same score()/heatmap() as the scans (no alignment needed)."""
import json, os, sys
import trimesh
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scan_score as S
from lumo_score import REGIONS

ref_path = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else "results_ref"
ref = S.load_mesh(ref_path)
for reg, roi in REGIONS.items():
    od = os.path.join(out, reg); os.makedirs(od, exist_ok=True)
    r, (ps, sd, pr, dr) = S.score(ref, ref, roi, 0.1)
    S.heatmap(os.path.join(od, f"CAD_reference_heat.png"),
              f"CAD_reference [{reg}]  IoU {r['iou']:.4f}  F@0.1mm {r['fscore@0.1']:.3f}  "
              f"chamfer {r['chamfer_mm']:.3f} mm  scale 1.0000", ps, sd, pr, dr, roi)
    ref.export(os.path.join(od, "CAD_reference_aligned.ply"))
    json.dump([dict(scan="CAD_reference", region=reg, roi=roi, scale=1.0,
                    global_inliers=1.0, global_rmse=0.0, ransac_fitness=1.0, unit_factor=1.0,
                    local_fitness=1.0, local_rmse=0.0, local=r)],
              open(os.path.join(od, "scores.json"), "w"), indent=1)
    print(reg, "IoU", r["iou"], "F@0.1", r["fscore@0.1"])
