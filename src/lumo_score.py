#!/usr/bin/env python3
"""
lumo_score.py — score one scan on the two regions (front of head, sword).

Uses the unmodified scan_score.py / refine7.py from benchy_head_scorer.zip for
registration and metrics:

  1. load scan, guess units, decimate if > 1.5 M faces
  2. whole-object registration: FPFH + RANSAC + 7-DOF refine7 (scale fitted)
  3. per region: rigid local refine on the region, volumetric IoU (0.1 mm),
     F@0.1 / Chamfer / scale, deviation heat map, aligned mesh

Writes <out>/<region>/scores.json (one entry per scan, appended/replaced) and
<out>/<region>/<scan>_aligned.ply, <scan>_heat.png.
"""
import json, os, sys, time
import numpy as np
import trimesh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scan_score as S

REGIONS = {
    # front half of the head box: face, horns, helmet front, raised fist.
    # Back of the head excluded: print supports sometimes remain on the scanned object.
    "head_front": [113.0, 137.0, 95.0, 106.0, 42.0, 62.0],
    # axe-bladed sword in the left hand + grip
    "sword": [97.0, 111.0, 93.0, 114.0, 24.0, 39.0],
}
# scans that include surroundings (table/ground) and need the reference bbox crop before aligning
CROP_MARGIN = {"iphone15_pro_max_lidar_openscan": 2.0}


def crop_to_ref(scan, ref, margin):
    lo, hi = ref.bounds[0] - margin, ref.bounds[1] + margin
    c = scan.triangles_center
    keep = np.all((c >= lo) & (c <= hi), axis=1)
    if keep.mean() < 0.05:
        print("   crop: scan not in reference coords, skipped", flush=True)
        return
    scan.update_faces(keep)
    scan.remove_unreferenced_vertices()
    print(f"   crop: kept {keep.mean():.3f} of faces within {margin} mm of ref bbox", flush=True)


def main():
    ref_path, scan_path, out = sys.argv[1], sys.argv[2], sys.argv[3]
    name = os.path.splitext(os.path.basename(scan_path))[0]
    t0 = time.time()
    ref = S.load_mesh(ref_path)
    scan = S.load_mesh(scan_path)
    if len(scan.faces) > 1_500_000:
        scan = scan.simplify_quadric_decimation(face_count=1_500_000)
    u = S.guess_unit_scale(ref, scan)
    if u != 1:
        scan.apply_scale(u)
    if name in CROP_MARGIN:
        crop_to_ref(scan, ref, CROP_MARGIN[name])
    print(f"== {name}  faces {len(scan.faces)}", flush=True)
    M, base = S.register(ref, scan)
    base["unit_factor"] = u
    scan.apply_transform(M)
    for reg, roi in REGIONS.items():
        od = os.path.join(out, reg)
        os.makedirs(od, exist_ok=True)
        T, li = S.local_refine(ref, scan, roi)
        M2 = scan.copy()
        M2.apply_transform(T)
        r, (ps, sd, pr, dr) = S.score(ref, M2, roi, 0.1)
        print(f"   [{reg}] IoU {r['iou']:.4f}  F@0.1 {r['fscore@0.1']:.3f}  "
              f"chamfer {r['chamfer_mm']:.3f} mm", flush=True)
        S.heatmap(os.path.join(od, f"{name}_heat.png"),
                  f"{name} [{reg}]  IoU {r['iou']:.3f}  F@0.1mm {r['fscore@0.1']:.3f}  "
                  f"chamfer {r['chamfer_mm']:.3f} mm  scale {base['scale']:.4f}",
                  ps, sd, pr, dr, roi)
        M2.export(os.path.join(od, f"{name}_aligned.ply"))
        sf = os.path.join(od, "scores.json")
        tab = json.load(open(sf)) if os.path.exists(sf) else []
        tab = [x for x in tab if x["scan"] != name]
        tab.append(dict(scan=name, region=reg, roi=roi, **base, **li, local=r,
                        seconds=round(time.time() - t0, 1)))
        tab.sort(key=lambda x: x["scan"])
        json.dump(tab, open(sf, "w"), indent=1)
    print(f"   done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
