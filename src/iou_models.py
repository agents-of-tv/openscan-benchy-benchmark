#!/usr/bin/env python3
"""
iou_models.py — show the INTERSECTION and UNION solids that volumetric IoU is built from.

Occupancy is computed exactly as in scan_score.score() (0.1 mm grid in the region box, generalised
winding number > 0.5). The intersection (CAD AND scan) and union (CAD OR scan) voxel sets are turned
measured for the volumes; the surfaces are rendered from the front. Each surface is assembled from the real faces (CAD faces inside/outside the scan + scan faces
inside/outside the CAD, by winding number) and coloured by distance to the CAD surface:
  intersection: grey where it follows the CAD, -> blue where the scan cuts inside the CAD (missing material)
  union:        grey where it follows the CAD, -> red  where the scan bulges outside the CAD (extra material)

Usage
  python3 iou_models.py REF.stl REGION_DIR scan1 scan2 ... --roi ... --names names.json --out iou_models.png
"""
import argparse, json, os, sys
import numpy as np, trimesh
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scan_score as S
from montage import render_head

GREY = np.array([0.74, 0.75, 0.78]); BLUE = np.array([0.10, 0.40, 0.85]); RED = np.array([0.88, 0.18, 0.14])
CAP = np.array([0.96, 0.90, 0.62])
CLIM = 0.2   # mm, colour saturates here


def boolean_surfaces(ref, scan, roi, pad=1.0):
    """Surfaces of CAD ∩ scan and CAD ∪ scan, assembled from the original faces.
    Inside/outside uses the generalised winding number (same test as the IoU voxels).
    Returns (intersection, union) as (mesh, per-face colour)."""
    def crop(m):
        m = m.copy(); m.update_faces(S.in_box(m.triangles_center, roi, pad)); m.remove_unreferenced_vertices()
        return m
    R, Sc = crop(ref), crop(scan)
    r_in_s = S.occupancy(scan, R.triangles_center)        # CAD face lies inside the scan
    s_in_r = S.occupancy(ref, Sc.triangles_center)        # scan face lies inside the CAD
    d, _ = S.dist_to_mesh(Sc.triangles_center, ref)
    t = np.clip(d / CLIM, 0, 1)[:, None]
    def part(m, keep):
        p = m.copy(); p.update_faces(keep); p.remove_unreferenced_vertices(); return p
    out = []
    for r_keep, s_keep, tint in [(r_in_s, s_in_r, BLUE), (~r_in_s, ~s_in_r, RED)]:
        mr, ms = part(R, r_keep), part(Sc, s_keep)
        col = np.vstack([np.tile(GREY, (len(mr.faces), 1)), (GREY * (1 - t) + tint * t)[s_keep]])
        out.append((trimesh.util.concatenate([mr, ms]), col))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref"); ap.add_argument("region_dir"); ap.add_argument("scans", nargs="+")
    ap.add_argument("--roi", type=float, nargs=6, required=True)
    ap.add_argument("--voxel", type=float, default=0.1)
    ap.add_argument("--names"); ap.add_argument("--ranks", nargs="*", default=[])
    ap.add_argument("--px", type=int, default=520)
    ap.add_argument("--out", default="iou_models.png")
    a = ap.parse_args()
    names = json.load(open(a.names)) if a.names else {}
    roi, v = a.roi, a.voxel
    gx = np.arange(roi[0] + v / 2, roi[1], v); gy = np.arange(roi[2] + v / 2, roi[3], v)
    gz = np.arange(roi[4] + v / 2, roi[5], v)
    Q = np.stack(np.meshgrid(gx, gy, gz, indexing="ij"), -1).reshape(-1, 3)
    shp = (len(gx), len(gy), len(gz)); origin = np.array([gx[0], gy[0], gz[0]])
    ref = S.load_mesh(a.ref)
    occ_r = S.occupancy(ref, Q).reshape(shp)
    vv = v ** 3
    cad_img = render_head(ref, roi=roi, px=a.px)

    rows = []
    for s in a.scans:
        m = trimesh.load(os.path.join(a.region_dir, f"{s}_aligned.ply"), force="mesh", process=False)
        occ_s = S.occupancy(m, Q).reshape(shp)
        inter, union = occ_r & occ_s, occ_r | occ_s
        V = dict(ref=occ_r.sum() * vv, scan=occ_s.sum() * vv, inter=inter.sum() * vv, union=union.sum() * vv,
                 missing=(occ_r & ~occ_s).sum() * vv, extra=(~occ_r & occ_s).sum() * vv)
        V["iou"] = V["inter"] / V["union"]
        (mi, ci), (mu, cu) = boolean_surfaces(ref, m, roi)
        rows.append((s, render_head(m, roi=roi, px=a.px), render_head(mi, roi=roi, px=a.px, face_rgb=ci),
                     render_head(mu, roi=roi, px=a.px, face_rgb=cu), V))
        print(s, {k: round(float(x), 4) for k, x in V.items()}, flush=True)

    nC = 5
    fig = plt.figure(figsize=(nC * 4.4, 2.3 + 4.6 * (len(rows) + 1)))
    gs = fig.add_gridspec(len(rows) + 2, nC, height_ratios=[0.42, 1] + [1] * len(rows),
                          width_ratios=[1, 1, 1, 1, 1.05], hspace=0.12, wspace=0.04)
    hdr = fig.add_subplot(gs[0, :]); hdr.axis("off")
    hdr.text(0, 1.0, f"IoU = V(intersection) / V(union) — front of head box x {roi[0]:g}–{roi[1]:g}, "
             f"y {roi[2]:g}–{roi[3]:g}, z {roi[4]:g}–{roi[5]:g} mm, {v:g} mm voxels",
             fontsize=16, weight="bold", va="top")
    hdr.text(0, 0.6,
             "INTERSECTION = material inside both CAD and scan.  Coloured by distance to the CAD surface: "
             "grey = follows the CAD, blue = scan cuts inside the CAD (missing material).\n"
             "UNION = material inside CAD or scan.  grey = follows the CAD, red = scan bulges outside "
             "the CAD (extra material).   Surfaces are built from the real CAD and scan faces (no voxel steps).\n"
             f"Colours saturate at {CLIM} mm.  A perfect scan gives intersection = union = CAD, all grey, IoU = 1.",
             fontsize=12, va="top")
    # legend bars
    for j, (tint, lab) in enumerate([(BLUE, "intersection: depth inside CAD"), (RED, "union: height outside CAD")]):
        cax = hdr.inset_axes([0.62 + 0.19 * j, 0.0, 0.16, 0.12])
        cm = LinearSegmentedColormap.from_list("c", [GREY, tint])
        cax.imshow(np.linspace(0, 1, 256)[None], cmap=cm, aspect="auto", extent=[0, CLIM, 0, 1])
        cax.set_yticks([]); cax.set_xticks([0, 0.05, 0.1, 0.15, 0.2]); cax.tick_params(labelsize=9)
        cax.set_title(lab + " [mm]", fontsize=10)
    # CAD row
    ax = fig.add_subplot(gs[1, 0]); ax.imshow(cad_img); ax.axis("off")
    ax.set_title("CAD reference", fontsize=13, weight="bold")
    ax = fig.add_subplot(gs[1, 1:]); ax.axis("off")
    ax.text(0.02, 0.6, f"V(CAD) inside the box = {rows[0][4]['ref']:.1f} mm³\n\n"
            "Each row below: the scan as aligned, the intersection solid, the union solid, and the volumes.",
            fontsize=13, va="center")
    for i, (s, im_s, im_i, im_u, V) in enumerate(rows):
        g = i + 2
        lab = names.get(s, s) + (f"  (#{a.ranks[i]} by IoU)" if i < len(a.ranks) else "")
        for j, (im, t) in enumerate([(im_s, "scan"), (im_i, "INTERSECTION  (CAD ∩ scan)"),
                                     (im_u, "UNION  (CAD ∪ scan)")]):
            ax = fig.add_subplot(gs[g, j]); ax.imshow(im); ax.axis("off")
            ax.set_title(t, fontsize=12, weight="bold" if j else "normal")
        ax = fig.add_subplot(gs[g, 3]); ax.axis("off")
        ax.text(0, 0.97, lab, fontsize=13, weight="bold", va="top", wrap=True)
        ax.text(0, 0.80,
                f"V(CAD)          {V['ref']:7.1f} mm³\n"
                f"V(scan)         {V['scan']:7.1f} mm³\n\n"
                f"V(intersection) {V['inter']:7.1f} mm³\n"
                f"  = CAD − blue  ({V['missing']:.1f} mm³ missing)\n\n"
                f"V(union)        {V['union']:7.1f} mm³\n"
                f"  = CAD + red   ({V['extra']:.1f} mm³ extra)\n",
                family="monospace", fontsize=12, va="top")
        ax = fig.add_subplot(gs[g, 4]); ax.axis("off")
        ax.text(0, 0.62, f"IoU = {V['inter']:.1f} / {V['union']:.1f}\n    = {V['iou']:.4f}",
                family="monospace", fontsize=17, weight="bold", va="top")
        ax.text(0, 0.30, f"lost to missing  {V['missing'] / V['union'] * 100:4.1f} %\n"
                         f"lost to extra    {V['extra'] / V['union'] * 100:4.1f} %",
                family="monospace", fontsize=12, va="top")
    fig.savefig(a.out, dpi=80, bbox_inches="tight"); print("wrote", a.out)


if __name__ == "__main__":
    main()
