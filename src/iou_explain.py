#!/usr/bin/env python3
"""
iou_explain.py — show how volumetric IoU is computed for a few scans in one region.

Same steps as scan_score.score(): a voxel grid (0.1 mm) fills the box; each voxel centre is
"inside" a mesh if its generalised winding number > 0.5. Then
  intersection = voxels inside BOTH,  union = voxels inside EITHER,
  IoU = V(intersection) / V(union) = V(both) / (V(both) + V(ref only) + V(scan only)).

Usage
  python3 iou_explain.py REF.stl REGION_DIR scan1 scan2 ... --roi ... --names names.json --out iou_explain.png
"""
import argparse, json, os, sys
import numpy as np, trimesh
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scan_score as S
from montage import render_head

# voxel classes: 0 outside both, 1 both (intersection), 2 ref only (missing in scan), 3 scan only (extra)
CMAP = ListedColormap(["white", "#b8bcc4", "#1f6fd1", "#e0362c"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref"); ap.add_argument("region_dir"); ap.add_argument("scans", nargs="+")
    ap.add_argument("--roi", type=float, nargs=6, required=True)
    ap.add_argument("--voxel", type=float, default=0.1)
    ap.add_argument("--slice-x", type=float, default=123.0, help="side section through the face")
    ap.add_argument("--slice-z", type=float, default=50.0, help="horizontal section")
    ap.add_argument("--names"); ap.add_argument("--ranks", nargs="*", default=[])
    ap.add_argument("--out", default="iou_explain.png")
    a = ap.parse_args()
    names = json.load(open(a.names)) if a.names else {}
    roi, v = a.roi, a.voxel
    gx = np.arange(roi[0] + v / 2, roi[1], v); gy = np.arange(roi[2] + v / 2, roi[3], v)
    gz = np.arange(roi[4] + v / 2, roi[5], v)
    Q = np.stack(np.meshgrid(gx, gy, gz, indexing="ij"), -1).reshape(-1, 3)
    shp = (len(gx), len(gy), len(gz))
    ref = S.load_mesh(a.ref)
    occ_r = S.occupancy(ref, Q).reshape(shp)
    ix = int(np.argmin(abs(gx - a.slice_x))); iz = int(np.argmin(abs(gz - a.slice_z)))
    vv = v ** 3
    ext_xz = [roi[0], roi[1], roi[4], roi[5]]

    rows = []
    for s in a.scans:
        m = trimesh.load(os.path.join(a.region_dir, f"{s}_aligned.ply"), force="mesh", process=False)
        occ_s = S.occupancy(m, Q).reshape(shp)
        both, r_only, s_only = occ_r & occ_s, occ_r & ~occ_s, ~occ_r & occ_s
        cls = np.zeros(shp, np.uint8); cls[both] = 1; cls[r_only] = 2; cls[s_only] = 3
        V = dict(ref=occ_r.sum() * vv, scan=occ_s.sum() * vv, inter=both.sum() * vv,
                 union=(occ_r | occ_s).sum() * vv, missing=r_only.sum() * vv, extra=s_only.sum() * vv)
        V["iou"] = V["inter"] / V["union"]
        rows.append((s, m, cls, V))
        print(s, {k: round(float(x), 4) for k, x in V.items()}, flush=True)

    nC = 5
    fig = plt.figure(figsize=(nC * 4.6, 1.6 + 4.9 * len(rows)))
    gs = fig.add_gridspec(len(rows) + 1, nC, height_ratios=[0.33] + [1] * len(rows),
                          width_ratios=[1, 1, 0.62, 1.1, 1.25], hspace=0.28, wspace=0.12)
    hdr = fig.add_subplot(gs[0, :]); hdr.axis("off")
    hdr.text(0, 0.95, "How volumetric IoU is computed — front of head box "
             f"x {roi[0]:g}–{roi[1]:g}, y {roi[2]:g}–{roi[3]:g}, z {roi[4]:g}–{roi[5]:g} mm, "
             f"voxel {v:g} mm ({np.prod(shp)/1e6:.1f} M cells)", fontsize=15, weight="bold", va="top")
    hdr.text(0, 0.45,
             "Each 0.1 mm cell is 'inside' a mesh if its winding number > 0.5 (holes are bridged, so open scans still have a solid).\n"
             "grey = inside both (INTERSECTION)    blue = inside CAD only (scan missing material)    "
             "red = inside scan only (scan has extra material)\n"
             "UNION = grey + blue + red.     IoU = V(intersection) / V(union) = grey / (grey + blue + red)",
             fontsize=12, va="top", family="monospace")
    for i, (s, m, cls, V) in enumerate(rows):
        lab = names.get(s, s) + (f"   (#{a.ranks[i]} by IoU)" if i < len(a.ranks) else "")
        ax = fig.add_subplot(gs[i + 1, 0]); ax.imshow(render_head(m, roi=roi, px=420)); ax.axis("off")
        # front view: thickness (mm) of extra / missing material along y (view direction)
        ax = fig.add_subplot(gs[i + 1, 1])
        extra = (cls == 3).sum(1).T * v; miss = (cls == 2).sum(1).T * v; inside = (cls == 1).any(1).T
        img = np.ones(extra.shape + (3,))
        img[inside] = [0.82, 0.83, 0.86]
        k = np.clip(extra / 0.5, 0, 1)[..., None]; img = img * (1 - k) + k * np.array([0.88, 0.21, 0.17])
        k = np.clip(miss / 0.5, 0, 1)[..., None]; img = img * (1 - k) + k * np.array([0.12, 0.44, 0.82])
        ax.imshow(img, origin="lower", extent=ext_xz)
        ax.axvline(a.slice_x, color="k", lw=0.6, ls="--"); ax.axhline(a.slice_z, color="k", lw=0.6, ls=":")
        ax.set_title("front view: where volume differs\n(colour = thickness along y, saturates at 0.5 mm)", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        # side section at x = slice_x
        ax = fig.add_subplot(gs[i + 1, 2])
        ax.imshow(cls[ix].T, origin="lower", cmap=CMAP, vmin=0, vmax=3, interpolation="nearest",
                  extent=[roi[2], roi[3], roi[4], roi[5]])
        ax.set_title(f"section x = {a.slice_x:g} mm\n(face on the left)", fontsize=9); ax.set_xticks([]); ax.set_yticks([])
        # horizontal section at z = slice_z
        ax = fig.add_subplot(gs[i + 1, 3])
        ax.imshow(cls[:, :, iz].T, origin="lower", cmap=CMAP, vmin=0, vmax=3, interpolation="nearest",
                  extent=[roi[0], roi[1], roi[2], roi[3]])
        ax.set_title(f"section z = {a.slice_z:g} mm (seen from above,\nface at bottom)", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        # numbers
        ax = fig.add_subplot(gs[i + 1, 4]); ax.axis("off")
        ax.text(0, 1.08, lab, fontsize=13, weight="bold", va="top", transform=ax.transAxes)
        t = (f"V(CAD)            {V['ref']:7.1f} mm³\n"
             f"V(scan)           {V['scan']:7.1f} mm³\n\n"
             f"intersection      {V['inter']:7.1f} mm³  grey\n"
             f"  CAD only        {V['missing']:7.1f} mm³  blue\n"
             f"  scan only       {V['extra']:7.1f} mm³  red\n"
             f"union             {V['union']:7.1f} mm³\n"
             f"  = grey+blue+red\n\n"
             f"IoU = {V['inter']:.1f} / {V['union']:.1f}\n"
             f"    = {V['iou']:.4f}\n\n"
             f"1 − IoU = (blue+red)/union\n"
             f"  blue {V['missing']/V['union']*100:4.1f}%  red {V['extra']/V['union']*100:4.1f}%")
        ax.text(0, 0.98, t, family="monospace", fontsize=11.5, va="top")
    fig.savefig(a.out, dpi=80, bbox_inches="tight"); print("wrote", a.out)


if __name__ == "__main__":
    main()
