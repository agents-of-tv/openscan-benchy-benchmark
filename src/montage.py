#!/usr/bin/env python3
"""
montage.py — one tall PNG ranking scans by F@0.1 (local alignment).

Row = scanner name | shaded render of the head of the aligned scan | deviation heat map
      (the <scan>_heat.png written by scan_score.py) | IoU / F@0.1 / Chamfer / scale.
Row 0 = CAD reference head.

Usage
  python3 montage.py REF.stl RESULTS_DIR --names names.json --out ranking.png
  names.json (optional): {"scan_stem": "Scanner — by", ...}
"""
import argparse, gc, json, os, sys
import numpy as np
import trimesh
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scan_score import DEFAULT_ROI, in_box

# view: azimuth/elevation in degrees around the head box centre (reference coords)
AZ, EL = 0.0, 15.0
PX = 520            # render size (square, pixels)


def view_basis(az, el):
    a, e = np.radians(az), np.radians(el)
    d = np.array([np.cos(e) * np.sin(a), -np.cos(e) * np.cos(a), np.sin(e)])  # camera->-d
    up = np.array([0, 0, 1.0])
    r = np.cross(up, d); r /= np.linalg.norm(r)
    u = np.cross(d, r)
    return r, u, d          # screen x, screen y, towards viewer


def render_head(mesh, roi=DEFAULT_ROI, az=AZ, el=EL, px=PX, pad=1.0, face_rgb=None):
    """Point-splat z-buffer render with two-sided Lambert + specular shading.
    face_rgb: optional (n_faces, 3) base colours in 0..1 (default: uniform grey)."""
    m = mesh.copy()
    keep = in_box(m.triangles_center, roi, pad=pad)
    if face_rgb is not None:
        face_rgb = np.asarray(face_rgb, float)[keep]
    m.update_faces(keep); m.remove_unreferenced_vertices()
    img = np.full((px, px, 3), 255, np.uint8)
    if len(m.faces) == 0:
        return img
    r, u, d = view_basis(az, el)
    c = np.array([(roi[0] + roi[1]) / 2, (roi[2] + roi[3]) / 2, (roi[4] + roi[5]) / 2])
    corners = np.array([[x, y, z] for x in roi[:2] for y in roi[2:4] for z in roi[4:]]) - c
    half = max(np.abs(corners @ r).max(), np.abs(corners @ u).max()) * 1.02
    mm_px = 2 * half / px
    n = int(m.area / (0.35 * mm_px) ** 2)           # ~8 samples per pixel
    n = min(n, 12_000_000)
    # z-buffer in chunks of 1M samples so memory stays small for dense / noisy scans
    D = np.full(px * px, -np.inf); NR = np.zeros((px * px, 3)); BC = np.zeros((px * px, 3))
    rng_seed = 0
    for n0 in range(0, n, 1_000_000):
        p, fi = trimesh.sample.sample_surface(m, min(1_000_000, n - n0), seed=rng_seed); rng_seed += 1
        k = in_box(p, roi)
        p, fi = p[k] - c, fi[k]
        sx = ((p @ r + half) / mm_px).astype(int)
        sy = ((half - p @ u) / mm_px).astype(int)
        z = p @ d
        ok = (sx >= 0) & (sx < px) & (sy >= 0) & (sy < px)
        idx, z, fi = sy[ok] * px + sx[ok], z[ok], fi[ok]
        o = np.lexsort((-z, idx))                   # per pixel, nearest (largest z) first
        idx, z, fi = idx[o], z[o], fi[o]
        first = np.r_[True, idx[1:] != idx[:-1]]
        idx, z, fi = idx[first], z[first], fi[first]
        win = z > D[idx]
        idx, fi = idx[win], fi[win]
        D[idx] = z[win]; NR[idx] = m.face_normals[fi]
        BC[idx] = np.array([0.72, 0.74, 0.78]) if face_rgb is None else face_rgb[fi]
    idx = np.flatnonzero(np.isfinite(D))
    nr, base = NR[idx], BC[idx]
    del m
    # two-sided: flip normals facing away from the viewer
    nr = nr * np.sign(nr @ d + 1e-9)[:, None]
    L1 = d * 0.6 + u * 0.6 + r * -0.4; L1 /= np.linalg.norm(L1)
    L2 = d * 0.7 + r * 0.7 - u * 0.2;  L2 /= np.linalg.norm(L2)
    lam = 0.18 + 0.62 * np.clip(nr @ L1, 0, 1) + 0.25 * np.clip(nr @ L2, 0, 1)
    h = L1 + d; h /= np.linalg.norm(h)
    spec = 0.25 * np.clip(nr @ h, 0, 1) ** 40
    col = np.clip(lam[:, None] * base + spec[:, None], 0, 1)
    flat = img.reshape(-1, 3)
    flat[idx] = (col * 255).astype(np.uint8)
    # close pinholes inside the silhouette by copying the nearest rendered pixel
    from scipy.ndimage import binary_closing, distance_transform_edt
    fg = np.zeros(px * px, bool); fg[idx] = True; fg = fg.reshape(px, px)
    holes = binary_closing(fg, iterations=2) & ~fg
    if holes.any():
        _, (iy, ix) = distance_transform_edt(~fg, return_indices=True)
        img[holes] = img[iy[holes], ix[holes]]
    return img


def font(sz, bold=False):
    for f in (["DejaVuSans-Bold.ttf"] if bold else ["DejaVuSans.ttf"]):
        for d in ("/usr/share/fonts/dejavu-sans-fonts", "/usr/share/fonts/truetype/dejavu",
                  "/usr/share/fonts/dejavu"):
            if os.path.exists(os.path.join(d, f)):
                return ImageFont.truetype(os.path.join(d, f), sz)
    return ImageFont.load_default(sz)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref"); ap.add_argument("results")
    ap.add_argument("--names"); ap.add_argument("--out", default="ranking.png")
    ap.add_argument("--roi", type=float, nargs=6, default=DEFAULT_ROI)
    ap.add_argument("--title", default="head region")
    ap.add_argument("--sort", choices=["fscore@0.1", "iou"], default="fscore@0.1",
                    help="metric to rank by (shown large in each row)")
    ap.add_argument("--notes", help='json {"scan_stem": "short note shown in the row"}')
    ap.add_argument("--ref-results", help="scan_score.py output dir of the reference scored vs itself")
    a = ap.parse_args()
    names = json.load(open(a.names)) if a.names else {}
    notes = json.load(open(a.notes)) if a.notes else {}
    table = json.load(open(os.path.join(a.results, "scores.json")))
    table.sort(key=lambda r: -r["local"][a.sort])
    big = "IoU" if a.sort == "iou" else "F@0.1"
    sort_label = "IoU" if a.sort == "iou" else "F-score @ 0.1 mm"

    H = PX + 20
    HEAT_W = int(1.75 * (H - 20))
    NAME_W, MET_W = 430, 330
    W = NAME_W + PX + HEAT_W + MET_W + 50
    HDR = 110
    ref_r, ref_heat = None, None
    if a.ref_results:
        ref_r = json.load(open(os.path.join(a.ref_results, "scores.json")))[0]
        ref_heat = os.path.join(a.ref_results, f"{ref_r['scan']}_heat.png")
    rows = [("CAD reference", a.ref, ref_heat, ref_r)]
    for r in table:
        rows.append((names.get(r["scan"], r["scan"]),
                     os.path.join(a.results, f"{r['scan']}_aligned.ply"),
                     os.path.join(a.results, f"{r['scan']}_heat.png"), r))
    canvas = Image.new("RGB", (W, HDR + H * len(rows)), "white")
    dr = ImageDraw.Draw(canvas)
    dr.text((20, 18), f"OpenScanBenchy — {a.title}, sorted by {sort_label} (local alignment)",
            fill="black", font=font(34, True))
    dr.text((20, 64), f"box {a.roi} mm, reference coords · scale fitted (7-DOF) · "
            "heat maps: top = scan→ref signed deviation (±0.3 mm), bottom = ref→scan missing detail",
            fill="#444", font=font(19))
    ref_mesh = None
    for i, (label, mesh_path, heat, r) in enumerate(rows):
        y = HDR + i * H
        dr.line([0, y, W, y], fill="#ccc", width=2)
        dr.text((20, y + 20), f"#{i}", fill="#888", font=font(40, True))
        words, line, lines = label.split(), "", []
        for w in words:
            if dr.textlength(line + " " + w, font=font(28, True)) > NAME_W - 40 and line:
                lines.append(line); line = w
            else:
                line = (line + " " + w).strip()
        lines.append(line)
        for j, ln in enumerate(lines):
            dr.text((20, y + 80 + j * 36), ln, fill="black", font=font(28, True))
        try:
            m = trimesh.load(mesh_path, force="mesh", process=False)
            canvas.paste(Image.fromarray(render_head(m, roi=a.roi)), (NAME_W, y + 10))
            del m
            gc.collect()    # trimesh meshes hold reference cycles; free each before the next
        except Exception as e:
            dr.text((NAME_W + 20, y + 40), f"render failed: {e}"[:60], fill="red", font=font(18))
        if heat and os.path.exists(heat):
            hm = Image.open(heat).convert("RGB")
            hm = hm.crop((0, 40, hm.width, hm.height))       # drop suptitle (already in metrics)
            nz = np.argwhere(np.asarray(hm).min(2) < 245)    # trim white margins
            (y0, x0), (y1, x1) = nz.min(0), nz.max(0)
            hm = hm.crop((x0 - 4, y0 - 4, x1 + 5, y1 + 5))
            f = min(HEAT_W / hm.width, (H - 20) / hm.height)
            hm = hm.resize((int(hm.width * f), int(hm.height * f)), Image.LANCZOS)
            canvas.paste(hm, (NAME_W + PX + 20, y + 10 + (H - 20 - hm.height) // 2))
        x = NAME_W + PX + HEAT_W + 40
        if r is None:
            met = [("IoU", "—"), ("F@0.1", "—"), ("Chamfer", "—"), ("scale", "—")]
        else:
            s = r["local"]
            met = [("IoU", f"{s['iou']:.4f}"), ("F@0.1", f"{s['fscore@0.1']:.3f}"),
                   ("Chamfer", f"{s['chamfer_mm']:.3f} mm"), ("scale", f"{r['scale']:.4f}")]
        if r is not None and r["scan"] in notes:
            yy = y + H - 30 - 26 * len(notes[r["scan"]].split("\n"))
            dr.text((20, yy - 34), "⚠ note", fill="#c62828", font=font(24, True))
            for j, ln in enumerate(notes[r["scan"]].split("\n")):
                dr.text((20, yy + j * 26), ln, fill="#c62828", font=font(20))
        elif r is not None and (r.get("global_inliers", 1) < 0.2 or abs(r["scale"] - 1) > 0.05):
            dr.text((20, y + H - 90), "⚠ registration suspect", fill="#c62828", font=font(24, True))
            dr.text((20, y + H - 58), f"inliers {r.get('global_inliers', float('nan')):.2f} · scale {r['scale']:.3f}",
                    fill="#c62828", font=font(20))
        for j, (k, v) in enumerate(met):
            dr.text((x, y + 60 + j * 100), k, fill="#666", font=font(24))
            dr.text((x, y + 90 + j * 100), v, fill="black",
                    font=font(40 if k == big else 32, True))
    canvas.save(a.out, optimize=True)
    print(f"wrote {a.out}  {canvas.size}")


if __name__ == "__main__":
    main()
