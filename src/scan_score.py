#!/usr/bin/env python3
"""
scan_score.py — score a 3D scan against a reference mesh inside a region of interest (e.g. the head).

Pipeline
  1. Load reference + scan (STL/PLY/OBJ), guess units (mm / m / inch) from size.
  2. Global registration on the WHOLE object: normalise by RMS radius, FPFH features + RANSAC
     (several seeds, best kept), then multi-scale ICP that also fits a uniform scale.
  3. Optional local refine: rigid ICP on the region only (removes global warp/bend so the score
     reflects local detail, not alignment of the whole figure).
  4. Region of interest is a fixed axis-aligned box in REFERENCE coordinates, so every scan is
     judged on exactly the same piece of space (no need to cut meshes).
  5. Metrics inside the box:
       - volumetric IoU on a voxel grid; occupancy from the generalised winding number,
         so scans with holes / open bottoms still work
       - accuracy  (scan -> reference distance) mean / median / p95
       - completeness (reference -> scan distance) mean / median / p95
       - Chamfer distance, F-score at several tolerances (precision/recall of surface points)
       - fitted scale factor (scale error of the scanner) and RMS of the alignment
  6. Writes JSON + a deviation heat-map PNG of the region.

Usage
  python3 scan_score.py REF.stl SCAN.stl [SCAN2.stl ...] --roi xmin xmax ymin ymax zmin zmax
         [--voxel 0.1] [--fix-scale] [--local] [--out results/]
"""
import argparse, json, os, sys, time
import numpy as np
import trimesh, igl, open3d as o3d
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from refine7 import refine7

# head of OpenScanBenchy_reference.stl (helmet, horns, face); reference coords, mm
DEFAULT_ROI = [113.0, 137.0, 95.0, 118.0, 42.0, 62.0]


def load_mesh(path):
    m = trimesh.load(path, force="mesh", process=True)
    m.remove_unreferenced_vertices()
    return m


def guess_unit_scale(ref, scan):
    """Return factor that brings scan to reference units (mm), from bbox diagonal ratio."""
    r = np.linalg.norm(ref.extents) / np.linalg.norm(scan.extents)
    for f in (1.0, 1000.0, 25.4, 10.0, 0.1, 0.001):
        if 0.6 < r / f < 1.6:
            return f
    return 1.0


def to_pcd(pts, normals=None):
    p = o3d.geometry.PointCloud(o3d.utility.Vector3dVector(pts))
    if normals is not None:
        p.normals = o3d.utility.Vector3dVector(normals)
    return p


def sample(mesh, n, seed=0):
    pts, fi = trimesh.sample.sample_surface(mesh, n, seed=seed)
    return pts, mesh.face_normals[fi]


def fpfh(pcd, r):
    pcd.estimate_normals(o3d.geometry.KDTreeSearchParamHybrid(radius=2 * r, max_nn=30))
    return o3d.pipelines.registration.compute_fpfh_feature(
        pcd, o3d.geometry.KDTreeSearchParamHybrid(radius=5 * r, max_nn=100))


def register(ref, scan, fix_scale=False, seeds=3, log=print):
    """Return 4x4 similarity transform mapping scan -> ref, and diagnostics."""
    reg = o3d.pipelines.registration
    rp, rn = sample(ref, 60000, 1)
    sp, sn = sample(scan, 60000, 2)
    rc, sc = rp.mean(0), sp.mean(0)
    rs = np.sqrt(((rp - rc) ** 2).sum(1).mean())
    ss = np.sqrt(((sp - sc) ** 2).sum(1).mean())
    s0 = 1.0 if fix_scale else rs / ss
    # normalise scan into ref scale, both centred
    N = np.eye(4); N[:3, :3] *= s0; N[:3, 3] = -sc * s0
    R0 = np.eye(4); R0[:3, 3] = -rc
    A = to_pcd(sp * s0 - sc * s0)
    B = to_pcd(rp - rc)
    vox = rs / 25.0                                    # ~0.6 mm for the 45 mm figurine
    Ad, Bd = A.voxel_down_sample(vox), B.voxel_down_sample(vox)
    Af, Bf = fpfh(Ad, vox), fpfh(Bd, vox)
    best = None
    for k in range(seeds):
        o3d.utility.random.seed(k)
        r = reg.registration_ransac_based_on_feature_matching(
            Ad, Bd, Af, Bf, True, 1.5 * vox,
            reg.TransformationEstimationPointToPoint(False), 3,
            [reg.CorrespondenceCheckerBasedOnEdgeLength(0.9),
             reg.CorrespondenceCheckerBasedOnDistance(1.5 * vox)],
            reg.RANSACConvergenceCriteria(100000, 0.999))
        # quick ICP polish to rank candidates fairly
        r2 = reg.registration_icp(Ad, Bd, 2 * vox, r.transformation,
                                  reg.TransformationEstimationPointToPoint(False))
        if best is None or (r2.fitness, -r2.inlier_rmse) > (best.fitness, -best.inlier_rmse):
            best = r2
    T = best.transformation
    M0 = np.linalg.inv(R0) @ T @ N                      # scan -> ref, rigid at RMS scale
    rp2, rn2 = sample(ref, 200000, 11)
    sp2, sn2 = sample(scan, 200000, 12)
    M, rmse, frac = refine7(rp2, rn2, sp2, sn2, M0, fix_scale=fix_scale,
                            dists=(4 * vox, 2 * vox, vox, vox / 2, vox / 4))
    scale = np.cbrt(abs(np.linalg.det(M[:3, :3])))
    log(f"   global: inliers {frac:.3f}  rmse {rmse:.4f} mm  scale {scale:.5f}")
    return M, dict(global_inliers=float(frac), global_rmse=float(rmse), scale=float(scale),
                   ransac_fitness=float(best.fitness))


def in_box(p, roi, pad=0.0):
    x0, x1, y0, y1, z0, z1 = roi
    return ((p[:, 0] >= x0 - pad) & (p[:, 0] <= x1 + pad) & (p[:, 1] >= y0 - pad) &
            (p[:, 1] <= y1 + pad) & (p[:, 2] >= z0 - pad) & (p[:, 2] <= z1 + pad))


def local_refine(ref, scan_aligned, roi, log=print):
    """Rigid point-to-plane ICP using only the region (scale left as found globally)."""
    reg = o3d.pipelines.registration
    rp, rn = sample(ref, 400000, 3)
    sp, sn = sample(scan_aligned, 400000, 4)
    B = to_pcd(rp[in_box(rp, roi)], rn[in_box(rp, roi)])
    A = to_pcd(sp[in_box(sp, roi, 1.0)])
    T = np.eye(4)
    for d in (0.5, 0.25, 0.12):
        r = reg.registration_icp(A, B, d, T, reg.TransformationEstimationPointToPlane(),
                                 reg.ICPConvergenceCriteria(max_iteration=50))
        T = r.transformation
    log(f"   local : fitness {r.fitness:.3f}  rmse {r.inlier_rmse:.4f} mm  "
        f"moved {np.linalg.norm(T[:3,3]):.3f} mm")
    return T, dict(local_fitness=r.fitness, local_rmse=r.inlier_rmse)


def occupancy(mesh, Q):
    V = np.asarray(mesh.vertices, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)
    out = np.empty(len(Q))
    for i in range(0, len(Q), 2_000_000):
        out[i:i + 2_000_000] = igl.fast_winding_number(V, F, Q[i:i + 2_000_000])
    return out > 0.5


def surface_samples(mesh, roi, density=400.0, seed=0):
    """Area-uniform samples (≈density per mm²) of the part of the surface inside roi."""
    m = mesh.copy()
    c = m.triangles_center
    keep = in_box(c, roi, pad=0.5)
    m.update_faces(keep); m.remove_unreferenced_vertices()
    n = int(m.area * density)
    p, fi = trimesh.sample.sample_surface(m, n, seed=seed)
    k = in_box(p, roi)
    return p[k], m.face_normals[fi][k]


def dist_to_mesh(P, mesh):
    V = np.asarray(mesh.vertices, dtype=np.float64)
    F = np.asarray(mesh.faces, dtype=np.int64)
    d2, fi, C = igl.point_mesh_squared_distance(P, V, F)
    return np.sqrt(d2), C


_CACHE = {}

def score(ref, scan_ref_frame, roi, voxel, taus=(0.05, 0.1, 0.2, 0.5)):
    res = {}
    key = (id(ref), tuple(roi), voxel)
    # --- volumetric IoU on a grid over the box
    x0, x1, y0, y1, z0, z1 = roi
    gx = np.arange(x0 + voxel / 2, x1, voxel)
    gy = np.arange(y0 + voxel / 2, y1, voxel)
    gz = np.arange(z0 + voxel / 2, z1, voxel)
    Q = np.stack(np.meshgrid(gx, gy, gz, indexing="ij"), -1).reshape(-1, 3)
    if key not in _CACHE:
        pr, nr = surface_samples(ref, roi, seed=5)
        _CACHE[key] = (occupancy(ref, Q), pr)
    occ_r, pr = _CACHE[key]
    occ_s = occupancy(scan_ref_frame, Q)
    inter, union = (occ_r & occ_s).sum(), (occ_r | occ_s).sum()
    res["iou"] = float(inter / union)
    res["dice"] = float(2 * inter / (occ_r.sum() + occ_s.sum()))
    res["vol_ref_mm3"] = float(occ_r.sum() * voxel ** 3)
    res["vol_scan_mm3"] = float(occ_s.sum() * voxel ** 3)
    res["voxel_mm"] = voxel
    res["grid"] = [len(gx), len(gy), len(gz)]
    # --- surface metrics (distances to the FULL other surface: no edge effect at box walls)
    ps, _ = surface_samples(scan_ref_frame, roi, seed=6)
    d_s2r, C = dist_to_mesh(ps, ref)        # accuracy
    d_r2s, _ = dist_to_mesh(pr, scan_ref_frame)  # completeness
    # signed deviation of scan points (+ = scan outside reference)
    sign = np.sign(0.5 - occupancy(ref, ps).astype(float))
    res["accuracy_mean"] = float(d_s2r.mean())
    res["accuracy_median"] = float(np.median(d_s2r))
    res["accuracy_p95"] = float(np.percentile(d_s2r, 95))
    res["completeness_mean"] = float(d_r2s.mean())
    res["completeness_median"] = float(np.median(d_r2s))
    res["completeness_p95"] = float(np.percentile(d_r2s, 95))
    res["chamfer_mm"] = float((d_s2r.mean() + d_r2s.mean()) / 2)
    for t in taus:
        P = (d_s2r < t).mean(); R = (d_r2s < t).mean()
        res[f"fscore@{t}"] = float(2 * P * R / (P + R + 1e-12))
        res[f"precision@{t}"] = float(P); res[f"recall@{t}"] = float(R)
    res["n_surface_samples"] = [len(ps), len(pr)]
    return res, (ps, d_s2r * sign, pr, d_r2s)


def heatmap(path, title, ps, sd, pr, dr, roi, clim=0.3):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    views = [("front (x-z)", 0, 2, 1, -1), ("side (y-z)", 1, 2, 0, 1), ("top (x-y)", 0, 1, 2, 1)]
    fig, axs = plt.subplots(2, 3, figsize=(15, 9.5))
    for row, (P, D, cmap, lab, lo) in enumerate([
            (ps, sd, "coolwarm", "scan→ref signed deviation [mm]", -clim),
            (pr, dr, "magma_r", "ref→scan distance (missing detail) [mm]", 0)]):
        for ax, (name, i, j, k, s) in zip(axs[row], views):
            o = np.argsort(s * P[:, k])               # painter's order: nearest drawn last
            sc = ax.scatter(P[o, i], P[o, j], c=D[o], s=0.3, cmap=cmap, vmin=lo, vmax=clim)
            ax.set_aspect("equal"); ax.set_title(name, fontsize=9)
            ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(sc, ax=axs[row].tolist(), shrink=0.8, label=lab)
    fig.suptitle(title, fontsize=11)
    fig.savefig(path, dpi=90); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref"); ap.add_argument("scans", nargs="+")
    ap.add_argument("--roi", type=float, nargs=6, default=DEFAULT_ROI)
    ap.add_argument("--voxel", type=float, default=0.1)
    ap.add_argument("--fix-scale", action="store_true",
                    help="do not fit scale (penalise scanner scale error)")
    ap.add_argument("--local", action="store_true", help="also refine alignment on the ROI only")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ref = load_mesh(a.ref)
    print(f"reference {a.ref}: {len(ref.faces)} faces, watertight={ref.is_watertight}")
    table = []
    for path in a.scans:
        t0 = time.time()
        name = os.path.splitext(os.path.basename(path))[0]
        print(f"\n== {name}")
        scan = load_mesh(path)
        if len(scan.faces) > 1_500_000:            # big scans: decimate for speed
            scan = scan.simplify_quadric_decimation(face_count=1_500_000)
        u = guess_unit_scale(ref, scan)
        if u != 1: scan.apply_scale(u); print(f"   unit factor {u}")
        M, info = register(ref, scan, a.fix_scale)
        S = scan.copy(); S.apply_transform(M)
        info["unit_factor"] = u
        variants = [("global", S)]
        if a.local:
            T, li = local_refine(ref, S, a.roi); info.update(li)
            S2 = S.copy(); S2.apply_transform(T); variants.append(("local", S2))
        rec = dict(scan=name, **info)
        for tag, mesh in variants:
            r, (ps, sd, pr, dr) = score(ref, mesh, a.roi, a.voxel)
            rec[tag] = r
            print(f"   [{tag}] IoU {r['iou']:.4f}  F@0.1 {r['fscore@0.1']:.3f}  "
                  f"acc {r['accuracy_mean']:.3f}  comp {r['completeness_mean']:.3f}  "
                  f"chamfer {r['chamfer_mm']:.3f} mm")
            heatmap(os.path.join(a.out, f"{name}_{tag}.png"),
                    f"{name} [{tag}]  IoU {r['iou']:.3f}  F@0.1mm {r['fscore@0.1']:.3f}  "
                    f"chamfer {r['chamfer_mm']:.3f} mm  scale {info['scale']:.4f}",
                    ps, sd, pr, dr, a.roi)
        S.export(os.path.join(a.out, f"{name}_aligned.ply"))
        rec["seconds"] = round(time.time() - t0, 1)
        table.append(rec)
        json.dump(table, open(os.path.join(a.out, "scores.json"), "w"), indent=1)
    # summary table
    key = "local" if a.local else "global"
    print(f"\n{'scan':40s} {'IoU':>7s} {'F@0.05':>7s} {'F@0.1':>7s} {'F@0.2':>7s} {'chamf':>7s} {'scale':>8s}")
    for r in sorted(table, key=lambda r: -r[key]["fscore@0.1"]):
        s = r[key]
        print(f"{r['scan'][:40]:40s} {s['iou']:7.4f} {s['fscore@0.05']:7.3f} {s['fscore@0.1']:7.3f} "
              f"{s['fscore@0.2']:7.3f} {s['chamfer_mm']:7.3f} {r['scale']:8.5f}")


if __name__ == "__main__":
    main()
