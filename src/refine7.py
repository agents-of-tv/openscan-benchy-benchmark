import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation as Rot

def _T(x):
    T = np.eye(4); T[:3,:3] = np.exp(x[6]) * Rot.from_rotvec(x[:3]).as_matrix(); T[:3,3] = x[3:6]; return T

def refine7(ref_p, ref_n, scn_p, scn_n, T0, fix_scale=False, dists=(2.0,1.0,0.5,0.3,0.2), n=15000, seed=0):
    """Symmetric point-to-plane 7-DOF (rot, trans, log-scale) robust fit; returns scan->ref 4x4."""
    rng = np.random.default_rng(seed)
    tr = cKDTree(ref_p)
    a = rng.choice(len(scn_p), min(n, len(scn_p)), replace=False)
    b = rng.choice(len(ref_p), min(n, len(ref_p)), replace=False)
    T = T0.copy()
    for d in dists:
        for _ in range(3):
            S = T[:3,:3]; s = np.cbrt(np.linalg.det(S)); R = S / s
            x0 = np.r_[Rot.from_matrix(R).as_rotvec(), T[:3,3], np.log(s)]
            P = scn_p[a] @ T[:3,:3].T + T[:3,3]
            dd, j = tr.query(P); ka = dd < d
            Pall = scn_p @ T[:3,:3].T + T[:3,3]; ts = cKDTree(Pall)
            dd2, k = ts.query(ref_p[b]); kb = dd2 < d
            pa, ra, na = scn_p[a][ka], ref_p[j[ka]], ref_n[j[ka]]
            rb, sb, nb = ref_p[b][kb], scn_p[k[kb]], scn_n[k[kb]]
            def res(x):
                if fix_scale: x = np.r_[x, 0.0]
                M = _T(x); Rm = M[:3,:3] / np.exp(x[6])
                r1 = ((pa @ M[:3,:3].T + M[:3,3] - ra) * na).sum(1)
                r2 = ((rb - (sb @ M[:3,:3].T + M[:3,3])) * (nb @ Rm.T)).sum(1)
                return np.r_[r1, r2]
            sol = least_squares(res, x0[:6] if fix_scale else x0, loss='soft_l1', f_scale=d/4)
            xs = np.r_[sol.x, 0.0] if fix_scale else sol.x
            T = _T(xs)
    rmse = np.sqrt(np.mean(res(sol.x)**2)); frac = (ka.mean() + kb.mean())/2
    return T, rmse, frac
