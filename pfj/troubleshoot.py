"""Troubleshooting tools for models that fail in Abaqus. NOT part of the normal run: they are
only used through their own commands, when a job fails (see docs/TROUBLESHOOTING.md).

  fix-condyles      problem 1: excessively distorted femoral cartilage elements where the
                    condyles touch the tibial plane -> smooth the femoral cartilage STL there
  fix-pfcartilage   problem 2: excessively distorted elements between patellar and femoral
                    cartilage -> smooth the patellar cartilage STL and the trochlear part of
                    the femoral cartilage STL
  fix-penetration   problem 3: patellar cartilage already inside the femoral cartilage at
                    the start -> move the patella anteriorly until it is just out

Problems 1 and 2 come from a cartilage surface that is not smooth enough (segmentation
steps, ridges, small bumps): Sculpt then makes badly shaped hexahedra there, and those
elements collapse when they are squeezed in contact. The fix is applied to the geometry
(STL), the original STL is kept in <patient folder>/troubleshoot_backup/, and the patient is then
meshed again (sculpt) and rebuilt. Only the articular side of the cartilage is smoothed: the
cartilage-bone side is left exactly where it is.
"""
import json
import os
import shutil

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from . import io, mesh

BACKUP = "troubleshoot_backup"


# --------------------------------------------------------------------------- helpers
def _axes(cfg):
    """Femur axes from a previous build (pfj_meta.json), else the scan axes (LPS)."""
    for var in [cfg.get("variant") or "NoTTO", "NoTTO"]:
        p = os.path.join(cfg["out_root"], var, "pfj_meta.json")
        if os.path.exists(p):
            m = json.load(open(p))
            return {k: np.asarray(v, float) for k, v in m["femur_axes"].items()}, \
                np.asarray(m["femur_origin"], float)
    return {"x": np.array([-1.0, 0, 0]), "y": np.array([0, -1.0, 0]),
            "z": np.array([0, 0, 1.0])}, None


def _backup(path, case_dir):
    d = os.path.join(case_dir, BACKUP)
    os.makedirs(d, exist_ok=True)
    dst = os.path.join(d, os.path.basename(path))
    if not os.path.exists(dst):                    # keep the very first original
        shutil.copy2(path, dst)
        print("  original kept in %s" % dst)
    else:
        print("  original already kept in %s (not overwritten)" % dst)
    return dst


def _write_stl(path, nodes, tris):
    v = nodes[tris]
    n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
    ln = np.linalg.norm(n, axis=1)
    n = n / np.where(ln > 0, ln, 1.0)[:, None]
    name = os.path.splitext(os.path.basename(path))[0]
    with open(path, "w") as f:
        f.write("solid %s\n" % name)
        for t, nn in zip(v, n):
            f.write("  facet normal %.7e %.7e %.7e\n    outer loop\n" % tuple(nn))
            for p in t:
                f.write("      vertex %.7e %.7e %.7e\n" % tuple(p))
            f.write("    endloop\n  endfacet\n")
        f.write("endsolid %s\n" % name)


def taubin(nodes, tris, weight, iterations=10, lam=0.5, mu=-0.53):
    """Volume-preserving (Taubin) smoothing; weight (0..1) per vertex limits where it acts."""
    n = len(nodes)
    e = np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    A = sparse.coo_matrix((np.ones(len(e) * 2), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])),
                          shape=(n, n)).tocsr()
    A.data[:] = 1.0
    deg = np.asarray(A.sum(1)).ravel()
    deg[deg == 0] = 1
    W = sparse.diags(1.0 / deg) @ A
    X = nodes.copy()
    w = weight[:, None]
    for _ in range(iterations):
        X = X + lam * w * (W @ X - X)
        X = X + mu * w * (W @ X - X)
    return X


def _region_weight(core, nodes, taper=3.0):
    """1 inside the core region, fading to 0 within `taper` mm around it."""
    if not core.any():
        return core.astype(float)
    d, _ = cKDTree(nodes[core]).query(nodes)
    return np.clip(1.0 - d / taper, 0.0, 1.0)


def _articular_only(cart_nodes, bone_stl, keep_mm=0.5):
    """Cartilage STL vertices that are NOT on the cartilage-bone side."""
    bone = io.stl_points(bone_stl)
    d, _ = cKDTree(bone).query(cart_nodes)
    return d > keep_mm


def hex_quality(part, region_xyz=None, radius=None):
    """Minimum scaled Jacobian of each cartilage hex (1 = perfect cube, <0.2 = poor,
    <=0 = inverted). Optionally only the elements near region_xyz."""
    X = part.xyz[part._idx[part.cart[:, 1:]]]                     # (m,8,3)
    nb = {0: (1, 3, 4), 1: (2, 0, 5), 2: (3, 1, 6), 3: (0, 2, 7),
          4: (7, 5, 0), 5: (4, 6, 1), 6: (5, 7, 2), 7: (6, 4, 3)}
    q = np.full(len(X), np.inf)
    for c, (a, b, d) in nb.items():
        e1, e2, e3 = X[:, a] - X[:, c], X[:, b] - X[:, c], X[:, d] - X[:, c]
        for e in (e1, e2, e3):
            e /= np.maximum(np.linalg.norm(e, axis=1), 1e-12)[:, None]
        q = np.minimum(q, np.einsum("ij,ij->i", np.cross(e1, e2), e3))
    cen = X.mean(1)
    if region_xyz is not None:
        d, _ = cKDTree(region_xyz).query(cen)
        sel = d < radius
        return q[sel], cen[sel]
    return q, cen


def _report_quality(label, q, cen):
    if not len(q):
        print("  %s: no elements in the region" % label)
        return
    worst = np.argsort(q)[:5]
    print("  %s: %d cartilage elements, min scaled Jacobian %.2f, %d below 0.2, %d below 0.1"
          % (label, len(q), q.min(), (q < 0.2).sum(), (q < 0.1).sum()))
    print("    worst elements at %s" % "; ".join(str(np.round(cen[i], 1).tolist()) for i in worst))


def _smooth_stl(cfg, key, core_fn, iterations, label):
    """Smooth one cartilage STL where core_fn(nodes) is True (articular side only)."""
    f = cfg["files"]
    path = f[key]
    bone_key = key.replace("_cart_", "_bone_")
    print("%s: %s" % (label, os.path.basename(path)))
    nodes, tris = io.stl_mesh(path)       # current STL: running again smooths further
    art = _articular_only(nodes, f[bone_key])
    core = core_fn(nodes) & art
    w = _region_weight(core, nodes) * art
    X = taubin(nodes, tris, w, iterations)
    mv = np.linalg.norm(X - nodes, axis=1)
    print("  %d of %d vertices smoothed (%d iterations); moved mean %.3f mm, max %.3f mm"
          % ((w > 0).sum(), len(nodes), iterations, mv[w > 0].mean() if (w > 0).any() else 0,
             mv.max()))
    _backup(path, cfg["case_dir"])
    _write_stl(path, X, tris)
    print("  smoothed STL written to %s" % path)
    return mv.max()


def _load_parts(cfg, which=("femur", "patella")):
    f = cfg["files"]
    out = {}
    for k in which:
        p = f["%s_mesh" % k]
        out[k] = mesh.load_part(p, k) if p else None
    return out


NEXT_REMESH = """
Next (the femur/patella must be meshed again from the smoothed STL):
  python -m pfj sculpt "%(case)s" --new-sculpt-inputs
  python -m pfj build  "%(case)s"
  python -m pfj run    "%(case)s"
Before `run`, check qc_model.png. To undo: copy the files in %(backup)s back into the
patient folder (overwrite), then sculpt / build again."""


# --------------------------------------------------------------------------- problem 1
def fix_condyles(cfg, depth=8.0, iterations=10, check_only=False):
    """Distal femoral condyles (where the tibial plane pushes): the lowest `depth` mm of the
    femoral cartilage along the femur z axis."""
    ax, _ = _axes(cfg)
    z = ax["z"]
    parts = _load_parts(cfg, ("femur",))
    if parts["femur"] is not None:
        P = parts["femur"]
        cart_xyz = P.coords(np.unique(P.cart[:, 1:]))
        low = cart_xyz[(cart_xyz @ z) < (cart_xyz @ z).min() + depth]
        _report_quality("current femur mesh, condyles", *hex_quality(P, low, 1.5))
    if check_only:
        return

    def core(nodes):
        hz = nodes @ z
        return hz < hz.min() + depth
    _smooth_stl(cfg, "femur_cart_stl", core, iterations, "Smoothing femoral cartilage (condyles)")
    print(NEXT_REMESH % {"case": cfg["case_dir"],
                         "backup": os.path.join(cfg["case_dir"], BACKUP)})


# --------------------------------------------------------------------------- problem 2
def fix_pfcartilage(cfg, iterations=10, femur_region="trochlea", check_only=False):
    """Patellar cartilage (whole articular side) + femoral cartilage of the trochlea (the
    part in front of the epicondyle line, where the patella slides from 0 to 90 deg)."""
    ax, origin = _axes(cfg)
    y = ax["y"]
    parts = _load_parts(cfg)
    if origin is None and parts["femur"] is not None:
        origin = parts["femur"].xyz.mean(0)
    if parts["patella"] is not None:
        P = parts["patella"]
        _report_quality("current patella mesh, cartilage", *hex_quality(P))
    if parts["femur"] is not None and origin is not None:
        F = parts["femur"]
        cx = F.coords(np.unique(F.cart[:, 1:]))
        tro = cx[(cx - origin) @ y > 0]
        _report_quality("current femur mesh, trochlea", *hex_quality(F, tro, 1.5))
    if check_only:
        return
    _smooth_stl(cfg, "patella_cart_stl", lambda n: np.ones(len(n), bool), iterations,
                "Smoothing patellar cartilage")
    if femur_region == "trochlea":
        if origin is None:
            origin = io.stl_points(cfg["files"]["femur_bone_stl"]).mean(0)
        _smooth_stl(cfg, "femur_cart_stl", lambda n: (n - origin) @ y > 0, iterations,
                    "Smoothing femoral cartilage (trochlea)")
    print(NEXT_REMESH % {"case": cfg["case_dir"],
                         "backup": os.path.join(cfg["case_dir"], BACKUP)})


# --------------------------------------------------------------------------- problem 3
def _art_faces(part, with_owner=False):
    row = {e: i for i, e in enumerate(part.cart[:, 0])}
    F, own = [], []
    for fno, ids in part.cart_art.items():
        for e in ids:
            F.append(part.cart[row[e], 1:][list(mesh.HEX_FACES[fno])])
            own.append(row[e])
    return (np.array(F), np.array(own)) if with_owner else np.array(F)


def penetration(fem, pat, shift=np.zeros(3), search=4.0):
    """Signed distance (mm) of the patellar articular nodes to the femoral articular surface
    (negative = inside the femoral cartilage). Only nodes facing the femur are checked."""
    Ff, own = _art_faces(fem, with_owner=True)
    Q = fem.xyz[fem._idx[Ff]]
    cen = Q.mean(1)
    n = np.cross(Q[:, 2] - Q[:, 0], Q[:, 3] - Q[:, 1])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-12)[:, None]
    ecen = fem.xyz[fem._idx[fem.cart[own, 1:]]].mean(1)       # make normals point outward
    n[((cen - ecen) * n).sum(1) < 0] *= -1
    pn = np.unique(_art_faces(pat))
    X = pat.coords(pn) + shift
    d, k = cKDTree(cen).query(X)
    s = ((X - cen[k]) * n[k]).sum(1)
    near = d < search
    return s[near], X[near]


def fix_penetration(cfg, clearance=0.1, step=0.05, max_shift=5.0, check_only=False):
    """Move the patella along the femur anterior axis (y) until no patellar articular node is
    inside the femoral cartilage (plus `clearance` mm). Saved in pfj_case.yaml as
    patella: translate: [x, y, z]; the next build applies it."""
    ax, _ = _axes(cfg)
    y = ax["y"]
    parts = _load_parts(cfg)
    fem, pat = parts["femur"], parts["patella"]
    if fem is None or pat is None:
        raise SystemExit("femur/patella meshes not found - run sculpt first")
    old = np.asarray((cfg.get("patella") or {}).get("translate") or [0, 0, 0], float)
    s, X = penetration(fem, pat, old)
    worst = s.min() if len(s) else 0.0
    print("Patella vs femoral cartilage at the start%s:"
          % (" (with the current translate %s)" % old.tolist() if old.any() else ""))
    print("  %d patellar articular nodes face the femur; deepest penetration %.3f mm; "
          "%d nodes inside" % (len(s), max(0.0, -worst), (s < 0).sum()))
    if len(s) and (s < 0).any():
        print("  deepest node at %s" % np.round(X[np.argmin(s)], 1).tolist())
    if worst >= clearance:
        print("  -> no initial penetration: this is not the cause of the failure.")
        return None
    if check_only:
        return None
    t = 0.0
    while t <= max_shift:
        t += step
        s, _ = penetration(fem, pat, old + t * y)
        if not len(s) or s.min() >= clearance:
            break
    else:
        raise SystemExit("patella still inside after %.1f mm - check the segmentation" % max_shift)
    new = old + t * y
    print("  -> moving the patella %.2f mm anteriorly (femur y axis): translate = %s"
          % (t, np.round(new, 3).tolist()))
    return [round(float(v), 4) for v in new]
