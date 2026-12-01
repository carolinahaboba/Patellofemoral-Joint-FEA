"""Automatic versions of the SOP steps that were done by clicking in Abaqus/CAE:
knee side, femur coordinate system, MPFL attachment nodes, tibial plane placement.

Every automatic choice can be overridden from the case file (see docs/CASE_FILE.md).
"""
import numpy as np

from .geometry import unit

LPS_RIGHT = np.array([-1.0, 0.0, 0.0])    # patient right in LPS
LPS_ANT = np.array([0.0, -1.0, 0.0])      # anterior in LPS
LPS_SUP = np.array([0.0, 0.0, 1.0])       # superior in LPS


def detect_side(points):
    """'L' or 'R' from the vastus medialis vs lateralis points (needs VM and VL folders)."""
    if "VM" not in points or "VL" not in points:
        return None
    vm, vl = points["VM"][:, 0].mean(), points["VL"][:, 0].mean()
    # LPS: +x = patient left. Left knee -> medial (VM) is towards patient right (smaller x).
    return "L" if vm < vl else "R"


def medial_dir(side):
    return LPS_RIGHT.copy() if side == "L" else -LPS_RIGHT


def epicondyles(bone_pts, side, cart_pts=None, min_cart_dist=3.0, band=(5.0, 50.0),
                iters=100):
    """Medial and lateral epicondyle = the most medial and the most lateral point of the femur
    BONE, measured horizontally (perpendicular to the scan z axis, i.e. the leg axis of a
    knee MRI; estimating the shaft axis from the short segmented femur was less reliable):
      * only bone surface at least `min_cart_dist` mm away from the cartilage (never on or
        under the cartilage);
      * only between `band` mm above the lowest point of the femoral cartilage;
      * the medio-lateral search direction is iterated (it follows the line between the two
        extreme points) but kept perpendicular to the long axis, so two points at different
        heights cannot be preferred just because a slanted pair is farther apart.
    Returns (medial, lateral)."""
    c = np.asarray(bone_pts, float)
    ax = LPS_SUP
    if cart_pts is not None and len(cart_pts):
        from scipy.spatial import cKDTree
        cart = np.asarray(cart_pts, float)
        d, _ = cKDTree(cart).query(c)
        zl = (cart @ ax).min()
        h = c @ ax
        keep = (d > min_cart_dist) & (h > zl + band[0]) & (h < zl + band[1])
        if keep.sum() > 20:
            c = c[keep]
    u = unit(np.array([1.0, 0.0, 0.0]) - ax[0] * ax)
    for _ in range(iters):
        s = c @ u
        a, b = c[s.argmin()], c[s.argmax()]
        un = (b - a) - ((b - a) @ ax) * ax
        un = unit(un)
        if np.allclose(un, u, atol=1e-12):
            break
        u = un
    med = medial_dir(side)
    return (a, b) if (a - b) @ med > 0 else (b, a)


def femur_csys(bone_pts, cart_pts, patella_com, side, opts):
    """Femur coordinate system (Abaqus 'femurCSYS').

    x: along the epicondylar axis, pointing to the patient's RIGHT for both knees
       (this is what the existing models use: flexion is +VR1 for left and right knees)
    y: from the epicondyle midpoint towards the patella centre, made orthogonal to x
    z: x cross y (proximal)
    """
    med = opts.get("medial_epicondyle")
    lat = opts.get("lateral_epicondyle")
    if med is None or lat is None:
        m_auto, l_auto = epicondyles(bone_pts, side, cart_pts,
                                     float(opts.get("epicondyle_min_cart_dist", 3.0)))
        med = m_auto if med is None else np.asarray(med, float)
        lat = l_auto if lat is None else np.asarray(lat, float)
    med, lat = np.asarray(med, float), np.asarray(lat, float)
    # x always from the patient's left to the patient's right (same for L and R knees)
    x = unit(lat - med) if side == "R" else unit(med - lat)      # -> patient right
    if opts.get("x_axis") == "axial":                              # keep it in the scan's axial plane
        x = unit(np.array([x[0], x[1], 0.0]))
    mid = 0.5 * (med + lat)
    ant = opts.get("anterior_point")
    if ant is None:
        ant = patella_com
    ant = np.asarray(ant, float)
    y = ant - mid
    y = unit(y - (y @ x) * x)
    if opts.get("axes"):                                           # explicit axes override
        x = unit(np.asarray(opts["axes"]["x"], float))
        y = np.asarray(opts["axes"]["y"], float)
        y = unit(y - (y @ x) * x)
    if y @ LPS_ANT < 0:
        raise ValueError("Femur CSYS y-axis does not point anteriorly - check landmarks")
    z = np.cross(x, y)
    return {"x": x, "y": y, "z": z, "origin": mid, "medial_epicondyle": med,
            "lateral_epicondyle": lat, "anterior_point": ant}


def _nearest_distinct(pool_xyz, pool_ids, targets):
    used = set()
    out = []
    for t in targets:
        order = np.argsort(np.linalg.norm(pool_xyz - t, axis=1))
        for k in order:
            if pool_ids[k] not in used:
                used.add(pool_ids[k])
                out.append(int(pool_ids[k]))
                break
    return out


def mpfl_nodes(fem_skin_ids, fem_skin_xyz, pat_skin_ids, pat_skin_xyz, csys, patella_com, side,
               opts):
    """Three parallel MPFL wires: femur nodes at the medial epicondyle, patella nodes on the
    medial border at mid-height, spread along the femur z-axis. Returns list of
    (patella_node, femur_node) pairs, ordered distal -> proximal."""
    n = int(opts.get("n_wires", 3))
    spacing = float(opts.get("spacing", 1.75))
    z = csys["z"]
    med = medial_dir(side)
    offs = (np.arange(n) - (n - 1) / 2.0) * spacing

    f_anchor = opts.get("femur_point")
    f_anchor = csys["medial_epicondyle"] if f_anchor is None else np.asarray(f_anchor, float)
    p_anchor = opts.get("patella_point")
    if p_anchor is None:
        h = (pat_skin_xyz - patella_com) @ z
        band = np.abs(h) < float(opts.get("patella_band", 3.0))
        cand = pat_skin_xyz[band]
        p_anchor = cand[np.argmax(cand @ med)]
    p_anchor = np.asarray(p_anchor, float)

    f_nodes = _nearest_distinct(fem_skin_xyz, fem_skin_ids, [f_anchor + o * z for o in offs])
    p_nodes = _nearest_distinct(pat_skin_xyz, pat_skin_ids, [p_anchor + o * z for o in offs])
    return list(zip(p_nodes, f_nodes)), f_anchor, p_anchor


def condyle_low_points(fem_cart_xyz, csys, normal=None, iters=10):
    """Lowest point of the medial and of the lateral condyle cartilage (the two halves split at
    the epicondyle midpoint), measured along -normal (start: -femur z). Iterated so that the
    final plane is tangent to both condyles."""
    x, y, z = csys["x"], csys["y"], csys["z"]
    # antero-posterior direction of the plane: the femur's anterior direction made
    # HORIZONTAL (scan z removed). The femur y axis points to the patella centre, which
    # sits higher than the epicondyles, so using y itself would slope the plane in the
    # sagittal view; the plane must be level front-to-back.
    ap = unit(np.array([y[0], y[1], 0.0]))
    side = (fem_cart_xyz - csys["origin"]) @ x
    halves = (fem_cart_xyz[side < 0], fem_cart_xyz[side >= 0])
    n = LPS_SUP.copy() if normal is None else normal
    for _ in range(iters):
        lows = [h[np.argmin(h @ n)] for h in halves]
        e1 = lows[1] - lows[0]
        n_new = unit(np.cross(e1, ap))
        if n_new @ LPS_SUP < 0:
            n_new = -n_new
        if np.allclose(n_new, n, atol=1e-10):
            break
        n = n_new
    return lows, n


def place_plane(p3, fem_cart_xyz, csys, gap=0.0, point=None, normal=None, method="condyles"):
    """Tibial plane, touching the femoral cartilage (`gap` mm).
      method "condyles" (default): tangent to the lowest point of the medial AND of the
        lateral condyle cartilage; it contains the line between them and the horizontal
        antero-posterior direction, so it is level front-to-back and tilted side-to-side only
        by the natural height difference of the two condyles.
      method "stm": through the 3 ST.m points (lowest cartilage points of the two x-halves),
        moved along its normal until it touches the cartilage.
      point + normal (validation against a hand-built model): exactly that plane.
    Returns origin, rotation matrix (columns = local x, y, z in global), normal."""
    lows = None
    if point is not None and normal is not None:
        p3 = np.asarray([point], float)
        n = unit(np.asarray(normal, float))
    elif method == "condyles":
        lows, n = condyle_low_points(fem_cart_xyz, csys)
        p3 = np.asarray([lows[0]], float)
    else:
        n = unit(np.cross(p3[1] - p3[0], p3[2] - p3[0]))
    if (fem_cart_xyz.mean(0) - p3[0]) @ n < 0:
        n = -n
    d = (fem_cart_xyz - p3[0]) @ n
    shift = d.min() - gap                          # move plane up (or down) to the cartilage
    if point is not None and normal is not None:
        shift = 0.0
    p0 = p3[0] + shift * n
    xl = csys["y"] - (csys["y"] @ n) * n           # profile along antero-posterior
    xl = unit(xl)
    zl = np.cross(xl, n)
    c = fem_cart_xyz.mean(0)
    origin = c - ((c - p0) @ n) * n
    R = np.column_stack([xl, n, zl])
    tilt = np.degrees(np.arcsin(np.clip(n @ csys["x"], -1, 1)))   # frontal-plane tilt
    return {"origin": origin, "R": R, "normal": n, "shift_from_points": shift,
            "min_gap": float(((fem_cart_xyz - origin) @ n).min()), "condyle_lows": lows,
            "frontal_tilt_deg": float(tilt)}


def axis_angle(R):
    """Rotation matrix -> (unit axis, angle in degrees)."""
    c = np.clip((np.trace(R) - 1) / 2, -1, 1)
    th = np.arccos(c)
    if th < 1e-12:
        return np.array([0.0, 0.0, 1.0]), 0.0
    if np.pi - th < 1e-6:
        w, v = np.linalg.eigh((R + np.eye(3)) / 2)
        return unit(v[:, -1]), 180.0
    ax = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / (2 * np.sin(th))
    return unit(ax), np.degrees(th)
