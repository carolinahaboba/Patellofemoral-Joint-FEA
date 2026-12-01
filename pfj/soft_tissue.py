"""Python port of ST.m: patellar tendon + quadriceps (VI) membranes and the tibial plane points.

geometry: stm (default) follows ST.m; geometry: points builds the tendon and VI exactly
between the picked point rows (build_from_rows).

Only the structures used in the model are built (patellar tendon and VI). RF/VM/VL are not
built. Every number and step follows ST.m so models stay comparable with the MATLAB ones;
the few places where ST.m does something odd are kept by default and listed in
docs/MATLAB_PORT_NOTES.md (each can be switched in the case file).
"""
import numpy as np

from .geometry import ConvexBody, mround, mround_int, pca_matlab, unit

STEP = 1e-4          # ST.m marching increment (fraction of the half-length vector)


def _march_into_hull(body, start, d, n2, max_shifts=2000):
    """ST.m patella loop: first point start + k*STEP*d (k>=0) inside the convex hull.
    If nothing is found within inc <= 5 the start point is shifted 0.1 mm along the
    tendon-plane normal and the search restarts (as in ST.m)."""
    a = start.copy()
    for _ in range(max_shifts):
        t = body.ray_entry(a, d)
        if t is not None and t <= 5.0:
            k = int(np.ceil(t / STEP - 1e-9))
            return a + k * STEP * d, a
        a = a + 0.1 * n2
    raise RuntimeError("Patellar tendon line never hits the patella - check INFPAT/TIBTUB points")


def _march_below(start, d, z_target):
    """ST.m tibia loop: first point start - k*STEP*d (k>=0) with z < z_target."""
    if start[2] < z_target:
        return start.copy()
    if d[2] <= 0:
        raise RuntimeError("Patellar tendon direction does not point proximally - check points")
    k = int(np.floor((start[2] - z_target) / (STEP * d[2]))) + 1
    if k * STEP > 5.0:
        raise RuntimeError("Tibial end of the patellar tendon not found - check TIBTUB points")
    return start - k * STEP * d


def patellar_tendon(inf_pat, tib_tub, pat_pts, p):
    """Returns (num_tendons, num_nodes, 3); node 0 = patella end, node -1 = tibia end."""
    nT, nN, ws = p["num_tendons"], p["num_nodes"], p["width_scale"]
    pts = np.vstack([inf_pat, tib_tub])
    if len(pts) < 3 or np.all(pts.std(0) < 1e-6):
        raise ValueError("Not enough distinct INFPAT/TIBTUB points for the tendon PCA")
    pmean = pts.mean(0)
    coeff = pca_matlab(pts)
    n2 = unit(coeff[:, 2])
    pts2d = pts - ((pts - pmean) @ n2)[:, None] * n2
    pc1 = pts @ coeff[:, 0]
    d = (pc1.max() - pc1.mean()) * coeff[:, 0]          # xyz1Limit(2,:)
    # ST.m's sign rule (largest PCA component positive) can make d point from the patella
    # towards the tibia when the tendon is more antero-posterior than vertical; the march
    # then never reaches the patella (ST.m fails too). Point d towards the patella.
    if d @ (inf_pat.mean(0) - tib_tub.mean(0)) < 0:
        d = -d
    R = coeff.T
    new = pts2d @ R.T
    mean_new = new.mean(0)
    new = mround(new - mean_new, 3)
    line = np.zeros((nT, 3))
    line[:, 1] = np.linspace(new[:, 1].min(), new[:, 1].max(), nT) * ws
    line = (line + mean_new) @ R                          # R \ line'
    body = ConvexBody(pat_pts)
    z_tib = tib_tub[:, 2].mean()
    out = np.zeros((nT, nN, 3))
    for i in range(nT):
        p_pat, a = _march_into_hull(body, line[i], d, n2)
        line[i] = a
        p_tib = _march_below(line[i], d, z_tib)
        out[i] = np.linspace(p_pat, p_tib, nN)
    return out


def _fit_pat_line(sel, nT, ws):
    """ST.m fit_pat_pts: poly4 z(x) through the selected patella vertices."""
    coef = np.polyfit(sel[:, 0], sel[:, 2], 4)
    xmin, xmax = sel[:, 0].min(), sel[:, 0].max()
    span = xmax - xmin
    line = np.zeros((nT, 3))
    line[:, 0] = np.linspace(xmin + span * (1 - ws), xmin + span * ws, nT)
    line[:, 2] = np.polyval(coef, line[:, 0])
    line[:, 1] = sel[:, 1].mean()
    return line


def _fit_muscle_line(m, nT):
    """ST.m fit_muscle_pts: nT+1 points equally spaced (in x-y) along the picked points."""
    m = m[np.argsort(m[:, 0], kind="stable")]
    seg = np.sqrt((np.diff(m[:, :2], axis=0) ** 2).sum(1))
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    targets = np.linspace(0, cum[-1], nT + 1)
    zbar = m[:, 2].mean()
    c = np.zeros((nT + 1, 3))
    c[0] = [m[0, 0], m[0, 1], zbar]
    c[-1] = [m[-1, 0], m[-1, 1], zbar]
    for i in range(1, nT):
        t = targets[i]
        for j in range(len(cum) - 1):
            if cum[j] <= t < cum[j + 1]:
                r = (t - cum[j]) / (cum[j + 1] - cum[j])
                c[i, :2] = (1 - r) * m[j, :2] + r * m[j + 1, :2]
                c[i, 2] = zbar
                break
    return c


def quad_vi(sup_pat, vi_pts, pat_pts, p):
    """Returns (num_tendons, num_nodes, 3); node 0 = patella end, node -1 = proximal (femur pin)."""
    nT, nN, ws = p["num_tendons"], p["num_nodes"], p["width_scale"]
    s = sup_pat[np.argsort(sup_pat[:, 1], kind="stable")]
    ant_idx = mround_int(len(s) * p["ant_perct"])
    post = s[ant_idx:]
    ext = p["med_lat_extension"]
    lo = np.array([post[:, 0].min() - ext, post[0, 1] - 10, post[:, 2].min() - 10])
    hi = np.array([post[:, 0].max() + ext, post[-1, 1] + 10, post[:, 2].max() + 10])
    zs = pat_pts[np.argsort(pat_pts[:, 2], kind="stable")]
    box = zs[np.all((zs >= lo) & (zs <= hi), axis=1)]
    n = len(box)
    if n < 5:
        raise RuntimeError("Too few patella vertices near the SUPPAT points (%d)" % n)
    order = np.argsort(box[:, 0], kind="stable")
    a = mround_int(0.5 * n) - mround_int(0.5 * p["scale_vi"] * n)
    b = mround_int(0.5 * n) + mround_int(0.5 * p["scale_vi"] * n)
    sel = box[order[a - 1:b]]
    pat_line = _fit_pat_line(sel, nT, ws)
    if p.get("muscle_line_full_width", False):
        musc_line = _fit_muscle_line(vi_pts, nT - 1)      # nT points, first to last picked point
    else:
        musc_line = _fit_muscle_line(vi_pts, nT)[:nT]     # ST.m: first nT of nT+1 points
    if p.get("flip_vi", False):
        pat_line = pat_line[::-1]
    out = np.zeros((nT, nN, 3))
    for i in range(nT):
        out[i] = np.linspace(pat_line[i], musc_line[i], nN)
    return out


def plane_points(fem_cart_pts):
    """ST.m: lowest point of the medial-x half + two lowest of the other half of the femoral
    cartilage (STL vertices)."""
    s = fem_cart_pts[np.argsort(fem_cart_pts[:, 0], kind="stable")]
    mid = mround_int(len(s) / 2)
    x1, x2 = s[:mid], s[mid:]
    l1 = x1[np.argsort(x1[:, 2], kind="stable")][:3]
    l2 = x2[np.argsort(x2[:, 2], kind="stable")][:3]
    return np.vstack([l1[0], l2[0], l2[1]])


def insall_salvati(pat_pts, tib_pts):
    ps = pat_pts[np.argsort(pat_pts[:, 2], kind="stable")]
    hi, lo = ps[-1], ps[0]
    pat_len = np.hypot(abs(hi[1]) - abs(lo[1]), abs(hi[2]) - abs(lo[2]))
    tub = tib_pts[np.argsort(tib_pts[:, 1], kind="stable")][0]
    tend = np.hypot(abs(lo[1]) - abs(tub[1]), abs(lo[2]) - abs(tub[2])) * 0.96
    return tend / pat_len


def row_ends(pts):
    """A row of picked points -> its two ends on the best-fit straight line (ordered along
    the scan x axis, so tendon/VI strands of both rows are paired in the same order)."""
    pts = np.asarray(pts, float)
    c = pts.mean(0)
    d = np.linalg.svd(pts - c)[2][0]
    if d[0] < 0:
        d = -d
    t = (pts - c) @ d
    return c + t.min() * d, c + t.max() * d


def row(pts, n):
    """n points evenly spaced on the straight row through the picked points."""
    a, b = row_ends(pts)
    return np.linspace(a, b, n)


def build_from_rows(points, pat_pts, tib_pts, fem_cart_pts, p):
    """geometry: points - the structures start and end exactly on the picked rows:
      patellar tendon  strand i from the INFPAT row to the TIBTUB row
      VI               strand i from the SUPPAT row to the RF row (RF = proximal end of the VI)
    Each row is the straight line through its points (width = the row length, no scaling,
    no extra shifts)."""
    nT = p["num_tendons"]
    nN = mround_int(p["num_nodes_old"] * p["raise_muscle_new"] / p["raise_muscle"])
    tib = points["TIBTUB"].copy()
    tib[:, 1] -= p.get("tto_anterior_mm", 0.0)            # TTO: anterior = -y in LPS
    tendon = np.array([np.linspace(a, b, nN)
                       for a, b in zip(row(points["INFPAT"], nT), row(tib, nT))])
    src = "VI" if p.get("vi_source", "RF").upper() == "VI" else "RF"
    vi = np.array([np.linspace(a, b, nN)
                   for a, b in zip(row(points["SUPPAT"], nT), row(points[src], nT))])
    return {"tendon": tendon, "vi": vi, "plane_points": plane_points(fem_cart_pts),
            "insall_salvati": insall_salvati(pat_pts, tib_pts), "params": dict(p)}


def build(points, pat_pts, tib_pts, fem_cart_pts, p):
    """points: dict with RF (and optionally VI), INFPAT, SUPPAT, TIBTUB arrays (LPS, mm)."""
    if p.get("geometry", "stm") == "points":
        return build_from_rows(points, pat_pts, tib_pts, fem_cart_pts, p)
    p = dict(p)
    p["num_nodes"] = mround_int(p["num_nodes_old"] * p["raise_muscle_new"] / p["raise_muscle"])
    tp, tap = p["transl_pat"], p["transl_pat_ap"]

    src = p["vi_source"].upper()
    vi = points[src].copy()
    vi[:, 2] += tp + p["raise_muscle_new"]
    vi[:, 1] += tap + p["vi_ap_shift"]

    tib = points["TIBTUB"].copy()
    tib[:, 1] += p["tibial_tub_ap"]
    tib[:, 0] += p["tibial_tub_ml"]
    tib[:, 1] -= p.get("tto_anterior_mm", 0.0)      # TTO: anterior = -y in LPS
    inf_pat = points["INFPAT"].copy()
    inf_pat[:, 2] += tp
    inf_pat[:, 1] += tap
    sup_pat = points["SUPPAT"].copy()
    sup_pat[:, 2] += tp
    sup_pat[:, 1] += tap
    pat = pat_pts.copy()
    pat[:, 2] += tp
    pat[:, 1] += tap

    tendon = patellar_tendon(inf_pat, tib, pat, p)
    quad = quad_vi(sup_pat, vi, pat, p)
    return {
        "tendon": tendon,
        "vi": quad,
        "plane_points": plane_points(fem_cart_pts),
        "insall_salvati": insall_salvati(pat, tib_pts),
        "params": p,
    }


# --------------------------------------------------------------------------- legacy writers
def _num(x):
    return repr(round(float(x), 6))


def write_legacy_inp(st, path_soft, path_plane):
    """Same layout as the MATLAB soft_tissue_####.inp / plane_####.inp (Tendon + VI only)."""
    nT, nN, _ = st["tendon"].shape
    L = ["*Heading", "*Part, name=Tendon", "*node,nset=ntendonSet1"]
    for y in range(nT):
        for i in range(nN):
            L.append("%d,%s,%s,%s" % ((i + 1 + y * nN,) + tuple(_num(v) for v in st["tendon"][y, i])))
    L.append("*Element, type=M3D4R,ELSET=eltendonSet1")
    for y in range(nT - 1):
        for i in range(1, nN):
            a = i + y * nN
            L.append("%d, %d, %d, %d, %d" % (a, a, i + (y + 1) * nN, i + 1 + (y + 1) * nN, i + 1 + y * nN))
    L += ["*Surface, type=ELEMENT, name=Surf-1", "eltendonSet1,",
          "*Membrane Section, elset=ELTENDONSET1, material=PAT_TENDON_HYPER", "3.,", "*End Part",
          "*Part, name=VI", "*node,nset=ntendonSet1"]
    for y in range(nT):
        for i in range(nN):
            L.append("%d,%s,%s,%s" % ((i + 1 + y * nN,) + tuple(_num(v) for v in st["vi"][y, i])))
    L.append("*Element, type=M3D4R,ELSET=eltendonSet1")
    for y in range(nT - 1):
        for i in range(1, nN - 1):
            a = i + y * nN
            L.append("%d, %d, %d, %d, %d" % (a, a, i + (y + 1) * nN, i + 1 + (y + 1) * nN, i + 1 + y * nN))
    L += ["*Surface, type=ELEMENT, name=Surf-1", "eltendonSet1,",
          "*Membrane Section, elset=ELTENDONSET1, material=QUAD_TENDON_HYPER", "3.,", "*End Part"]
    with open(path_soft, "w") as f:
        f.write("\n".join(L) + "\n")
    P = st["plane_points"]
    with open(path_plane, "w") as f:
        f.write("*Heading\n*Part, name=PlanePoints\n*node,nset=planepointsset\n")
        for k in range(3):
            f.write("%d,%s,%s,%s\n" % ((k + 1,) + tuple(_num(v) for v in P[k])))
        f.write("*End Part\n")
