"""Landmark picking on the segmentations (pyvista).

    python -m pfj pick "<case>"            interactive window, S to save
    python -m pfj pick "<case>" --image    just a png of current/proposed points

4 points per row, 3 handles (ends + middle). Saved to picked_points/<SET>/*.fcsv,
pfj_case.yaml repointed there. Proposal defaults from a hand-picked validation case.
"""
import os

import numpy as np
from scipy.spatial import cKDTree

from . import config, io, soft_tissue

SETS = ("RF", "INFPAT", "SUPPAT", "TIBTUB")
COLORS = {"RF": "#d62728", "INFPAT": "#1f77b4", "SUPPAT": "#2ca02c", "TIBTUB": "#ff7f0e"}
BONE = {"RF": None, "INFPAT": "patella", "SUPPAT": "patella", "TIBTUB": "tibia"}
SAVE_DIR = "picked_points"
DEFAULTS = {"rf_below_top": 1.0, "rf_anterior": 13.0, "rf_width": 23.0,
            "infpat_above_low": 4.0, "suppat_below_top": 9.0, "pat_width_frac": 0.36,
            "tibtub_below_top": 25.5, "tibtub_width": 23.0}
ANT = np.array([0.0, -1.0, 0.0])          # anterior in LPS scan coordinates


def _anterior_row(V, z0, xs, slab=1.5, half=1.5):
    """Most anterior vertex of V near each (x, z0)."""
    out = []
    S = V[np.abs(V[:, 2] - z0) < slab]
    if len(S) == 0:
        S = V[np.argsort(np.abs(V[:, 2] - z0))[:200]]
    for x in xs:
        m = S[np.abs(S[:, 0] - x) < half]
        if len(m) == 0:
            m = S[np.argsort(np.abs(S[:, 0] - x))[:20]]
        p = m[np.argmax(m @ ANT)]
        out.append([x, p[1], z0])
    return np.array(out)


def proposals(bones, opts=None):
    o = dict(DEFAULTS)
    o.update(opts or {})
    F, P, T = bones["femur"], bones["patella"], bones["tibia"]
    out = {}
    # patella rows
    pw = P[:, 0].max() - P[:, 0].min()
    for name, z0 in (("INFPAT", P[:, 2].min() + o["infpat_above_low"]),
                     ("SUPPAT", P[:, 2].max() - o["suppat_below_top"])):
        S = P[np.abs(P[:, 2] - z0) < 1.5]
        c = 0.5 * (S[:, 0].min() + S[:, 0].max())
        xs = c + np.linspace(-0.5, 0.5, 4) * o["pat_width_frac"] * pw
        out[name] = _anterior_row(P, z0, xs)
    # tibial tubercle
    z0 = T[:, 2].max() - o["tibtub_below_top"]
    S = T[np.abs(T[:, 2] - z0) < 1.5]
    c = S[np.argmax(S @ ANT), 0]
    xs = c + np.linspace(-0.5, 0.5, 4) * o["tibtub_width"]
    out["TIBTUB"] = _anterior_row(T, z0, xs)
    # RF: in front of the top of the femur
    z0 = F[:, 2].max() - o["rf_below_top"]
    top = F[F[:, 2] > F[:, 2].max() - 5]
    c = P[:, 0].mean()
    xs = c + np.linspace(-0.5, 0.5, 4) * o["rf_width"]
    rows = []
    for x in xs:
        m = top[np.abs(top[:, 0] - x) < 2.0]
        front = (m @ ANT).max() if len(m) else (top @ ANT).max()
        rows.append([x, -(front + o["rf_anterior"]), z0])        # y = -(anterior coordinate)
    out["RF"] = np.array(rows)
    return out


def snap(name, p, trees):
    b = BONE[name]
    if b is None:
        return np.asarray(p, float)
    d, k = trees[b][0].query(p)
    return trees[b][1][k].copy()


def build_preview(pts, bones, cfg, geometry="points"):
    p = dict(cfg["soft_tissue"])
    p["vi_source"] = "RF"
    p["geometry"] = geometry
    if p.get("vi_ap_shift") is None:
        p["vi_ap_shift"] = 10.0
    sorted_pts = {k: v[np.argsort(v[:, 2], kind="stable")] for k, v in pts.items()}
    return soft_tissue.build(sorted_pts, bones["patella"], bones["tibia"], bones["femur_cart"], p)


def rows_from_points(raw, bones, cfg, what="proposed"):
    """rows on the ST.m strand ends, so saving unchanged ~ reproduces the ST.m tendon/VI"""
    try:
        st = build_preview(raw, bones, cfg, geometry="stm")
    except Exception as e:                    # unusual anatomy: start from the plain rows
        print("  note: the ST.m construction failed on the %s points (%s); starting from "
              "those rows directly - check them in the window" % (what, e))
        rows = {k: np.asarray(v, float).copy() for k, v in raw.items() if k in SETS}
        p = cfg["soft_tissue"]                # VI end as ST.m: RF + raise (up) + shift (back)
        rows["RF"][:, 2] += p.get("raise_muscle_new", 10.0)
        rows["RF"][:, 1] += p.get("vi_ap_shift") if p.get("vi_ap_shift") is not None else 10.0
        return rows
    ends = {"INFPAT": st["tendon"][:, 0], "TIBTUB": st["tendon"][:, -1],
            "SUPPAT": st["vi"][:, 0], "RF": st["vi"][:, -1]}
    # best-fit line, closer to ST.m than first-to-last
    return {k: np.linspace(*soft_tissue.row_ends(v), 4) for k, v in ends.items()}


def proposals_rows(bones, cfg):
    return rows_from_points(proposals(bones, cfg.get("picking")), bones, cfg)


def mri_rows(mri, bones, cfg):
    return rows_from_points(mri, bones, cfg, what="MRI")


def auto_points(bones, cfg):
    """for the AutoPoints variant"""
    if cfg["soft_tissue"].get("geometry", "stm") == "points":
        return proposals_rows(bones, cfg)
    return proposals(bones, cfg.get("picking"))


def load_bones(cfg):
    f = cfg["files"]
    return {"femur": io.stl_points(f["femur_bone_stl"]),
            "femur_cart": io.stl_points(f["femur_cart_stl"]),
            "patella": io.stl_points(f["patella_bone_stl"]),
            "tibia": io.stl_points(f["tibia_stl"])}


def meshes(cfg):
    import pyvista as pv
    out = {}
    for key, k in (("femur", "femur_bone_stl"), ("femur_cart", "femur_cart_stl"),
                   ("patella", "patella_bone_stl"), ("patella_cart", "patella_cart_stl"),
                   ("tibia", "tibia_stl")):
        nodes, tris = io.stl_mesh(cfg["files"][k])
        faces = np.column_stack([np.full(len(tris), 3), tris]).ravel()
        out[key] = pv.PolyData(nodes, faces)
    return out


def saved_points(case_dir):
    d = os.path.join(case_dir, SAVE_DIR)
    if not all(os.path.isdir(os.path.join(d, s)) for s in SETS):
        return None
    return {s: io.read_points_folder(os.path.join(d, s)) for s in SETS}


def slicer_points(case_dir):
    """original Slicer points, shown as dark dots"""
    import re
    norm = lambda x: re.sub(r"[\s_\-]", "", x).upper()
    sub = {norm(x): os.path.join(case_dir, x) for x in os.listdir(case_dir)
           if os.path.isdir(os.path.join(case_dir, x))}
    out = {}
    for s in SETS:
        p = sub.get(s)
        if p:
            try:
                out[s] = io.read_points_folder(p)
            except Exception:
                pass
    return out


def write_points(case_dir, pts):
    d = os.path.join(case_dir, SAVE_DIR)
    for s in SETS:
        sd = os.path.join(d, s)
        os.makedirs(sd, exist_ok=True)
        for f in os.listdir(sd):
            if f.endswith(".fcsv"):
                os.remove(os.path.join(sd, f))
        for i, p in enumerate(pts[s][np.argsort(pts[s][:, 2], kind="stable")], 1):
            with open(os.path.join(sd, "%s_%d.fcsv" % (s, i)), "w") as fh:
                fh.write("# Markups fiducial file version = 4.11\n"
                         "# CoordinateSystem = LPS\n"
                         "# columns = id,x,y,z,ow,ox,oy,oz,vis,sel,lock,label,desc,"
                         "associatedNodeID\n")
                fh.write("%s_%d,%.4f,%.4f,%.4f,0,0,0,1,1,1,0,%s-%d,,\n"
                         % (s, i, p[0], p[1], p[2], s, i))
    for s in SETS:
        config.set_case_value(case_dir, "points", s, "%s/%s" % (SAVE_DIR, s))
    return d


def _lines(arr):
    import pyvista as pv
    nT, nN, _ = arr.shape
    pts = arr.reshape(-1, 3)
    cells = []
    for i in range(nT):
        cells += [nN] + list(range(i * nN, (i + 1) * nN))
    return pv.PolyData(pts, lines=np.array(cells))


def _scene(pl, M):
    # semi-transparent so strands starting inside bone stay visible
    pl.add_mesh(M["femur"], color="#e8e2d6", opacity=0.55, smooth_shading=True)
    pl.add_mesh(M["femur_cart"], color="#8fb8c9", opacity=0.35, smooth_shading=True)
    pl.add_mesh(M["patella"], color="#e8e2d6", opacity=0.45, smooth_shading=True)
    pl.add_mesh(M["patella_cart"], color="#8fb8c9", opacity=0.35, smooth_shading=True)
    pl.add_mesh(M["tibia"], color="#e8e2d6", opacity=0.45, smooth_shading=True)


def _camera_front(pl, bones):
    c = np.vstack([bones["femur"], bones["tibia"]]).mean(0)
    pl.camera.focal_point = c
    pl.camera.position = c + np.array([0, -320.0, 0])       # from the front (anterior = -y)
    pl.camera.up = (0, 0, 1)


def _row_mesh(pts):
    import pyvista as pv
    a, b = soft_tissue.row_ends(pts)
    return pv.Line(a, b)


def image(cfg, pts, path, previous=None, size=(1500, 900)):
    import pyvista as pv
    bones = load_bones(cfg)
    M = meshes(cfg)
    st = build_preview(pts, bones, cfg)
    pl = pv.Plotter(shape=(1, 2), off_screen=True, window_size=size)
    for j, view in enumerate(("front", "side")):
        pl.subplot(0, j)
        _scene(pl, M)
        pl.add_mesh(_lines(st["tendon"]), color="#7b3f00", line_width=2)
        pl.add_mesh(_lines(st["vi"]), color="#b8860b", line_width=2)
        for s in SETS:
            pl.add_mesh(pv.PolyData(pts[s]).glyph(geom=pv.Sphere(radius=1.4), scale=False),
                        color=COLORS[s])
            pl.add_mesh(_row_mesh(pts[s]), color=COLORS[s], line_width=4)
            if previous and s in previous:
                pl.add_mesh(pv.PolyData(previous[s]).glyph(geom=pv.Sphere(radius=0.9),
                                                           scale=False), color="#333333")
        _camera_front(pl, bones)
        if view == "side":
            c = np.array(pl.camera.focal_point)
            side = 1.0 if str(cfg.get("side") or "L").upper() == "L" else -1.0   # lateral side
            pl.camera.position = c + np.array([320.0 * side, 0, 0])
        pl.add_text("%s view" % view, font_size=10)
    pl.subplot(0, 0)
    legend = [["%s" % s, COLORS[s]] for s in SETS] + [["tendon", "#7b3f00"], ["quadriceps", "#b8860b"]]
    if previous:
        legend.append(["MRI points (Slicer)", "#333333"])
    pl.add_legend(legend, bcolor="white", size=(0.22, 0.25))
    pl.screenshot(path)
    pl.close()
    return path


def interactive(cfg, start, previous=None, _test=False, start_label="the automatic proposal"):
    import pyvista as pv
    bones = load_bones(cfg)
    M = meshes(cfg)
    trees = {b: (cKDTree(bones[b]), bones[b]) for b in ("patella", "tibia")}
    prop = {k: np.asarray(v, float).copy() for k, v in start.items()}   # RESET target
    ends = {s: [np.array(e) for e in soft_tissue.row_ends(start[s])] for s in SETS}
    order = [(s, k) for s in SETS for k in ("a", "b", "mid")]
    pl = pv.Plotter(window_size=(1400, 950), off_screen=_test,
                    title="PFJ-FEA - landmark points (patient %s)" % cfg["id"])
    _scene(pl, M)

    def pts_now():
        return {s: np.linspace(ends[s][0], ends[s][1], 4) for s in SETS}

    def redraw():
        P = pts_now()
        for s in SETS:
            pl.add_mesh(pv.PolyData(P[s]).glyph(geom=pv.Sphere(radius=1.0), scale=False),
                        color=COLORS[s], name="pts_" + s)
            pl.add_mesh(_row_mesh(P[s]), color=COLORS[s], line_width=4, name="row_" + s)
        try:
            st = build_preview(P, bones, cfg)
            pl.add_mesh(_lines(st["tendon"]), color="#7b3f00", line_width=3, name="tendon")
            pl.add_mesh(_lines(st["vi"]), color="#b8860b", line_width=3, name="vi")
            msg = "tendon + quadriceps updated"
        except Exception as e:                                   # keep the window alive
            msg = "cannot build tendon/quadriceps with these points: %s" % e
        pl.add_text(msg, position="lower_left", font_size=9, name="msg")

    widgets = []

    def project(s, point):
        # snap along the view ray
        b = BONE[s]
        if b is None:
            return np.asarray(point, float)
        cam = np.array(pl.camera.position)
        d = np.asarray(point) - cam
        d /= np.linalg.norm(d)
        hits, _ = M[b].ray_trace(np.asarray(point) - 200 * d, np.asarray(point) + 200 * d)
        if len(hits):
            return hits[np.argmin(np.linalg.norm(hits - cam, axis=1))]   # visible side
        return snap(s, point, trees)

    def place_handles(s):
        base = SETS.index(s) * 3
        widgets[base].SetCenter(ends[s][0])
        widgets[base + 1].SetCenter(ends[s][1])
        widgets[base + 2].SetCenter(0.5 * (ends[s][0] + ends[s][1]))

    def moved(point, idx, widget):
        s, k = order[idx]
        point = np.asarray(point, float)
        if k == "mid":                                     # move the whole row
            delta = point - 0.5 * (ends[s][0] + ends[s][1])
            ends[s] = [ends[s][0] + delta, ends[s][1] + delta]
        else:
            ends[s][0 if k == "a" else 1] = project(s, point)
        place_handles(s)
        redraw()

    centers, colors = [], []
    for s in SETS:
        centers += [ends[s][0], ends[s][1], 0.5 * (ends[s][0] + ends[s][1])]
        colors += [COLORS[s]] * 3
    w = pl.add_sphere_widget(callback=moved, center=np.array(centers), radius=1.8, color=colors,
                             pass_widget=True, test_callback=False)
    widgets.extend(w if isinstance(w, list) else [w])
    for s in SETS:                                           # middle handle: white
        widgets[SETS.index(s) * 3 + 2].GetSphereProperty().SetColor(1, 1, 1)
    if previous:
        for s, v in previous.items():
            pl.add_mesh(pv.PolyData(v).glyph(geom=pv.Sphere(radius=0.9), scale=False),
                        color="#333333")

    def save():
        P = pts_now()
        d = write_points(cfg["case_dir"], P)
        config.set_case_value(cfg["case_dir"], "soft_tissue", "geometry", "points")
        image(cfg, P, os.path.join(d, "picked_points.png"), previous)
        pl.add_text("SAVED in %s - you can close the window" % d, position="upper_right",
                    font_size=10, name="saved", color="green")
        print("Saved points in %s (pfj_case.yaml now uses them, with soft_tissue: geometry: "
              "points)" % d)

    def reset():
        for s in SETS:
            ends[s] = [np.array(e) for e in soft_tissue.row_ends(prop[s])]
            place_handles(s)
        redraw()

    def button(fn, label, y, color):
        pl.add_checkbox_button_widget(lambda state: fn(), value=False, position=(15, y),
                                      size=34, color_on=color, color_off=color)
        pl.add_text(label, position=(60, y + 6), font_size=11)
    button(save, "SAVE points", 90, "green")
    button(reset, "RESET to the starting points (%s)" % start_label, 40, "grey")
    legend = [[s, COLORS[s]] for s in SETS] + [["tendon", "#7b3f00"], ["quadriceps", "#b8860b"]]
    if previous:
        legend.append(["MRI points (Slicer)", "#333333"])
    pl.add_legend(legend, bcolor="white", size=(0.16, 0.2), loc="upper left")
    pl.add_text("Start: %s.  Already good? Just click SAVE." % start_label,
                position="lower_right", font_size=10)
    pl.add_text("Each row: drag an END sphere to change width/direction, the WHITE middle "
                "sphere to move the whole row.\nTendon and quadriceps start/end exactly on the rows "
                "and update on release. Rotate: left-drag on empty space; zoom: wheel.",
                position="upper_right", font_size=9)
    redraw()
    _camera_front(pl, bones)
    if _test:
        return {"plotter": pl, "widgets": widgets, "pts": pts_now, "ends": ends, "save": save,
                "reset": reset, "moved": moved, "bones": bones}
    pl.show()
