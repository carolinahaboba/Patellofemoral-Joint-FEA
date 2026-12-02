# -*- coding: utf-8 -*-
"""
pfj_common.py  --  shared helpers for the PFJ extraction scripts. DO NOT EDIT.
Works with Abaqus Python 2.7 and 3.x (abq2024).
"""
from __future__ import print_function, division
import os
import sys
import math
import numpy as np

# make "import pfj_config" work no matter where abaqus is launched from
_HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)


# --------------------------------------------------------------------------
# name matching (case / '-' / '_' / spaces ignored)
# --------------------------------------------------------------------------
def norm_name(s):
    return str(s).upper().replace("-", "").replace("_", "").replace(" ", "")


def _pick(keys, want, what):
    keys = list(keys)
    if want in keys:
        return want
    w = norm_name(want)
    exact = [k for k in keys if norm_name(k) == w]
    if len(exact) == 1:
        print("    note: %s %r matched as %r" % (what, want, exact[0]))
        return exact[0]
    sub = [k for k in keys if w in norm_name(k)]
    if len(sub) == 1:
        print("    note: %s %r matched as %r" % (what, want, sub[0]))
        return sub[0]
    return None


def find_instance(odb, want):
    insts = odb.rootAssembly.instances
    k = _pick(insts.keys(), want, "instance")
    if k is None:
        raise KeyError("Instance %r not found. Available instances: %s"
                       % (want, sorted(insts.keys())))
    return insts[k]


def find_surface(odb, inst, want):
    """Surface on the instance; falls back to an assembly-level surface whose
    name contains both the instance and the surface name."""
    k = _pick(inst.surfaces.keys(), want, "surface")
    if k is not None:
        print("    using surface %r on instance %r" % (k, inst.name))
        return inst.surfaces[k]
    asm = odb.rootAssembly.surfaces
    wi, ws = norm_name(inst.name), norm_name(want)
    hits = [n for n in asm.keys() if ws in norm_name(n) and wi in norm_name(n)]
    if len(hits) == 1:
        print("    using assembly surface %r" % hits[0])
        return asm[hits[0]]
    raise KeyError("Surface %r not found on instance %r. Instance surfaces: %s ; "
                   "assembly surfaces: %s" % (want, inst.name,
                                              sorted(inst.surfaces.keys()),
                                              sorted(asm.keys())))


def find_node_set(odb, inst_name, set_name):
    if inst_name:
        inst = find_instance(odb, inst_name)
        k = _pick(inst.nodeSets.keys(), set_name, "node set")
        if k is not None:
            return inst.nodeSets[k]
    asm = odb.rootAssembly.nodeSets
    k = _pick(asm.keys(), set_name, "assembly node set")
    if k is not None:
        return asm[k]
    avail = list(asm.keys())
    if inst_name:
        avail += ["%s.%s" % (inst_name, n) for n in find_instance(odb, inst_name).nodeSets.keys()]
    raise KeyError("Node set %r not found. Available: %s" % (set_name, sorted(avail)))


# --------------------------------------------------------------------------
# surface facets
# --------------------------------------------------------------------------
# corner nodes of each solid face (1-based local node numbers, Abaqus convention);
# second-order elements share the corner numbering of their first-order parents
FACE_NODES = {
    "tet":   {1: [1, 2, 3], 2: [1, 4, 2], 3: [2, 4, 3], 4: [3, 4, 1]},
    "hex":   {1: [1, 2, 3, 4], 2: [5, 8, 7, 6], 3: [1, 5, 6, 2],
              4: [2, 6, 7, 3], 5: [3, 7, 8, 4], 6: [4, 8, 5, 1]},
    "wedge": {1: [1, 2, 3], 2: [4, 6, 5], 3: [1, 4, 5, 2],
              4: [2, 5, 6, 3], 5: [3, 6, 4, 1]},
}


def is_shell(etype):
    e = str(etype).upper()
    if e.startswith("SC"):                       # continuum shells are solids
        return False
    return e.startswith(("S3", "S4", "S6", "S8", "S9", "STRI", "SAX", "M3D", "MAX"))


def shell_corners(etype):
    e = str(etype).upper()
    tri = e.startswith(("S3", "STRI", "S6", "M3D3", "M3D6"))
    return [1, 2, 3] if tri else [1, 2, 3, 4]


def base_type(etype):
    e = str(etype).upper()
    if e.startswith(("C3D4", "C3D10")):
        return "tet"
    if e.startswith(("C3D8", "C3D20", "SC8")):
        return "hex"
    if e.startswith(("C3D6", "C3D15", "SC6")):
        return "wedge"
    raise ValueError("Unsupported element type %r - please %s" % (etype, "contact the author (see README, Contact)"))


def _flat(seq):
    """Flatten Abaqus surface element/face sequences (flat or nested per instance)."""
    out = []
    for e in seq:
        if isinstance(e, str) or hasattr(e, "connectivity"):
            out.append(e)
            continue
        try:
            sub = list(e)
        except TypeError:
            out.append(e)                        # SymbolicConstant (FACE1, SPOS, ...)
            continue
        out.extend(_flat(sub))
    return out


def poly_area_centroid(pts):
    """Area and area-weighted centroid of a planar-ish polygon (fan triangulation)."""
    p0 = pts[0]
    A = 0.0
    c = np.zeros(3)
    for i in range(1, len(pts) - 1):
        a = 0.5 * np.linalg.norm(np.cross(pts[i] - p0, pts[i + 1] - p0))
        A += a
        c += a * (p0 + pts[i] + pts[i + 1]) / 3.0
    if A <= 0:
        return 0.0, np.mean(pts, axis=0)
    return A, c / A


def get_facets(surf, ncoord):
    """Return list of facets: {'nodes': [labels], 'area': mm2, 'cen': ref centroid}.
    ncoord: {node label: np.array(xyz)} for the instance."""
    E = _flat(surf.elements)
    F = _flat(surf.faces)
    if len(F) == 0:                              # some ODBs give no face list for shells
        F = [None] * len(E)
    if len(E) != len(F):
        raise ValueError("element/face count mismatch (%d vs %d) - please contact the author (see README, Contact)"
                         % (len(E), len(F)))
    facets = []
    n_shell = 0
    types = set()
    for el, fc in zip(E, F):
        conn = el.connectivity
        types.add(str(el.type))
        if is_shell(el.type):
            loc = shell_corners(el.type)
            n_shell += 1
        else:
            fidx = int("".join(ch for ch in str(fc) if ch.isdigit()))
            loc = FACE_NODES[base_type(el.type)][fidx]
        labels = [conn[i - 1] for i in loc]
        pts = [ncoord[l] for l in labels]
        area, cen = poly_area_centroid(pts)
        facets.append({"nodes": labels, "area": area, "cen": cen})
    print("    %d facets, element types %s%s" % (len(facets), sorted(types),
          ("  (%d shell facets: whole element used)" % n_shell) if n_shell else ""))
    return facets


def node_coords(inst):
    return dict((n.label, np.array(n.coordinates, dtype=float)) for n in inst.nodes)


# --------------------------------------------------------------------------
# frames and fields
# --------------------------------------------------------------------------
def frame_list(odb, steps=None):
    if steps is None:
        names = list(odb.steps.keys())
    else:
        names = []
        for want in steps:
            k = _pick(odb.steps.keys(), want, "step")
            if k is None:
                raise KeyError("Step %r not found. Steps in the ODB: %s"
                               % (want, list(odb.steps.keys())))
            names.append(k)
    out = []
    for sn in names:
        st = odb.steps[sn]
        print("    step %r: %d frames" % (sn, len(st.frames)))
        for fr in st.frames:
            out.append((sn, fr))
    return out


def detect_cpress_key(frames, prefer=None):
    if prefer:
        return prefer
    # look at a frame late in the analysis, where contact surely exists
    for _, fr in reversed(frames):
        keys = [k for k in fr.fieldOutputs.keys() if k.upper().startswith("CPRESS")]
        if keys:
            if len(keys) > 1:
                print("    WARNING: several CPRESS fields %s; using %r "
                      "(set CPRESS_KEY in pfj_config.py to choose)" % (keys, keys[0]))
            print("    CPRESS field: %r" % keys[0])
            return keys[0]
    raise KeyError("No CPRESS field output found in any frame. Request CSTRESS in the "
                   "field output of the model.")



def vdata(v):
    """Field value data for single- OR double-precision ODBs."""
    prec = str(getattr(v, "precision", "")).upper()
    if "DOUBLE" in prec:
        d = v.dataDouble
        return d() if callable(d) else d
    try:
        return v.data
    except:                                   # OdbError: "Data is double precision"
        d = v.dataDouble
        return d() if callable(d) else d


def nodal_scalar(frame, key, inst):
    """{node label: value} for one instance (max if a node appears more than once)."""
    if key not in frame.fieldOutputs.keys():
        return {}
    fo = frame.fieldOutputs[key].getSubset(region=inst)
    d = {}
    for v in fo.values:
        lab = v.nodeLabel
        val = float(vdata(v))
        if lab not in d or val > d[lab]:
            d[lab] = val
    return d


def nodal_vector(frame, key, inst):
    if key not in frame.fieldOutputs.keys():
        return {}
    fo = frame.fieldOutputs[key].getSubset(region=inst)
    return dict((v.nodeLabel, np.array(vdata(v), dtype=float)) for v in fo.values)


# --------------------------------------------------------------------------
# flexion angle
# --------------------------------------------------------------------------
def _unit(v):
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v)


def _kabsch_angle(X, Y, axis):
    """Signed rotation (deg) about global `axis` of the best rigid fit X -> Y."""
    Xc = X - X.mean(0)
    Yc = Y - Y.mean(0)
    H = np.dot(Xc.T, Yc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(np.dot(Vt.T, U.T)))
    D = np.diag([1.0, 1.0, d])
    R = np.dot(Vt.T, np.dot(D, U.T))
    c = np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0)
    th = math.acos(c)
    if th < 1e-9:
        return 0.0
    ax = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / (2 * math.sin(th))
    return math.degrees(th) * np.sign(np.dot(ax, axis))


def flexion_angles(odb, frames, cfg):
    comp = int(cfg.FLEX_UR_COMPONENT) - 1
    raw = []
    used = None
    try:
        nset = find_node_set(odb, cfg.RP_INSTANCE, cfg.RP_SET)
        for _, fr in frames:
            if "UR" not in fr.fieldOutputs.keys():
                raise KeyError("no UR")
            vals = fr.fieldOutputs["UR"].getSubset(region=nset).values
            if len(vals) == 0:
                raise KeyError("UR empty on RP set")
            raw.append(math.degrees(float(vdata(vals[0])[comp])))
        used = "UR%d on node set %r" % (comp + 1, cfg.RP_SET)
    except Exception as exc:
        print("    UR not usable (%s) -> rigid-body (Kabsch) fit of the femur instance" % exc)
        inst = find_instance(odb, cfg.RP_INSTANCE or cfg.FEMUR_INSTANCE)
        nodes = list(inst.nodes)
        step = max(1, len(nodes) // 3000)
        sub = nodes[::step]
        labs = [n.label for n in sub]
        X = np.array([n.coordinates for n in sub], dtype=float)
        axis = np.zeros(3)
        axis[comp] = 1.0
        raw = []
        for _, fr in frames:
            U = nodal_vector(fr, "U", inst)
            Y = X + np.array([U.get(l, np.zeros(3)) for l in labs])
            raw.append(_kabsch_angle(X, Y, axis))
        used = "Kabsch fit about global axis %d" % (comp + 1)
    raw = np.array(raw)
    ang = raw - raw[0]
    if abs(ang.min()) > abs(ang.max()):          # make flexion positive
        ang = -ang
    print("    flexion from %s: %.1f -> %.1f deg over %d frames"
          % (used, ang[0], ang[-1], len(ang)))
    if np.max(np.abs(ang)) < 5.0:
        print("    WARNING: flexion range < 5 deg - check RP_SET / FLEX_UR_COMPONENT")
    if np.any(np.diff(ang) < -0.5):
        print("    WARNING: flexion angle is not monotonic - please contact the author (see README, Contact)")
    return ang


VERSION = "pfj_common 2026-10-13b (double-precision fix)"


def check_paths(cfg):
    print("    [%s]" % VERSION)
    if not os.path.exists(cfg.ODB_PATH):
        raise IOError("ODB not found: %s (cwd %s)" % (cfg.ODB_PATH, os.getcwd()))
    if not os.path.isdir(cfg.OUT_DIR):
        os.makedirs(cfg.OUT_DIR)


def out_path(cfg, name):
    return os.path.join(cfg.OUT_DIR, name)
