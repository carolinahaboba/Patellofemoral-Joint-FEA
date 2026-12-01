"""Read a hand-built Abaqus job (.inp written by Abaqus/CAE) and write a model variant that
reproduces its manual choices with the automatic pipeline (for validation):

  * patellar tendon and VI: the exact node positions of the hand-built model (incl. any
    translation of the TENDON-1 / VI-1 instances)
  * patella position (if the patella was moved in CAE)
  * femur coordinate system (*Transform)
  * tibial plane (exact position and orientation)
  * MPFL attachment nodes (the mesh nodes closest to the hand-picked ones)
Loads, connector stiffnesses, materials and contact are compared and differences printed.

    python -m pfj matchmanual "<patient folder path>" --manual "<hand-built Job-####.inp>"
"""
import os
import re

import numpy as np
from scipy.spatial import cKDTree

from . import config, io, mesh


# --------------------------------------------------------------------------- parsing
def _rot(a, b, ang):
    k = np.asarray(b, float) - np.asarray(a, float)
    k /= np.linalg.norm(k)
    t = np.radians(ang)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K


def parse(path):
    """Parts (nodes), instances (part, translation, rotation, cylinder surface), transform,
    MPFL wire node pairs and some scalar settings of a CAE-written job."""
    parts, inst = {}, {}
    cur = cur_i = mode = None
    transform = None
    wires, settings = [], {}
    pending = None
    with open(path) as f:
        lines = f.read().splitlines()
    for line in lines:
        if line.startswith("**"):
            continue
        u = line.upper()
        if line.startswith("*"):
            mode = None
            if u.startswith("*PART"):
                cur = re.search(r"NAME=([^,\s]+)", line, re.I).group(1).upper()
                parts[cur] = {}
            elif u.startswith("*END PART"):
                cur = None
            elif cur and u.startswith("*NODE") and "OUTPUT" not in u:
                mode = "node"
            elif u.startswith("*INSTANCE"):
                name = re.search(r"NAME=([^,\s]+)", line, re.I).group(1)
                part = re.search(r"PART=([^,\s]+)", line, re.I).group(1).upper()
                cur_i = name
                inst[name] = {"part": part, "t": np.zeros(3), "rot": None, "cyl": None}
                mode = "inst"
            elif u.startswith("*END INSTANCE"):
                cur_i = None
            elif cur_i and u.startswith("*SURFACE") and "CYLINDER" in u:
                mode = "cyl"
                inst[cur_i]["cyl"] = []
            elif u.startswith("*TRANSFORM"):
                mode = "transform"
            elif u.startswith("*ELEMENT") and "CONN3D2" in u and cur is None:
                mode = "conn"
            elif u.startswith("*CONNECTOR LOAD") or u.startswith("*CLOAD"):
                mode = "load"
            elif u.startswith("*CONNECTOR ELASTICITY"):
                mode = "celas"
            elif u.startswith("*CONNECTOR BEHAVIOR"):
                pending = re.search(r"NAME=([^,\s]+)", line, re.I).group(1)
            elif u.startswith("*MATERIAL"):
                pending = re.search(r"NAME=([^,\s]+)", line, re.I).group(1)
            elif u.startswith("*ELASTIC") or u.startswith("*HYPERELASTIC"):
                mode = "mat"
            elif u.startswith("*SURFACE BEHAVIOR"):
                mode = "sbeh"
            continue
        v = [x.strip() for x in line.split(",") if x.strip()]
        if not v:
            continue
        if mode == "node":
            parts[cur][int(v[0])] = np.array([float(x) for x in v[1:4]])
        elif mode == "inst":
            nums = [float(x) for x in v]
            if len(nums) == 3:
                inst[cur_i]["t"] = np.array(nums)
            elif len(nums) == 7:
                inst[cur_i]["rot"] = (nums[0:3], nums[3:6], nums[6])
        elif mode == "cyl":
            inst[cur_i]["cyl"].append([float(x) for x in v[1:3]])
        elif mode == "transform":
            transform = np.array([float(x) for x in v])
            mode = None
        elif mode == "conn":
            if len(v) == 3:
                wires.append((v[1], v[2]))
        elif mode == "load":
            settings.setdefault("loads", []).append(line.strip())
        elif mode == "celas":
            settings.setdefault("connector", {})[pending] = float(v[0])
            mode = None
        elif mode == "mat":
            settings.setdefault("materials", {})[pending] = line.strip()
            mode = None
        elif mode == "sbeh":
            settings["contact_stiffness"] = line.strip()
            mode = None
    return {"parts": parts, "inst": inst, "transform": transform, "wires": wires,
            "settings": settings}


def _place(inst, X):
    """Instance transform: translation first, then rotation about the axis a-b."""
    X = np.asarray(X, float) + inst["t"]
    if inst["rot"] is not None:
        a, b, ang = inst["rot"]
        R = _rot(a, b, ang)
        X = (X - np.asarray(a)) @ R.T + np.asarray(a)
    return X


def _inst_of(d, part):
    for k, v in d["inst"].items():
        if v["part"] == part.upper():
            return k, v
    return None, None


def _part_xyz(d, part):
    nodes = d["parts"][part.upper()]
    ids = np.array(sorted(nodes))
    X = np.array([nodes[i] for i in ids])
    _, inst = _inst_of(d, part)
    return ids, (_place(inst, X) if inst else X), inst


# --------------------------------------------------------------------------- matching
def _rigid_offset(A, B, max_shift=10.0, n_sample=80, seed=0):
    """Translation t so that B + t matches A (same mesh, any node numbering, either set may
    contain extra nodes). Identical meshes: every node votes for the same t (exact); then the
    vote is refined on the coinciding nodes."""
    rng = np.random.default_rng(seed)
    tree = cKDTree(A)
    sample = B[rng.choice(len(B), min(n_sample, len(B)), replace=False)]
    votes = {}
    for b, near in zip(sample, tree.query_ball_point(sample, max_shift)):
        for t in np.round((A[near] - b) / 0.02).astype(int):
            k = tuple(t)
            votes[k] = votes.get(k, 0) + 1
    best = np.array(max(votes, key=votes.get)) * 0.02
    t = best
    for _ in range(3):
        d, k = tree.query(B + t)
        ok = d < 0.1
        if ok.sum() < 10:
            break
        t = t + np.median(A[k[ok]] - (B[ok] + t), axis=0)
    d, _ = tree.query(B + t)
    return t, d


def match(cfg, manual_path):
    """Returns (variant dict, report lines)."""
    d = parse(manual_path)
    rep, var = [], {}
    f = cfg["files"]
    fem = mesh.load_part(f["femur_mesh"], "femur")
    pat = mesh.load_part(f["patella_mesh"], "patella")

    # femur / patella position
    _, Fm, _ = _part_xyz(d, "Femur")
    tf, df = _rigid_offset(Fm, fem.xyz)
    rep.append("femur      : offset of the hand-built femur %s mm (residual %.3f mm)"
               % (np.round(tf, 3).tolist(), np.median(df)))
    _, Pm, pinst = _part_xyz(d, "Patella")
    tp, dp = _rigid_offset(Pm, pat.xyz)
    rep.append("patella    : hand-built patella offset %s mm (residual %.3f mm)%s"
               % (np.round(tp, 3).tolist(), np.median(dp),
                  "  [instance translated in CAE]" if pinst and pinst["t"].any() else ""))
    if np.median(df) > 0.05 or np.median(dp) > 0.05:
        rep.append("  WARNING: the hand-built femur/patella mesh is not the same mesh as the one "
                   "in the patient folder (residual > 0.05 mm) - the comparison mixes geometries")
    if np.linalg.norm(tp - tf) > 0.01:
        var.setdefault("patella", {})["translate"] = [round(float(x), 4) for x in tp - tf]

    # soft tissue: exact node positions
    st = {}
    for part, key in (("TENDON", "tendon"), ("VI", "vi")):
        ids, X, inst = _part_xyz(d, part)
        st[key] = X[:400].tolist()
        if inst is not None and (inst["t"].any() or inst["rot"] is not None):
            rep.append("%-10s : instance moved in CAE: translation %s%s"
                       % (part, inst["t"].tolist(),
                          (", rotation %s" % (inst["rot"],)) if inst["rot"] else ""))
        else:
            rep.append("%-10s : not moved in CAE" % part)
    var["soft_tissue"] = {"from_inp": os.path.abspath(manual_path)}

    # femur coordinate system
    if d["transform"] is not None:
        x, y = d["transform"][:3], d["transform"][3:6]
        var["femur_csys"] = {"axes": {"x": [round(float(v), 9) for v in x],
                                      "y": [round(float(v), 9) for v in y]}}
        rep.append("femur CSYS : x %s  y %s" % (np.round(x, 4).tolist(), np.round(y, 4).tolist()))

    # tibial plane
    _, pl = _inst_of(d, "PLANE")
    if pl is not None and pl["cyl"]:
        (x0, y0), (x1, y1) = pl["cyl"][0], pl["cyl"][1]
        loc = np.array([[x0, y0, 0.0], [x1, y1, 0.0], [x0, y0, 10.0]])
        g = _place(pl, loc)
        n = np.cross(g[1] - g[0], g[2] - g[0])
        n /= np.linalg.norm(n)
        cart = fem.coords(np.unique(fem.cart[:, 1:])) + tf
        if (cart.mean(0) - g[0]) @ n < 0:
            n = -n
        gap = float(((cart - g[0]) @ n).min())
        var["plane"] = {"point": [round(float(v), 5) for v in g[0] - tf],
                        "normal": [round(float(v), 7) for v in n]}
        rep.append("plane      : normal %s, gap to the femoral cartilage %.3f mm"
                   % (np.round(n, 4).tolist(), gap))

    # MPFL nodes: closest mesh nodes of the case meshes to the hand-picked ones
    fem_skin = np.unique(fem.skin[:, 1:])
    pat_skin = np.unique(pat.skin[:, 1:])
    tf_ = cKDTree(fem.coords(fem_skin) + tf)
    tp_ = cKDTree(pat.coords(pat_skin) + tp)
    Fn, Pn = d["parts"]["FEMUR"], d["parts"]["PATELLA"]
    finst, pinst2 = (_inst_of(d, "Femur")[1], _inst_of(d, "Patella")[1])
    pn, fn, dist = [], [], []
    for a, b in d["wires"]:
        ia, na = a.split(".")
        ib, nb = b.split(".")
        if "PAT" in ia.upper() and "FEM" in ib.upper():
            xp = _place(pinst2, Pn[int(na)][None])[0]
            xf = _place(finst, Fn[int(nb)][None])[0]
            d1, k1 = tp_.query(xp)
            d2, k2 = tf_.query(xf)
            pn.append(int(pat_skin[k1]))
            fn.append(int(fem_skin[k2]))
            dist.append(max(d1, d2))
    if pn:
        var["mpfl"] = {"patella_nodes": pn, "femur_nodes": fn}
        rep.append("MPFL       : %d wires, matched to mesh nodes within %.3f mm" % (len(pn), max(dist)))

    # settings that the variant does not change: just compare
    s = d["settings"]
    rep.append("hand-built loads      : %s" % "; ".join(s.get("loads", [])))
    rep.append("hand-built connectors : %s" % s.get("connector"))
    rep.append("hand-built contact    : pressure-overclosure %s" % s.get("contact_stiffness"))
    for k, v in sorted(s.get("materials", {}).items()):
        rep.append("hand-built material   : %-22s %s" % (k, v))
    return var, rep, st


def to_yaml(name, var, indent=2):
    """Variant dict -> YAML text under variant_defs: <name>: (lists inline)."""
    out = ["  %s:" % name]

    def emit(d, lev):
        for k, v in d.items():
            pad = " " * (indent * lev)
            if isinstance(v, dict):
                out.append("%s%s:" % (pad, k))
                emit(v, lev + 1)
            elif isinstance(v, (list, tuple)):
                out.append("%s%s: [%s]" % (pad, k, ", ".join(str(x) for x in v)))
            elif isinstance(v, str):
                out.append('%s%s: "%s"' % (pad, k, v.replace("\\", "/")))
            else:
                out.append("%s%s: %s" % (pad, k, v))
    emit(var, 2)
    return "\n".join(out)


def write_variant(case_dir, name, var):
    """Add/replace variant `name` under variant_defs in pfj_case.yaml."""
    path = os.path.join(case_dir, config.CASE_FILE)
    lines = open(path).read().splitlines() if os.path.exists(path) else []
    block = to_yaml(name, var).splitlines()
    try:
        top = next(i for i, l in enumerate(lines) if re.match(r"^variant_defs:\s*(#.*)?$", l))
    except StopIteration:
        lines += ["variant_defs:"] + block
    else:
        i = top + 1
        start = end = None
        while i < len(lines) and (lines[i].startswith(" ") or not lines[i].strip()):
            if re.match(r"^  %s:" % re.escape(name), lines[i]):
                start = i
                end = i + 1
                while end < len(lines) and (lines[end].startswith("    ") or not lines[end].strip()):
                    end += 1
                break
            i += 1
        if start is None:
            lines[top + 1:top + 1] = block
        else:
            lines[start:end] = block
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def soft_tissue_from_inp(path, nT=20, nN=20):
    """TENDON and VI node positions of a hand-built job (incl. instance moves)."""
    d = parse(path)
    out = {}
    for part, key in (("TENDON", "tendon"), ("VI", "vi")):
        ids, X, _ = _part_xyz(d, part)
        X = X[np.argsort(ids)][:nT * nN]
        out[key] = X.reshape(nT, nN, 3)
    return out
