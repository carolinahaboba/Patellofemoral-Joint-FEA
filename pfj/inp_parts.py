"""Read the parts and instances of an Abaqus job written by Abaqus/CAE (node positions incl.
instance translations/rotations). Used by the soft_tissue `from_inp` option: take the
patellar tendon and VI of an existing job instead of building them."""
import re

import numpy as np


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
    with open(path, encoding="latin-1") as f:      # any byte: CAE may write non-ASCII names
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


def soft_tissue_from_inp(path, nT=20, nN=20):
    """TENDON and VI node positions of a hand-built job (incl. instance moves)."""
    d = parse(path)
    out = {}
    for part, key in (("TENDON", "tendon"), ("VI", "vi")):
        ids, X, _ = _part_xyz(d, part)
        X = X[np.argsort(ids)][:nT * nN]
        out[key] = X.reshape(nT, nN, 3)
    return out
