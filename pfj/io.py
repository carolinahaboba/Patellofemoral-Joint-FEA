"""File readers and small writers: STL, Slicer .fcsv points, Cubit/Abaqus .inp meshes."""
import glob
import os
import re
import struct

import numpy as np


# --------------------------------------------------------------------------- STL
def read_stl(path):
    """Return (n_tri*3, 3) float array of triangle vertices (binary or ASCII STL)."""
    with open(path, "rb") as f:
        data = f.read()
    if len(data) >= 84:
        n = struct.unpack("<I", data[80:84])[0]
        if 84 + 50 * n == len(data):
            rec = np.frombuffer(data[84:], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)),
                                                           ("a", "<u2")]))
            return rec["v"].reshape(-1, 3).astype(float)
    # ASCII
    txt = data.decode("ascii", errors="ignore")
    v = re.findall(r"vertex\s+(\S+)\s+(\S+)\s+(\S+)", txt)
    if not v:
        raise ValueError("Could not read STL: %s" % path)
    return np.array(v, dtype=float)


def write_ascii_stl(src, dst, solid="solid"):
    """Copy any STL (binary or ASCII) to an ASCII STL (what Sculpt reads)."""
    v = read_stl(src).reshape(-1, 3, 3)
    n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
    ln = np.linalg.norm(n, axis=1)
    n = n / np.where(ln > 0, ln, 1.0)[:, None]
    out = ["solid %s" % solid]
    for t, nn in zip(v, n):
        out.append("  facet normal %.7e %.7e %.7e" % tuple(nn))
        out.append("    outer loop")
        for p in t:
            out.append("      vertex %.7e %.7e %.7e" % tuple(p))
        out.append("    endloop")
        out.append("  endfacet")
    out.append("endsolid %s" % solid)
    with open(dst, "w") as f:
        f.write("\n".join(out) + "\n")


def stl_points(path):
    """Unique vertices, sorted like MATLAB's stlread (which merges duplicates)."""
    return np.unique(read_stl(path), axis=0)


def stl_mesh(path):
    """(nodes (n,3), triangles (m,3) 0-based) with duplicate vertices merged."""
    v = read_stl(path)
    nodes, inv = np.unique(v, axis=0, return_inverse=True)
    tris = inv.reshape(-1, 3)
    # drop degenerate triangles
    ok = (tris[:, 0] != tris[:, 1]) & (tris[:, 1] != tris[:, 2]) & (tris[:, 0] != tris[:, 2])
    return nodes, tris[ok]


# --------------------------------------------------------------------------- Slicer points
def read_fcsv(path):
    """All control points in one Slicer .fcsv file -> (k,3) array (file coordinates)."""
    pts = []
    coord_sys = "LPS"
    with open(path, encoding="latin-1") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                m = re.search(r"CoordinateSystem\s*=\s*(\S+)", line)
                if m:
                    coord_sys = m.group(1).upper()
                continue
            p = line.split(",")
            if len(p) >= 4:
                try:
                    pts.append([float(p[1]), float(p[2]), float(p[3])])
                except ValueError:
                    pass
    pts = np.array(pts, dtype=float).reshape(-1, 3)
    if coord_sys in ("RAS", "0"):          # Slicer older files: 0 = RAS
        pts[:, :2] *= -1.0                  # RAS -> LPS (STL from Slicer are LPS)
    return pts


def read_mrk_json(path):
    """Slicer >= 4.11 markups file (.mrk.json) -> (k,3) LPS points."""
    import json
    with open(path, encoding="latin-1") as f:
        js = json.load(f)
    pts = []
    for mk in js.get("markups", []):
        cs = str(mk.get("coordinateSystem", "LPS")).upper()
        for cp in mk.get("controlPoints", []):
            p = list(map(float, cp["position"]))
            if cs == "RAS":
                p[0], p[1] = -p[0], -p[1]
            pts.append(p)
    return np.array(pts, dtype=float).reshape(-1, 3)


def read_points_folder(folder):
    """Read every .fcsv (or .mrk.json) in a folder (MATLAB get_pts equivalent).

    Files are read in name order, NaN / all-zero rows dropped, then rows are sorted by z
    (stable), exactly as ST.m did.
    """
    files = sorted(glob.glob(os.path.join(folder, "*.fcsv")))
    jsons = sorted(glob.glob(os.path.join(folder, "*.json")))
    if not files and not jsons:
        raise FileNotFoundError("No .fcsv / .mrk.json files in %s" % folder)
    if files:
        pts = np.vstack([read_fcsv(f)[:1] for f in files])   # ST.m: first point per file
    else:                                     # one json may hold all points of the folder
        pts = np.vstack([read_mrk_json(f) for f in jsons])
    pts = pts[~np.isnan(pts).any(1)]
    pts = pts[(pts != 0).any(1)]
    return pts[np.argsort(pts[:, 2], kind="stable")]


def read_points_any(folder):
    """Like read_points_folder but keeps every point of every file (for multi-point files)."""
    files = sorted(glob.glob(os.path.join(folder, "*.fcsv")))
    return np.vstack([read_fcsv(f) for f in files]) if files else np.zeros((0, 3))


# --------------------------------------------------------------------------- .inp meshes
def _numbers(lines):
    txt = " ".join(l.replace(",", " ") for l in lines)
    return np.array(txt.split(), dtype=float)


def read_inp_mesh(path):
    """Read a single-part .inp (e.g. Cubit export).

    Returns dict with
      nodes:  (ids (n,), xyz (n,3))
      elements: {elset_name: (type, conn (m, 1+nn) int incl. element id)}
    Only *NODE and *ELEMENT blocks are read; everything else is ignored.
    """
    with open(path, encoding="latin-1") as f:
        lines = f.read().splitlines()
    return mesh_from_lines(lines, path)


def mesh_from_lines(lines, src="", skip_unknown=False):
    """*NODE / *ELEMENT blocks of some .inp lines (see read_inp_mesh). skip_unknown: ignore
    element types that are not hexes or shells (e.g. MASS, ROTARYI in a CAE part)."""
    kw = [i for i, l in enumerate(lines) if l.startswith("*") and not l.startswith("**")]
    kw.append(len(lines))
    nodes = None
    elements = {}
    for a, b in zip(kw[:-1], kw[1:]):
        head = lines[a]
        up = head.upper()
        body = [l for l in lines[a + 1:b] if l.strip() and not l.startswith("**")]
        if up.startswith("*NODE") and not up.startswith("*NODE OUTPUT"):
            if not body:
                continue
            arr = _numbers(body).reshape(-1, 4)
            blk = (arr[:, 0].astype(int), arr[:, 1:4])
            if nodes is None:
                nodes = blk
            else:
                nodes = (np.concatenate([nodes[0], blk[0]]), np.vstack([nodes[1], blk[1]]))
        elif up.startswith("*ELEMENT") and not up.startswith("*ELEMENT OUTPUT"):
            et = re.search(r"TYPE\s*=\s*([^,\s]+)", head, re.I).group(1).upper()
            m = re.search(r"ELSET\s*=\s*([^,\s]+)", head, re.I)
            name = m.group(1) if m else "ELSET_%d" % len(elements)
            nn = {"C3D8R": 8, "C3D8": 8, "S4R": 4, "S4": 4, "S3": 3, "S3R": 3, "M3D4R": 4,
                  "C3D4": 4, "C3D10": 10}.get(et)
            if nn is None:
                if skip_unknown:
                    continue
                raise ValueError("Unsupported element type %s in %s" % (et, src))
            conn = _numbers(body).astype(int).reshape(-1, nn + 1)
            if name in elements:                    # CAE: one block per type, no elset
                name = "%s_%d" % (name, len(elements))
            elements[name] = (et, conn)
    return {"nodes": nodes, "elements": elements}


# --------------------------------------------------------------------------- writers
def fmt_ids(ids, per_line=16):
    ids = list(ids)
    out = []
    for i in range(0, len(ids), per_line):
        out.append(", ".join(str(int(x)) for x in ids[i:i + per_line]))
    return "\n".join(out)


def fmt_float(x):
    return repr(float(x))
