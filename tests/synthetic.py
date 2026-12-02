"""A small synthetic knee (boxes, no patient data) for the tests.

Scan coordinates as the pipeline expects them (LPS, mm): x = patient left, y = posterior
(anterior = -y), z = up. Hexahedral meshes are written as Cubit-style .inp files, the other
geometry as STL, the landmark rows as Slicer .fcsv files.
"""
import os

import numpy as np


def _grid_mesh(xs, ys, zs, material):
    """Structured hex mesh; material(xc, yc, zc) -> 'bone' / 'cart' / None for each cell."""
    nid = {}
    nodes = []
    for k, z in enumerate(zs):
        for j, y in enumerate(ys):
            for i, x in enumerate(xs):
                nid[i, j, k] = len(nodes) + 1
                nodes.append((x, y, z))
    blocks = {"bone": [], "cart": []}
    eid = 1
    for k in range(len(zs) - 1):
        for j in range(len(ys) - 1):
            for i in range(len(xs) - 1):
                m = material(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1]),
                             0.5 * (zs[k] + zs[k + 1]))
                if m is None:
                    continue
                c = [nid[i, j, k], nid[i + 1, j, k], nid[i + 1, j + 1, k], nid[i, j + 1, k],
                     nid[i, j, k + 1], nid[i + 1, j, k + 1], nid[i + 1, j + 1, k + 1],
                     nid[i, j + 1, k + 1]]
                blocks[m].append([eid] + c)
                eid += 1
    used = sorted({n for b in blocks.values() for e in b for n in e[1:]})
    return [(n,) + nodes[n - 1] for n in used], blocks


def _write_inp(path, nodes, blocks):
    with open(path, "w") as f:
        f.write("*NODE\n")
        for n in nodes:
            f.write("%d, %.6f, %.6f, %.6f\n" % n)
        for name, els in (("Bone", blocks["bone"]), ("Cartilage", blocks["cart"])):
            f.write("*ELEMENT, TYPE=C3D8, ELSET=%s\n" % name)
            for e in els:
                f.write(", ".join(str(v) for v in e) + "\n")


def _box_stl(path, lo, hi, n=6):
    """Closed box surface, each face split into n x n squares (ASCII STL)."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    tris = []
    for axis in range(3):
        for side in (lo[axis], hi[axis]):
            u, v = [a for a in range(3) if a != axis]
            for a in range(n):
                for b in range(n):
                    def p(da, db):
                        q = np.zeros(3)
                        q[axis] = side
                        q[u] = lo[u] + (hi[u] - lo[u]) * (a + da) / n
                        q[v] = lo[v] + (hi[v] - lo[v]) * (b + db) / n
                        return q
                    tris.append((p(0, 0), p(1, 0), p(1, 1)))
                    tris.append((p(0, 0), p(1, 1), p(0, 1)))
    with open(path, "w") as f:
        f.write("solid box\n")
        for t in tris:
            f.write("facet normal 0 0 0\nouter loop\n")
            for q in t:
                f.write("vertex %.6f %.6f %.6f\n" % tuple(q))
            f.write("endloop\nendfacet\n")
        f.write("endsolid box\n")


def _fcsv_rows(folder, pts):
    os.makedirs(folder, exist_ok=True)
    for i, p in enumerate(pts, 1):
        with open(os.path.join(folder, "p%d.fcsv" % i), "w") as f:
            f.write("# CoordinateSystem = LPS\n")
            f.write("p%d,%.4f,%.4f,%.4f,0,0,0,1,1,1,0,p%d,,\n" % ((i,) + tuple(p) + (i,)))


def make_case(folder, name="TEST01"):
    """Write a complete synthetic patient folder; returns its path."""
    os.makedirs(folder, exist_ok=True)
    step = lambda a, b, d: list(np.arange(a, b + 1e-9, d))
    # femur: bone box with a 3 mm cartilage layer under it and in front of its lower part
    fx = step(-40, 40, 5)
    fy = [-28.0] + step(-25, 25, 5)
    fz = [-3.0] + step(0, 60, 5)

    def femur_mat(x, y, z):
        if z < 0:
            return "cart"
        if y < -25:
            return "cart" if z < 40 else None
        return "bone"
    nodes, blocks = _grid_mesh(fx, fy, fz, femur_mat)
    _write_inp(os.path.join(folder, "femur_%s.inp" % name), nodes, blocks)
    # patella: bone box in front of the femur with cartilage on its posterior face
    px = step(-20, 20, 5)
    py = step(-50, -35, 5) + [-32.0]
    pz = step(20, 60, 5)
    nodes, blocks = _grid_mesh(px, py, pz,
                               lambda x, y, z: "cart" if y > -35 else "bone")
    _write_inp(os.path.join(folder, "patella_%s.inp" % name), nodes, blocks)
    # STL segmentations
    _box_stl(os.path.join(folder, "%s_FEM-B.stl" % name), (-40, -25, 0), (40, 25, 60))
    _box_stl(os.path.join(folder, "%s_FEM-C.stl" % name), (-40, -28, -3), (40, 25, 0))
    _box_stl(os.path.join(folder, "%s_PAT-B.stl" % name), (-20, -50, 20), (20, -35, 60))
    _box_stl(os.path.join(folder, "%s_PAT-C.stl" % name), (-20, -35, 20), (20, -32, 60))
    _box_stl(os.path.join(folder, "%s_TIB-B.stl" % name), (-40, -25, -60), (40, 25, -10))
    # landmark rows (4 points each)
    row = lambda x0, x1, y, z: [(x, y, z) for x in np.linspace(x0, x1, 4)]
    _fcsv_rows(os.path.join(folder, "INFPAT"), row(-10, 10, -50, 21))
    _fcsv_rows(os.path.join(folder, "SUPPAT"), row(-8, 8, -45, 59))
    _fcsv_rows(os.path.join(folder, "TIBTUB"), row(-10, 10, -26, -30))
    _fcsv_rows(os.path.join(folder, "RF"), row(-12, 12, -40, 90))
    with open(os.path.join(folder, "pfj_case.yaml"), "w") as f:
        f.write("side: L\nsoft_tissue:\n  geometry: points\n")
    return folder
