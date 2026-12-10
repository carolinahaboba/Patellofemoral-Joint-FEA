"""Bone + cartilage hex meshes (Sculpt output) -> clean parts for Abaqus.

Replaces the manual Cubit block/sideset step of the SOP. Works from either
  * the raw Cubit Abaqus export (any block order/names), or
  * the Sculpt/epu Exodus file (.e), read with scipy (netCDF4 only for HDF5-type files).

Which block is bone and which is cartilage is decided automatically (bone = larger
volume), and all surfaces are rebuilt from the mesh topology:
  bone_surf     S4R skin of the whole bone block (incl. the bone-cartilage interface;
                these shells carry the rigid body and hold the cartilage back)
  CartilageArt  cartilage boundary faces NOT touching bone (articular side)
  cart_back     cartilage faces shared with bone
  Bone_Surf_fem bone boundary faces NOT touching cartilage

or from the femur / patella part of a hand-built Abaqus/CAE job (validation: the same mesh as
the hand-built model). Those parts have no bone hexes (deleted in CAE), only the cartilage
hexes and the bone shells; the bone volume for the mass is then the volume inside the shells.
"""
import os
import re

import numpy as np

from . import io
from .geometry import _hex_moments, shell_moments

# Abaqus C3D8 face definitions (1-based local nodes)
HEX_FACES = {1: (0, 1, 2, 3), 2: (4, 7, 6, 5), 3: (0, 4, 5, 1),
             4: (1, 5, 6, 2), 5: (2, 6, 7, 3), 6: (3, 7, 4, 0)}


class Part:
    """A bone + cartilage part ready to be written into the Abaqus job."""

    def __init__(self, name, node_ids, xyz, bone, cart, skin):
        self.name = name
        self.node_ids = node_ids        # (n,)
        self.xyz = xyz                  # (n,3)
        self.bone = bone                # (m,9) C3D8R [id, n1..n8] (kept for mass props only);
                                        # None for a part taken from a job (shells only)
        self.cart = cart                # (k,9) C3D8R
        self.skin = skin                # (s,5) S4R [id, n1..n4], outward normals
        self._idx = np.zeros(node_ids.max() + 1, dtype=int)
        self._idx[node_ids] = np.arange(len(node_ids))
        self._classify()

    # ------------------------------------------------------------------ helpers
    def coords(self, ids):
        return self.xyz[self._idx[np.asarray(ids)]]

    def _faces(self, conn):
        """All faces of hex elements -> (eid, face_no, sorted key (k,4), ordered nodes)."""
        out_e, out_f, out_n = [], [], []
        for fno, loc in HEX_FACES.items():
            out_e.append(conn[:, 0])
            out_f.append(np.full(len(conn), fno))
            out_n.append(conn[:, 1:][:, list(loc)])
        e = np.concatenate(out_e)
        f = np.concatenate(out_f)
        n = np.vstack(out_n)
        return e, f, np.sort(n, axis=1), n

    def _canon(self):
        """Node id -> one id per position (nodes at the same place, to 1e-4 mm, share it)."""
        q = np.round(self.xyz / 1e-4).astype(np.int64)
        _, inv = np.unique(q, axis=0, return_inverse=True)
        c = np.zeros(self.node_ids.max() + 1, dtype=np.int64)
        c[self.node_ids] = inv.ravel()
        return c

    def _classify(self):
        ce, cf, ck, cn = self._faces(self.cart)
        if self.bone is not None:
            be, bf, bk, bn = self._faces(self.bone)
            bk_u, b_cnt = np.unique(bk, axis=0, return_counts=True)
            b_bnd = bk_u[b_cnt == 1]
        else:
            # no bone hexes (part of a hand-built job): the bone boundary is the shell skin.
            # Faces are matched by node position, in case the shells and the cartilage do not
            # share their nodes at the interface.
            canon = self._canon()
            bn = self.skin[:, 1:]
            bk = np.sort(canon[bn], axis=1)
            ck = np.sort(canon[cn], axis=1)
            b_bnd = np.unique(bk, axis=0)
        ck = ck.astype(np.int64)
        bk = bk.astype(np.int64)
        b_bnd = b_bnd.astype(np.int64)
        ck_u, c_cnt = np.unique(ck, axis=0, return_counts=True)
        c_bnd = ck_u[c_cnt == 1]
        view = lambda a: np.ascontiguousarray(a).view(np.dtype((np.void, a.dtype.itemsize * 4))).ravel()
        b_bnd_v, c_bnd_v = view(b_bnd), view(c_bnd)
        interface = np.intersect1d(b_bnd_v, c_bnd_v)
        ckv = view(ck)
        on_c_bnd = np.isin(ckv, c_bnd_v)
        on_iface = np.isin(ckv, interface)
        art = on_c_bnd & ~on_iface
        back = on_c_bnd & on_iface
        self.cart_art = {fno: np.sort(ce[art & (cf == fno)]) for fno in HEX_FACES}
        self.cart_back = {fno: np.sort(ce[back & (cf == fno)]) for fno in HEX_FACES}
        bkv = view(bk)
        self.bone_ext_faces = bn[np.isin(bkv, b_bnd_v) & ~np.isin(bkv, interface)]
        self.n_interface = len(interface)
        self.surface_fixes = {}

    def repair_articular(self):
        """Troubleshooting only (python -m pfj fixsurface): see _clean_articular."""
        self._clean_articular()

    # ------------------------------------------------------------------ surface repair
    def _clean_articular(self, fold_cos=-0.5, max_iter=20):
        """Abaqus contact initialization rejects surfaces with 'complex intersections and/or
        discontinuous normals'. Remove from CARTILAGEART (only from the surface; the elements
        stay) the faces at
          * non-manifold edges (shared by > 2 surface faces),
          * non-manifold vertices (surface fans touching only at a node),
          * sharp folds (normals of two faces sharing an edge differ by > 120 deg),
        repeating until the surface is clean. These spots are at the cartilage rim."""
        row = {e: i for i, e in enumerate(self.cart[:, 0])}
        faces = [(e, fno) for fno, ids in self.cart_art.items() for e in ids]
        removed = {"non-manifold edge": 0, "non-manifold vertex": 0, "fold": 0}
        removed_xyz = []
        for _ in range(max_iter):
            if not faces:
                break
            conn = np.array([self.cart[row[e], 1:][list(HEX_FACES[f])] for e, f in faces])
            P = self.xyz[self._idx[conn]]
            n = np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 1])
            n /= np.maximum(np.linalg.norm(n, axis=1), 1e-12)[:, None]
            # edges
            ed = np.vstack([np.sort(conn[:, [k, (k + 1) % 4]], axis=1) for k in range(4)])
            owner = np.tile(np.arange(len(conn)), 4)
            key, inv, cnt = np.unique(ed, axis=0, return_inverse=True, return_counts=True)
            inv = inv.ravel()
            bad = set(owner[cnt[inv] > 2].tolist())
            kind = {i: "non-manifold edge" for i in bad}
            # folds on manifold edges
            two = np.where(cnt == 2)[0]
            o = np.argsort(inv, kind="stable")
            starts = np.searchsorted(inv[o], two)
            a, b = owner[o][starts], owner[o][starts + 1]
            fold = (n[a] * n[b]).sum(1) < fold_cos
            for i, j in zip(a[fold], b[fold]):
                for k in (i, j):
                    if k not in kind:
                        kind[k] = "fold"
            # non-manifold vertices
            vf = {}
            for i, q in enumerate(conn):
                for v in q:
                    vf.setdefault(int(v), []).append(i)
            for v, fs in vf.items():
                if len(fs) < 2:
                    continue
                par = {f: f for f in fs}

                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]
                        x = par[x]
                    return x
                nb = {}
                for f in fs:
                    q = list(conn[f])
                    k = q.index(v)
                    for w in (q[(k + 1) % 4], q[(k - 1) % 4]):
                        nb.setdefault(int(w), []).append(f)
                for l in nb.values():
                    for g in l[1:]:
                        par[find(g)] = find(l[0])
                groups = {}
                for f in fs:
                    groups.setdefault(find(f), []).append(f)
                if len(groups) > 1:                     # keep the largest fan, drop the rest
                    keep = max(groups.values(), key=len)
                    for g in groups.values():
                        if g is not keep:
                            for f in g:
                                kind.setdefault(f, "non-manifold vertex")
            if not kind:
                break
            for i, k in kind.items():
                removed[k] += 1
                removed_xyz.append(P[i].mean(0))
            faces = [fc for i, fc in enumerate(faces) if i not in kind]
        self.cart_art = {fno: np.sort(np.array([e for e, f in faces if f == fno], dtype=int))
                         for fno in HEX_FACES}
        self.surface_fixes = removed
        self.surface_fix_xyz = np.array(removed_xyz).reshape(-1, 3)

    # ------------------------------------------------------------------ mass
    def mass_moments(self, rho_bone, rho_cart, shell_thickness=1.0):
        """Moments of the whole part as Abaqus 'Query mass properties' gives them before the
        bone solid is deleted: bone solid + cartilage + 1 mm bone shell."""
        P = lambda c: self.xyz[self._idx[c[:, 1:]]]
        vb = _hex_moments(P(self.bone)) if self.bone is not None else \
            closed_shell_volume_moments(P(_orient_closed(self.skin, self._canon())))
        vc = _hex_moments(P(self.cart))
        a, m1, m2 = shell_moments(P(self.skin))
        vs = (a * shell_thickness, m1 * shell_thickness, m2 * shell_thickness)
        return [(rho_bone, vb), (rho_cart, vc), (rho_bone, vs)]

    def summary(self):
        s = ("%s: %d nodes, %d bone hex (deleted in the job), %d cartilage hex, %d bone shells, "
             "%d articular faces, %d cartilage-bone interface faces"
             % (self.name, len(self.node_ids), len(self.bone) if self.bone is not None else 0,
                len(self.cart), len(self.skin),
                sum(len(v) for v in self.cart_art.values()), self.n_interface))
        if getattr(self, "art_from_job", False):
            s += " (articular faces as in the job's CARTILAGEART)"
        fx = getattr(self, "surface_fixes", {})
        if sum(fx.values()):
            s += ("\n    articular surface repaired for Abaqus: removed %s faces (at %s)"
                  % (", ".join("%d %s" % (v, k) for k, v in fx.items() if v),
                     "; ".join(str(np.round(p, 1).tolist()) for p in self.surface_fix_xyz[:5])
                     + (" ..." if len(self.surface_fix_xyz) > 5 else "")))
        return s


def _orient_closed(skin, canon):
    """Shells (s,5) with one consistent orientation (neighbours run their common edge in
    opposite directions), found by walking over the edges; the sign does not matter here."""
    q = skin[:, 1:]
    c = canon[q]
    edges = {}
    for i, r in enumerate(c):
        for k in range(4):
            a, b = int(r[k]), int(r[(k + 1) % 4])
            edges.setdefault((min(a, b), max(a, b)), []).append((i, a < b))
    flip = np.zeros(len(q), dtype=bool)
    seen = np.zeros(len(q), dtype=bool)
    for start in range(len(q)):
        if seen[start]:
            continue
        seen[start] = True
        stack = [start]
        while stack:
            i = stack.pop()
            r = c[i]
            for k in range(4):
                a, b = int(r[k]), int(r[(k + 1) % 4])
                fwd = (a < b) != flip[i]
                for j, fj in edges[(min(a, b), max(a, b))]:
                    if j != i and not seen[j]:
                        seen[j] = True
                        flip[j] = (fj == fwd)          # same direction -> flip j
                        stack.append(j)
    out = skin.copy()
    out[flip, 1:] = out[flip, 1:][:, ::-1]
    return out


def closed_shell_volume_moments(P):
    """P (s,4,3) quads of a closed, consistently oriented surface -> volume, first moment,
    second moment sum(x x^T dV) of the solid inside (sum of tetrahedra to a centre point)."""
    c0 = P.reshape(-1, 3).mean(0)
    V, m1, m2 = 0.0, np.zeros(3), np.zeros((3, 3))
    for tri in ((0, 1, 2), (0, 2, 3)):
        a, b, c = (P[:, t] - c0 for t in tri)
        v = np.einsum("ni,ni->n", a, np.cross(b, c)) / 6.0
        s = a + b + c
        V += v.sum()
        m1 += (v[:, None] * s).sum(0) / 4.0
        m2 += np.einsum("n,nij->ij", v / 20.0,
                        np.einsum("ni,nj->nij", a, a) + np.einsum("ni,nj->nij", b, b)
                        + np.einsum("ni,nj->nij", c, c) + np.einsum("ni,nj->nij", s, s))
    if V < 0:                                   # inward normals: same numbers, other sign
        V, m1, m2 = -V, -m1, -m2
    m2 = m2 + np.outer(c0, m1) + np.outer(m1, c0) + V * np.outer(c0, c0)
    m1 = m1 + V * c0
    return V, m1, m2


def from_job_inp(path, name):
    """Part `name` (femur / patella) of a hand-built Abaqus/CAE job: its cartilage hexes and
    bone shells, node and element numbers as in the job, in the part's own coordinates (the
    instance moves of that job are not applied: the patient's settings carry them)."""
    with open(path, encoding="latin-1") as f:
        lines = f.read().splitlines()
    starts = {}
    for i, l in enumerate(lines):
        m = re.match(r"\*Part,\s*name=([^,\s]+)", l, re.I)
        if m:
            starts[m.group(1)] = i
    key = [k for k in starts if k.upper() == name.upper()] or \
          [k for k in starts if k.upper().startswith(name.upper()[:3])]
    if len(key) != 1:
        raise ValueError("%s: no single part for the %s (parts: %s)"
                         % (path, name, ", ".join(starts)))
    a = starts[key[0]]
    b = next(i for i in range(a, len(lines)) if lines[i].upper().startswith("*END PART"))
    m = io.mesh_from_lines(lines[a + 1:b], path, skip_unknown=True)
    ids, xyz = m["nodes"]
    hexes = [c for t, c in m["elements"].values() if t.startswith("C3D8")]
    shells = [c for t, c in m["elements"].values() if t.startswith("S4")]
    tris = [t for t, c in m["elements"].values() if t.startswith("S3")]
    if not hexes or not shells or tris:
        raise ValueError("%s, part %s: expected cartilage hexes and quadrilateral bone shells "
                         "(found %d hex, %d S4, %d S3 blocks)"
                         % (path, key[0], len(hexes), len(shells), len(tris)))
    cart, skin = np.vstack(hexes), np.vstack(shells)
    used = np.isin(ids, np.concatenate([cart[:, 1:].ravel(), skin[:, 1:].ravel()]))
    part = Part(name, ids[used], xyz[used], None, cart, skin)   # without reference points
    part.source = "%s (part %s)" % (path, key[0])
    # the articular contact surface exactly as that job has it (not rebuilt from the mesh)
    art = job_element_surface(lines[a + 1:b], "CARTILAGEART")
    if art is not None:
        bad = np.setdiff1d(np.concatenate(list(art.values())), cart[:, 0])
        if len(bad):
            raise ValueError("%s, part %s: CARTILAGEART uses %d elements that are not "
                             "cartilage hexes" % (path, key[0], len(bad)))
        part.cart_art = art
        part.art_from_job = True
    return part


def _options(head):
    """'*Surface, type=ELEMENT, name=X' -> {'TYPE': 'ELEMENT', 'NAME': 'X'} (upper case)."""
    out = {}
    for x in head.split(",")[1:]:
        k, _, v = x.partition("=")
        out[k.strip().upper()] = v.strip().strip('"').upper()
    return out


def job_element_surface(lines, name):
    """{face no: element ids} of the element-based surface `name` in the .inp lines of one
    part, or None if the part has no such surface. Elsets may use  generate  and repeat."""
    kw = [i for i, l in enumerate(lines) if l.startswith("*") and not l.startswith("**")]
    kw.append(len(lines))
    elsets, rows = {}, None
    for a, b in zip(kw[:-1], kw[1:]):
        head, up = lines[a], lines[a].upper()
        body = [l for l in lines[a + 1:b] if l.strip() and not l.startswith("**")]
        o = _options(head)
        if up.startswith("*ELSET"):
            try:
                v = [int(x) for l in body for x in l.split(",") if x.strip()]
            except ValueError:                      # an elset of elsets: not used here
                continue
            if "GENERATE" in o:
                v = [e for s, t, k in zip(v[0::3], v[1::3], v[2::3]) for e in range(s, t + 1, k)]
            elsets[o["ELSET"]] = elsets.get(o["ELSET"], []) + v
        elif up.startswith("*SURFACE") and not up.startswith("*SURFACE ") \
                and o.get("NAME") == name.upper() and o.get("TYPE", "ELEMENT") == "ELEMENT":
            rows = [[x.strip().strip('"') for x in l.split(",")] for l in body]
    if rows is None:
        return None
    out = {f: [] for f in HEX_FACES}
    for r in rows:
        face = r[1].upper() if len(r) > 1 else ""
        if not re.fullmatch(r"S[1-6]", face):
            raise ValueError("surface %s: face %r is not S1..S6" % (name, face))
        out[int(face[1])] += [int(r[0])] if r[0].isdigit() else elsets[r[0].upper()]
    return {f: np.unique(np.array(v, dtype=int)) for f, v in out.items()}


def load_parts(cfg):
    """(femur, patella) of a patient: the Sculpt/Cubit meshes, or, with  mesh: from_inp: <job>
    in pfj_case.yaml, the meshes of that (hand-built) job."""
    mo = cfg.get("mesh") or {}
    rep = bool(mo.get("repair_articular"))
    src = mo.get("from_inp")
    if src:
        if not os.path.isabs(src):
            src = os.path.join(cfg["case_dir"], src)
        parts = [from_job_inp(src, k) for k in ("femur", "patella")]
    else:
        f = cfg["files"]
        if not f["femur_mesh"] or not f["patella_mesh"]:
            raise FileNotFoundError("femur/patella meshes not found (femur_%s.e, patella_%s.e): "
                                    "run  python -m pfj sculpt  on this patient folder first"
                                    % (cfg["id"], cfg["id"]))
        parts = [load_part(f[k + "_mesh"], k) for k in ("femur", "patella")]
    if rep:
        for p in parts:
            p.repair_articular()
    return parts


def _hex_volume(xyz, idx, conn):
    v, _, _ = _hex_moments(xyz[idx[conn[:, 1:]]])
    return v


def _make_skin(xyz, idx, bone, first_id):
    """S4R shells on every boundary face of the bone block, normals pointing outward."""
    faces = np.vstack([bone[:, 1:][:, list(loc)] for loc in HEX_FACES.values()])
    owner = np.concatenate([np.arange(len(bone))] * 6)
    key = np.sort(faces, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    bnd = cnt[inv.ravel()] == 1
    f = faces[bnd]
    own = owner[bnd]
    P = xyz[idx[f]]
    n = np.cross(P[:, 1] - P[:, 0], P[:, 3] - P[:, 0])
    cen_f = P.mean(1)
    cen_e = xyz[idx[bone[own, 1:]]].mean(1)
    flip = ((cen_f - cen_e) * n).sum(1) < 0
    f[flip] = f[flip][:, ::-1]
    ids = np.arange(first_id, first_id + len(f))
    return np.column_stack([ids, f])


def from_blocks(name, node_ids, xyz, hex_blocks, skin=None):
    """hex_blocks: list of (m,9) C3D8 arrays. The larger-volume block is bone."""
    if len(hex_blocks) != 2:
        raise ValueError("%s: expected 2 volumes (bone + cartilage), found %d"
                         % (name, len(hex_blocks)))
    idx = np.zeros(node_ids.max() + 1, dtype=int)
    idx[node_ids] = np.arange(len(node_ids))
    vols = [_hex_volume(xyz, idx, b) for b in hex_blocks]
    bone, cart = (hex_blocks[0], hex_blocks[1]) if vols[0] >= vols[1] else (hex_blocks[1], hex_blocks[0])
    if skin is None:
        last = max(b[:, 0].max() for b in hex_blocks)
        skin = _make_skin(xyz, idx, bone, last + 1)
    return Part(name, node_ids, xyz, bone, cart, skin)


def from_cubit_inp(path, name):
    """Cubit 'export abaqus' file (with or without the block naming of the SOP)."""
    m = io.read_inp_mesh(path)
    ids, xyz = m["nodes"]
    hexes = [c for t, c in m["elements"].values() if t.startswith("C3D8")]
    shells = [c for t, c in m["elements"].values() if t.startswith("S4")]
    if len(hexes) > 2:
        raise ValueError("%s has %d hex blocks; expected bone + cartilage" % (path, len(hexes)))
    part = from_blocks(name, ids, xyz, hexes, skin=None)
    if shells:
        # keep Cubit's skin numbering when its 'skin block' was exported
        cubit_skin = np.vstack(shells)
        if len(cubit_skin) == len(part.skin):
            part.skin = _orient_like(part.skin, cubit_skin)
    return part


def _orient_like(mine, theirs):
    """Use Cubit's shell element ids and node order (same faces, verified by node keys)."""
    k1 = np.sort(mine[:, 1:], axis=1)
    k2 = np.sort(theirs[:, 1:], axis=1)
    o1 = np.lexsort(k1.T[::-1])
    o2 = np.lexsort(k2.T[::-1])
    if not np.array_equal(k1[o1], k2[o2]):
        return mine
    return theirs


def _open_netcdf(path):
    with open(path, "rb") as f:
        magic = f.read(4)
    if magic[:3] == b"CDF":                      # classic / 64-bit offset: scipy reads it
        from scipy.io import netcdf_file
        return netcdf_file(path, "r", mmap=False)
    try:                                         # HDF5-based exodus
        from netCDF4 import Dataset
    except ImportError:
        raise ImportError("%s is a netCDF-4 file: run  pip install netCDF4" % path)
    return Dataset(path)


def from_exodus(path, name):
    """Sculpt/epu Exodus II file (.e) -> Part. No Cubit needed."""
    ds = _open_netcdf(path)
    xyz = np.column_stack([np.array(ds.variables[v][:], dtype=float)
                           for v in ("coordx", "coordy", "coordz")]) \
        if "coordx" in ds.variables else np.array(ds.variables["coord"][:], dtype=float).T
    node_ids = np.arange(1, len(xyz) + 1)
    blocks = []
    first = 1
    k = 1
    while "connect%d" % k in ds.variables:
        c = np.asarray(ds.variables["connect%d" % k][:], dtype=int)
        if c.shape[1] == 8:
            ids = np.arange(first, first + len(c))
            blocks.append(np.column_stack([ids, c]))
        first += len(c)
        k += 1
    ds.close()
    return from_blocks(name, node_ids, xyz, blocks)


def load_part(path, name, repair=False):
    ext = os.path.splitext(path)[1].lower()
    if ext in (".e", ".exo", ".g") or ".e." in os.path.basename(path):
        part = from_exodus(path, name)
    else:
        part = from_cubit_inp(path, name)
    if repair:
        part.repair_articular()
    return part
