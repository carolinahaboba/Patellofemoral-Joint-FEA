"""Geometric rules of the build: landmark rows, epicondyles, tibial plane, cartilage surfaces."""
import numpy as np

from pfj import landmarks, mesh, soft_tissue


def test_rows_tendon_and_quadriceps_end_exactly_on_the_rows():
    rows = {"INFPAT": np.array([[x, -50, 21] for x in (-10, -3, 3, 10)], float),
            "TIBTUB": np.array([[x, -26, -30] for x in (-10, -3, 3, 10)], float),
            "SUPPAT": np.array([[x, -45, 59] for x in (-8, -3, 3, 8)], float),
            "RF": np.array([[x, -40, 90] for x in (-12, -4, 4, 12)], float)}
    p = {"num_tendons": 20, "num_nodes_old": 20, "raise_muscle": 10.0,
         "raise_muscle_new": 10.0, "vi_source": "RF", "geometry": "points"}
    cart = np.array([[x, y, -3.0] for x in range(-20, 21, 5) for y in (-5.0, 5.0)])
    st = soft_tissue.build(rows, np.zeros((4, 3)), np.zeros((4, 3)), cart, p)
    for arr, row, end in ((st["tendon"], "INFPAT", 0), (st["tendon"], "TIBTUB", -1),
                          (st["vi"], "SUPPAT", 0), (st["vi"], "RF", -1)):
        expected = soft_tissue.row(rows[row], 20)
        assert np.allclose(arr[:, end], expected)
    # width of the tendon = length of the INFPAT row
    assert np.isclose(np.linalg.norm(st["tendon"][-1, 0] - st["tendon"][0, 0]), 20.0)


def test_epicondyles_are_on_bone_and_not_a_slanted_pair():
    rng = np.random.default_rng(1)
    # ellipsoid-like bone surface + two side prominences (the epicondyles)
    u = rng.uniform(0, 2 * np.pi, 6000)
    v = rng.uniform(-1, 1, 6000)
    bone = np.column_stack([38 * np.sqrt(1 - v ** 2) * np.cos(u),
                            28 * np.sqrt(1 - v ** 2) * np.sin(u), 35 * v])
    med, lat = np.array([-43.0, 0, 10]), np.array([43.0, 0, 12])
    trap = np.array([[46.0, 0, 34], [-46.0, 0, -33]])     # farther apart, but slanted
    bone = np.vstack([bone, med, lat, trap])
    cart = bone[bone[:, 2] < -25]                          # cartilage at the bottom
    m, l = landmarks.epicondyles(bone, "L", cart)
    assert np.allclose(m, med) and np.allclose(l, lat)


def test_plane_touches_both_condyles_and_is_level_front_to_back():
    rng = np.random.default_rng(2)
    pts = []
    for cx, low in ((-20.0, -20.0), (20.0, -17.0)):        # two condyles, different heights
        d = rng.normal(size=(4000, 3))
        d /= np.linalg.norm(d, axis=1)[:, None]
        pts.append(np.array([cx, 0, low + 15]) + 15 * d)
    cart = np.vstack(pts)
    y = np.array([0.0, -0.95, 0.3])                        # femur y sloping upwards
    x = np.array([-1.0, 0, 0])
    y = y - (y @ x) * x
    y /= np.linalg.norm(y)
    cs = {"x": x, "y": y, "z": np.cross(x, y), "origin": np.zeros(3)}
    pl = landmarks.place_plane(None, cart, cs, gap=0.0, method="condyles")
    n, o = pl["normal"], pl["origin"]
    d = (cart - o) @ n
    assert d.min() > -1e-6                                 # nothing below the plane
    for lo in pl["condyle_lows"]:
        assert abs((lo - o) @ n) < 1e-6                    # touches both condyles
    assert abs(n @ np.array([0, 1.0, 0])) < 1e-9           # level front-to-back
    assert abs(abs(pl["frontal_tilt_deg"]) - np.degrees(np.arctan2(3, 40))) < 0.6


def _block(nx, ny, nz):
    nid, xyz = {}, []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                nid[i, j, k] = len(xyz) + 1
                xyz.append((i, j, k))
    return nid, np.array(xyz, float)


def test_cartilage_articular_surface_classification():
    nid, xyz = _block(3, 3, 2)
    hexa = lambda i, j, k: [nid[i, j, k], nid[i + 1, j, k], nid[i + 1, j + 1, k], nid[i, j + 1, k],
                            nid[i, j, k + 1], nid[i + 1, j, k + 1], nid[i + 1, j + 1, k + 1],
                            nid[i, j + 1, k + 1]]
    bone = np.array([[100 + n] + hexa(i, j, 0) for n, (i, j) in
                     enumerate([(i, j) for i in range(3) for j in range(3)])])
    cart = np.array([[1 + n] + hexa(i, j, 1) for n, (i, j) in
                     enumerate([(i, j) for i in range(3) for j in range(3)])])
    part = mesh.from_blocks("femur", np.arange(1, len(xyz) + 1), xyz, [bone, cart])
    # 9 cartilage-bone interface faces; articular = 9 top + 12 side faces
    assert part.n_interface == 9
    assert sum(len(v) for v in part.cart_art.values()) == 21


def test_surface_repair_removes_non_manifold_faces():
    nid, xyz = _block(4, 4, 2)
    hexa = lambda i, j, k: [nid[i, j, k], nid[i + 1, j, k], nid[i + 1, j + 1, k], nid[i, j + 1, k],
                            nid[i, j, k + 1], nid[i + 1, j, k + 1], nid[i + 1, j + 1, k + 1],
                            nid[i, j + 1, k + 1]]
    bone = np.array([[100 + n] + hexa(i, j, 0) for n, (i, j) in
                     enumerate([(i, j) for i in range(4) for j in range(4)])])
    cart = np.array([[1] + hexa(0, 0, 1), [2] + hexa(1, 1, 1)])   # touch along one edge only
    part = mesh.from_blocks("femur", np.arange(1, len(xyz) + 1), xyz, [bone, cart])
    before = sum(len(v) for v in part.cart_art.values())
    part.repair_articular()
    assert sum(len(v) for v in part.cart_art.values()) < before
    assert part.surface_fixes["non-manifold edge"] > 0
