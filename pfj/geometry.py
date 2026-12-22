"""Geometry helpers: MATLAB-compatible PCA/rounding, convex-hull ray casting, mass properties."""
import numpy as np
from scipy.spatial import ConvexHull


def mround(x, decimals=0):
    """MATLAB round(): halves away from zero (Python's round() rounds halves to even)."""
    s = 10.0 ** decimals
    x = np.asarray(x, dtype=float) * s
    return np.sign(x) * np.floor(np.abs(x) + 0.5) / s


def mround_int(x):
    return int(mround(x))


def pca_matlab(X):
    """Principal axes as columns, like MATLAB pca(): sorted by variance, and each column's
    largest-magnitude entry made positive."""
    Xc = X - X.mean(0)
    _, _, vt = np.linalg.svd(Xc, full_matrices=True)
    coeff = vt.T.copy()
    for j in range(coeff.shape[1]):
        k = np.argmax(np.abs(coeff[:, j]))
        if coeff[k, j] < 0:
            coeff[:, j] *= -1
    return coeff


def unit(v):
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v)


class ConvexBody:
    """Convex hull of a point cloud (MATLAB alphaShape with Alpha = 1e21 is a convex hull)."""

    def __init__(self, pts):
        self.hull = ConvexHull(pts)
        self.eq = self.hull.equations          # n.x + b <= 0 inside

    def inside(self, p, tol=1e-12):
        return np.all(self.eq[:, :3] @ p + self.eq[:, 3] <= tol)

    def ray_entry(self, a, d):
        """Smallest t >= 0 with a + t d inside the hull, or None."""
        n = self.eq[:, :3]
        b = self.eq[:, 3]
        s = n @ a + b                           # >0 : outside that facet
        nd = n @ d
        t_lo, t_hi = 0.0, np.inf
        for si, ndi in zip(s, nd):
            if abs(ndi) < 1e-15:
                if si > 0:
                    return None
                continue
            t = -si / ndi
            if ndi < 0:
                t_lo = max(t_lo, t)
            else:
                t_hi = min(t_hi, t)
        return t_lo if t_lo <= t_hi else None


# mass properties
_G = 1.0 / np.sqrt(3.0)
_GP = np.array([[a, b, c] for a in (-_G, _G) for b in (-_G, _G) for c in (-_G, _G)])
_NAT = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
                 [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], dtype=float)


def _hex_moments(P):
    """P (n,8,3) -> volume, first moment (3,), second moment sum(x x^T dV) (3,3)."""
    V = 0.0
    m1 = np.zeros(3)
    m2 = np.zeros((3, 3))
    for q in _GP:
        N = (1 + _NAT[:, 0] * q[0]) * (1 + _NAT[:, 1] * q[1]) * (1 + _NAT[:, 2] * q[2]) / 8
        dN = np.stack([_NAT[:, 0] * (1 + _NAT[:, 1] * q[1]) * (1 + _NAT[:, 2] * q[2]),
                       _NAT[:, 1] * (1 + _NAT[:, 0] * q[0]) * (1 + _NAT[:, 2] * q[2]),
                       _NAT[:, 2] * (1 + _NAT[:, 0] * q[0]) * (1 + _NAT[:, 1] * q[1])], 1) / 8
        x = np.einsum("i,nij->nj", N, P)
        J = np.einsum("ki,nkj->nij", dN, P)
        dV = np.linalg.det(J)
        V += dV.sum()
        m1 += (dV[:, None] * x).sum(0)
        m2 += np.einsum("n,ni,nj->ij", dV, x, x)
    return V, m1, m2


def _tri_moments(p0, p1, p2):
    ar = 0.5 * np.linalg.norm(np.cross(p1 - p0, p2 - p0), axis=1)
    s = p0 + p1 + p2
    m1 = (ar[:, None] * s / 3).sum(0)
    S = (np.einsum("ni,nj->nij", s, s) + np.einsum("ni,nj->nij", p0, p0)
         + np.einsum("ni,nj->nij", p1, p1) + np.einsum("ni,nj->nij", p2, p2))
    m2 = np.einsum("n,nij->ij", ar / 12.0, S)
    return ar.sum(), m1, m2


def shell_moments(P):
    """P (n,3|4,3) shell facets -> area, first and second area moments."""
    A, m1, m2 = _tri_moments(P[:, 0], P[:, 1], P[:, 2])
    if P.shape[1] == 4:
        a, b, c = _tri_moments(P[:, 0], P[:, 2], P[:, 3])
        A, m1, m2 = A + a, m1 + b, m2 + c
    return A, m1, m2


def mass_properties(parts):
    """parts: [(density, (V, m1, m2))] -> mass, com, inertia about com.
    Abaqus sign convention (I12 = -int(x y dm)), same as Query > Mass properties."""
    M = sum(r * V for r, (V, _, _) in parts)
    c = sum(r * m1 for r, (_, m1, _) in parts) / M
    J = sum(r * m2 for r, (_, _, m2) in parts) - M * np.outer(c, c)
    I = np.trace(J) * np.eye(3) - J
    return M, c, I
