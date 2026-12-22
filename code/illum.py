"""Illumination number of a 3-polytope via vertex cones (floating point, exploration).

A direction d illuminates vertex v iff d . n < 0 for every outer facet normal n at v.
Illuminating all vertices illuminates the whole boundary, so I(P) is the minimum
number of directions hitting every vertex cone.  Cells of the great-circle
arrangement of the facet normals are enumerated around arrangement vertices.
"""
import itertools
import numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import milp, LinearConstraint, Bounds, linprog


def facets(V, tol=1e-9):
    """Return (vertex indices that are extreme, list of (normal, offset, set of vertex ids))."""
    V = np.asarray(V, float)
    h = ConvexHull(V)
    planes = []
    for eq in h.equations:
        n, b = eq[:3], eq[3]
        nn = np.linalg.norm(n)
        n, b = n / nn, b / nn
        if any(np.linalg.norm(n - m) < 1e-7 and abs(b - c) < 1e-7 for m, c in planes):
            continue
        planes.append((n, b))
    F = []
    for n, b in planes:
        on = frozenset(int(i) for i in np.where(np.abs(V @ n + b) < 1e-7)[0])
        F.append((n, -b, on))
    verts = sorted(set(int(i) for i in h.vertices))
    return verts, F


def vertex_cones(V):
    verts, F = facets(V)
    cones = {v: [n for n, _, on in F if v in on] for v in verts}
    return verts, F, cones


def arrangement_points(normals, eps=1e-5):
    N = [np.asarray(n, float) for n in normals]
    pts = []
    for i, j in itertools.combinations(range(len(N)), 2):
        x = np.cross(N[i], N[j])
        if np.linalg.norm(x) < 1e-9:
            continue
        x /= np.linalg.norm(x)
        for s in (1, -1):
            y = s * x
            # tangent basis
            a = np.cross(y, [1, 0, 0])
            if np.linalg.norm(a) < 0.5:
                a = np.cross(y, [0, 1, 0])
            a /= np.linalg.norm(a)
            b = np.cross(y, a)
            angs = []
            for k in N:
                if abs(k @ y) < 1e-9:
                    t = np.cross(k, y)
                    ang = np.arctan2(t @ b, t @ a)
                    angs += [ang % np.pi, ang % np.pi + np.pi]
            angs = sorted(set(round(t, 12) for t in angs))
            angs.append(angs[0] + 2 * np.pi)
            for t0, t1 in zip(angs, angs[1:]):
                t = (t0 + t1) / 2
                pts.append(y + eps * (np.cos(t) * a + np.sin(t) * b))
    return pts


def hit_sets(V):
    verts, F, cones = vertex_cones(V)
    normals = [n for n, _, _ in F]
    sets = set()
    for d in arrangement_points(normals):
        s = frozenset(v for v in verts if all(d @ n < -1e-12 for n in cones[v]))
        if s:
            sets.add(s)
    # keep maximal
    sets = sorted(sets, key=len, reverse=True)
    maxi = []
    for s in sets:
        if not any(s <= t for t in maxi):
            maxi.append(s)
    return verts, maxi, cones


def min_cover(verts, sets):
    idx = {v: i for i, v in enumerate(verts)}
    m = len(sets)
    A = np.zeros((len(verts), m))
    for j, s in enumerate(sets):
        for v in s:
            A[idx[v], j] = 1
    res = milp(c=np.ones(m), constraints=LinearConstraint(A, lb=1, ub=np.inf),
               integrality=np.ones(m), bounds=Bounds(0, 1))
    chosen = [sets[j] for j in range(m) if res.x[j] > 0.5]
    return int(round(res.fun)), chosen


def illumination_number(V):
    verts, sets, cones = hit_sets(V)
    k, chosen = min_cover(verts, sets)
    return k, chosen, verts, cones


def antipodal(cu, cv):
    """True iff the vertex cones are disjoint (vertices antipodal)."""
    A = np.array(cu + cv)
    res = linprog(np.zeros(3), A_ub=A, b_ub=-np.ones(len(A)), bounds=[(None, None)] * 3)
    return res.status != 0


def vertex_alpha(verts, cones):
    """Largest set of pairwise antipodal vertices (max clique in antipodality graph)."""
    n = len(verts)
    adj = {u: set() for u in verts}
    for u, v in itertools.combinations(verts, 2):
        if antipodal(cones[u], cones[v]):
            adj[u].add(v)
            adj[v].add(u)
    best = []

    def bk(R, P, X):
        nonlocal best
        if not P and not X:
            if len(R) > len(best):
                best = R
            return
        for v in list(P):
            bk(R + [v], P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}
    bk([], set(verts), set())
    return len(best), best, adj


if __name__ == "__main__":
    cube = list(itertools.product([0, 1], repeat=3))
    print("cube", illumination_number(cube)[0])
    print("cube minus vertex", illumination_number(cube[:-1])[0])
    oct_ = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    print("octahedron", illumination_number(oct_)[0])
    trunc = [p for p in cube if p != (1, 1, 1)] + [(1, 1, 0.9), (1, 0.9, 1), (0.9, 1, 1)]
    k, ch, verts, cones = illumination_number(trunc)
    print("cube corner cut", k, vertex_alpha(verts, cones)[0])
    pyr = cube + [(0.5, 0.5, 1.05)]
    k, ch, verts, cones = illumination_number(pyr)
    print("cube + flat pyramid", k, vertex_alpha(verts, cones)[0])


def faces(V):
    """All faces (vertices, edges, facets) with their normal-cone generators."""
    verts, F = facets(V)
    out = []
    for v in verts:
        out.append((frozenset([v]), [n for n, _, on in F if v in on]))
    seen = set()
    for (n1, _, s1), (n2, _, s2) in itertools.combinations(F, 2):
        c = s1 & s2
        if len(c) >= 2 and c not in seen:
            seen.add(c)
            out.append((c, [n for n, _, on in F if c <= on]))
    for n, _, on in F:
        out.append((on, [n]))
    return out


def face_antipodal(g1, g2):
    """N(F) and -N(G) share a nonzero vector: find l,m>=0 with sum l*g1 = -sum m*g2, sum l = 1."""
    k1, k2 = len(g1), len(g2)
    A = np.zeros((4, k1 + k2))
    A[:3, :k1] = np.array(g1).T
    A[:3, k1:] = np.array(g2).T
    A[3, :k1] = 1
    b = np.array([0, 0, 0, 1.0])
    res = linprog(np.zeros(k1 + k2), A_eq=A, b_eq=b, bounds=[(0, None)] * (k1 + k2))
    return res.status == 0


def antipodal_number(V):
    """a(P) for a polytope: max set of faces pairwise antipodal (one point per face)."""
    fs = faces(V)
    m = len(fs)
    adj = [set() for _ in range(m)]
    for i, j in itertools.combinations(range(m), 2):
        if fs[i][0] <= fs[j][0] or fs[j][0] <= fs[i][0]:
            # a face and a face containing it: points can still be antipodal only if
            # the normal cones are opposite; test anyway
            pass
        if face_antipodal(fs[i][1], fs[j][1]):
            adj[i].add(j)
            adj[j].add(i)
    best = []

    def bk(R, P, X):
        nonlocal best
        if not P and not X:
            if len(R) > len(best):
                best = R
            return
        if len(R) + len(P) <= len(best):
            return
        for v in list(P):
            bk(R + [v], P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}
    bk([], set(range(m)), set())
    return len(best), [fs[i][0] for i in best]
