"""Exact certificate for the truncated cube T (all 8 corners cut), rational arithmetic only.

T = conv of the 24 points with two coordinates in {-1, 1} and one coordinate in {-4/5, 4/5}.
Claims checked:
  (1) facet list is correct (every vertex satisfies every facet inequality; each facet
      plane holds >= 3 vertices; every listed point is a vertex: it is the unique solution
      of its three facet equations);
  (2) a(T) = 4  (max set of pairwise antipodal faces, exact);
  (3) I(T) = 4  (four integer directions illuminate all vertices; >= 4 holds for any body);
  (4) for every direction w with w.n != 0 for all facet normals n, the shadow boundary has
      p_D-length >= 27/5 > 5, where D = T - T  (so the "2 + 5 short arcs" scheme fails).
Run: python3 -I cert_truncated_cube.py
"""
from fractions import Fraction as Fr
import itertools

c = Fr(4, 5)
V = []
for i in range(3):
    for s in itertools.product([-1, 1], repeat=3):
        p = [Fr(s[0]), Fr(s[1]), Fr(s[2])]
        p[i] = p[i] * c
        V.append(tuple(p))
V = sorted(set(V))
assert len(V) == 24

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

# facets: (normal, offset) with normal . x <= offset
F = []
for i in range(3):
    for s in (1, -1):
        n = [0, 0, 0]; n[i] = s
        F.append((tuple(n), Fr(1)))
for s in itertools.product([-1, 1], repeat=3):
    F.append((s, Fr(14, 5)))
# (1) validity
for n, b in F:
    assert all(dot(n, v) <= b for v in V)
    assert sum(1 for v in V if dot(n, v) == b) >= 3
inc = {v: [n for n, b in F if dot(n, v) == b] for v in V}
assert all(len(inc[v]) == 3 for v in V)

def det3(a, b, cc):
    return (a[0] * (b[1] * cc[2] - b[2] * cc[1]) - a[1] * (b[0] * cc[2] - b[2] * cc[0])
            + a[2] * (b[0] * cc[1] - b[1] * cc[0]))
for v in V:
    assert det3(*inc[v]) != 0  # unique solution => v is a vertex
print("(1) 24 vertices, 14 facets, every vertex simple: OK")

# faces: vertices, edges (pairs of facets sharing exactly 2 vertices), facets
faces = [(frozenset([v]), inc[v]) for v in V]
for (n1, b1), (n2, b2) in itertools.combinations(F, 2):
    common = frozenset(v for v in V if dot(n1, v) == b1 and dot(n2, v) == b2)
    if len(common) == 2:
        faces.append((common, [n1, n2]))
for n, b in F:
    faces.append((frozenset(v for v in V if dot(n, v) == b), [n]))
print("faces:", len(faces))

def solve(A, rhs):
    """Gaussian elimination over Q; A list of rows; returns solution or None."""
    m = [list(r) + [x] for r, x in zip(A, rhs)]
    nr, nc = len(m), len(A[0])
    piv = []
    r = 0
    for col in range(nc):
        p = next((i for i in range(r, nr) if m[i][col] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        inv = 1 / m[r][col]
        m[r] = [x * inv for x in m[r]]
        for i in range(nr):
            if i != r and m[i][col] != 0:
                f = m[i][col]
                m[i] = [x - f * y for x, y in zip(m[i], m[r])]
        piv.append(col)
        r += 1
    for i in range(r, nr):
        if m[i][-1] != 0:
            return None
    x = [Fr(0)] * nc
    for i, col in enumerate(piv):
        x[col] = m[i][-1]
    return x

def zero_in_conv(points):
    """0 in conv(points)?  Caratheodory: some affinely independent subset of size <= 4
    has 0 in its convex hull; test every subset with barycentric solve."""
    pts = list(points)
    for k in range(1, 5):
        for sub in itertools.combinations(pts, k):
            A = [[p[j] for p in sub] for j in range(3)] + [[Fr(1)] * k]
            x = solve(A, [Fr(0)] * 3 + [Fr(1)])
            if x is not None and all(t >= 0 for t in x):
                return True
    return False

m = len(faces)
adj = [set() for _ in range(m)]
for i, j in itertools.combinations(range(m), 2):
    if zero_in_conv(faces[i][1] + faces[j][1]):
        adj[i].add(j); adj[j].add(i)
best = []
def bk(R, P, X):
    global best
    if not P and not X:
        if len(R) > len(best):
            best = R
        return
    for u in list(P):
        bk(R + [u], P & adj[u], X & adj[u]); P = P - {u}; X = X | {u}
bk([], set(range(m)), set())
assert len(best) == 4
print("(2) a(T) = 4, e.g. faces", [sorted(faces[i][0]) for i in best])

dirs = [(-1, -1, -1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)]
for v in V:
    assert any(all(dot(d, n) < 0 for n in inc[v]) for d in dirs), v
print("(3) four directions illuminate every vertex, I(T) = 4: OK")

# (4) p_D lower bounds: D = T - T = 2T (T is o-symmetric), p_D = p_T / 2,
# p_T(x) = max over facets of n.x / b  (exact, T contains 0 in its interior).
def pT(x):
    return max(dot(n, x) / b for n, b in F)
edges = [(sorted(f)[0], sorted(f)[1], g) for f, g in faces if len(f) == 2]
assert len(edges) == 36
elen = [(pT(tuple(a - b for a, b in zip(p, q))) / 2, g) for p, q, g in edges]
normals = sorted(set(n for n, b in F))
planes = [n for n in normals if n > tuple(-x for x in n)]  # one normal per opposite pair
assert len(planes) == 7
# sign of w . n for the negative normal is minus the sign for the positive one
worst = None
for sgn in itertools.product([-1, 1], repeat=7):
    s = {}
    for n, t in zip(planes, sgn):
        s[n] = t; s[tuple(-x for x in n)] = -t
    L = sum(l for l, (n1, n2) in elen if s[n1] != s[n2])
    if worst is None or L < worst[0]:
        worst = (L, sgn)
print("(4) minimum over all 128 sign patterns (feasible or not) of shadow p_D-length:", worst[0])
assert worst[0] >= Fr(27, 5)
print("ALL CHECKS PASSED")
