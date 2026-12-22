# Seven smaller homothets for non-parallelepipeds in R^3: notes

Prepared with the help of an AI Assistant. Status labels: **[proof]** complete argument
given here, **[cond]** proof that uses a cited preprint, **[exact]** exact computation,
**[num]** floating-point exploration only.

## 0. The question and what is already known

For a convex body K in R^3 let c(K) be the least number of smaller positive homothets
of K that cover K. By Boltyanski's theorem c(K) equals the illumination number I(K),
the least number of directions that illuminate the boundary of K.

*Question.* Is c(K) <= 7 for every convex body K in R^3 that is not a parallelepiped?

This is the equality case of the Hadwiger / Gohberg-Markus / Boltyanski conjecture in
dimension 3. Status as of 22 Dec 2026 (sources read by us):

| result | reference |
|---|---|
| c(K) <= 8 for every K (computer-formalized) | Aiger, Har-Peled, Zuzic, arXiv:2611.32334 |
| c(K) <= 7 for non-parallelepipeds close to the cube in Banach-Mazur distance | Livshyts, Tikhomirov, DCG 63 (2020) |
| c(K) = 8 iff parallelepiped, for K = conv(A u B), A, B flat | Wu, Zhang, He, CDM 17 (2022) |
| a(K) >= 5 implies K is a parallelepiped or c(K) <= 7 | S. Wu, arXiv:2612.08811 |
| c(K) = 8 iff parallelepiped, for K = conv(A u B), A, B in parallel planes | S. Wu, Y. Zhou, CDM 14 (2019) |
| non-parallelepiped polytopes with at most 10 vertices: c <= 7 (Lean 4) | A. R. Pullagurla, preprint 3 Dec 2026 (decomposition.ai, Zenodo) |
| o-symmetric polytopes with at most 12 vertices: c <= 6 | A. R. Pullagurla, preprint 27 Nov 2026 |
| the shadow-length method cannot give 7 (10-vertex example; cylinder) | A. R. Pullagurla, Zenodo 10.5281/zenodo.24829821 (6 Dec 2026) |

**Prior-art check (23 Dec 2026).** Several of our results overlap with the preprints above,
found after the work was done:
- Corollary 1.6(a) (at most 8 vertices) is contained in Pullagurla's 10-vertex theorem;
  our proof is different (antipodality graph + Danzer-Grunbaum) and short. Corollary
  1.6(b) adds only the 11-vertex case, and only conditionally on Wu.
- Section 3 is not the first example against the shadow-length method; Pullagurla gave a
  10-vertex example and the cylinder earlier. Our example additionally has a(T) = 4 with an
  exact certificate.
- Theorem 2.1 (bodies of revolution): the special cases conv(two parallel discs)
  (cylinders, frustums) are covered by Wu-Zhou (2019); we did not find the general
  statement. Two items could not be read because of fetch limits: the GitHub repository
  LeeMarshall1113/hadwiger-equality-r3 and Zenodo record 25128978 (Schejter's three-disc
  convex hull, illumination number six).

Here a(K) is the largest number of pairwise antipodal points of K (x, y are antipodal if
they lie on distinct parallel supporting planes). Since c(K) >= a(K) always, the
question is now open exactly for bodies with **a(K) <= 4**.

Remark. The paper arXiv:2611.32334 itself does not state the question; its method
(two directions +-w and six short arcs on a shadow boundary) stops at 2 + 6 = 8.

## 1. Polytopes: vertex cones

Let P be a 3-polytope with vertex set V, |V| = n. For a vertex v let
C_v = { d : <d, u> < 0 for every outer facet normal u at v } (the interior of the
tangent cone of P at v).

**Lemma 1.1 [proof].** I(P) is the least k such that some k directions meet every C_v.

*Proof.* d illuminates x in the boundary iff <d,u> < 0 for the outer normals of all
facets through x. If x lies in the relative interior of a face F and v is a vertex of
F, every facet through x passes through v, so a direction illuminating v illuminates x.
Vertices themselves must be illuminated. QED

**Lemma 1.2 [proof].** For distinct vertices u, v: C_u and C_v are disjoint iff u and v
are antipodal.

*Proof.* If they are disjoint, the two nonempty open convex cones are separated by a
nonzero linear f with f >= 0 on C_u and f <= 0 on C_v, hence on their closures, which
contain P - u and P - v. So f attains its minimum over P at u and its maximum at v; f is
not constant on the full-dimensional P, so the supporting planes {f = f(u)} and
{f = f(v)} are distinct and parallel. Conversely if f(u) = min f < max f = f(v), then
f > 0 on C_u (f >= 0 on the tangent cone and f is not identically 0 there) and f < 0 on
C_v. QED

Let G be the graph on V with uv an edge iff u, v are *not* antipodal, and let alpha(P)
be the largest number of pairwise antipodal vertices (an independent set of G). Clearly
alpha(P) <= a(P).

**Theorem 1.3 [proof].** I(P) <= floor((n + alpha(P)) / 2).

*Proof.* Take a maximal matching M of G. Unmatched vertices are pairwise antipodal, so
n - 2|M| <= alpha(P). Give each matched pair one direction from C_u ∩ C_v (nonempty by
Lemma 1.2) and each unmatched vertex its own direction: n - |M| directions in all. QED

**Lemma 1.4 [proof] (Danzer-Grunbaum equality case, d = 3).** If X is a set of 8 points
in R^3 that are pairwise antipodal with respect to Q = conv X, then X is the vertex set of
a parallelepiped.

*Proof.* (i) Tiling. For antipodal x, y take f with f(x) = max_Q f > min_Q f = f(y). Then
Q + x lies in {f >= max f + min f} and Q + y in {f <= max f + min f}, so the eight
translates Q + x (x in X) have pairwise disjoint interiors, and all lie in Q + Q = 2Q.
Since 8 vol Q = vol 2Q, their union is a closed subset of 2Q of full measure, hence 2Q.

(ii) Facets. Let F be a facet of Q with outer normal u. Tiles Q + x with
<u,x> < max_Q <u,.> stay strictly below the plane of the facet 2F of 2Q, so 2F is the
union of the sets F + x with x in Y := X ∩ F. Two of these cannot share a relative
interior point (points just below it would be interior to two tiles), so comparing areas
|Y| = 4 and the four sets F + y tile 2F.

(iii) Planar step. Inside the plane of F the same separation argument applies: for
y, y' in Y the tiles F + y, F + y' are separated by a line, g(F + y) <= t <= g(F + y'),
which forces g(y) = min_F g < max_F g = g(y'). So the points of Y are pairwise
antipodal in F. Every vertex p of F lies in Y (the extreme point 2p of 2F = F + F can
only be written as p + p). A point y in Y that is not a vertex of F would lie on an edge
ab of F or in its interior; in the first case g(y) = max_F g forces g to be constant on
ab, so y is not antipodal to a; the second case is impossible. Hence Y is the vertex
set of F, F is a quadrilateral abcd, and all six pairs of its vertices are antipodal in
the plane. For adjacent vertices a, b with exterior angles alpha_a, alpha_b this means
alpha_a + alpha_b >= pi (the normal arcs [theta - alpha_a, theta] at a and
[theta, theta + alpha_b] at b must contain opposite vectors). The four exterior angles
sum to 2 pi, so every two adjacent ones sum to pi: F is a parallelogram.

(iv) Combinatorics. Each x in X lies on a supporting plane of Q, hence in a facet, hence
by (iii) is a vertex; conversely every vertex of Q is in X. So Q has 8 vertices and all
facets are quadrilaterals. Euler's formula with 2E = 4F gives F = 6, E = 12, and as every
vertex has degree >= 3 and 2E = 24, all degrees are 3.

(v) Geometry. Let p be a vertex with neighbours p + e1, p + e2, p + e3 (e1, e2, e3
linearly independent since Q is 3-dimensional and p has exactly three facets). The three
parallelogram facets at p contain p + ei + ej. These seven vertices use up the degrees of
p and of the p + ei, so each p + ei + ej has exactly one further neighbour. The eighth
vertex q needs three neighbours and only these three free slots remain, so all three
are adjacent to q. The facet through p + e1, p + e1 + e2, q is a parallelogram whose
fourth vertex is the remaining neighbour p + e1 + e3 of p + e1, so
q = (p + e1 + e2) + (p + e1 + e3) - (p + e1) = p + e1 + e2 + e3. QED

**Lemma 1.5 [proof].** If a polytope P has 8 vertices that are pairwise antipodal with
respect to P, then P is the parallelepiped spanned by them.

*Proof.* Antipodality with respect to P implies antipodality with respect to Q = conv of
the 8 vertices (a supporting plane of P through a point of Q supports Q). By Lemma 1.4 Q
is a parallelepiped; map it affinely to [0,1]^3. For x = (1,1,1), y = (1,1,0) a
functional f that is maximal at one and minimal at the other over P also is so over Q, so
f lies in N_Q(x) ∩ -N_Q(y) = ray(e3) or in the opposite set ray(-e3). Either way
0 <= z <= 1 on P. The same holds for x and y coordinates, so P is contained in Q. QED

**Corollary 1.6.**
(a) [proof] A 3-polytope with at most 8 vertices that is not a parallelepiped has
c(P) <= 7.
(b) [cond: Wu, arXiv:2612.08811] A 3-polytope with at most 11 vertices that is not a
parallelepiped has c(P) <= 7.

*Proof.* (a) If alpha(P) <= 7 then I(P) <= floor((8+7)/2) = 7 (for n < 8 use
I(P) <= n). If alpha(P) = 8 = n, Lemma 1.5 makes P a parallelepiped.
(b) If a(P) >= 5, Wu's theorem applies. Otherwise alpha(P) <= a(P) <= 4 and
Theorem 1.3 gives I(P) <= floor((11 + 4)/2) = 7. QED

The class in (b) contains all polytopes with at most 11 vertices: the octahedron, all
prisms over triangles and quadrilaterals, pentagonal pyramids and bipyramids, the cube
with one to three corners cut off, the cuboctahedron minus one vertex, and so on.

## 2. Bodies of revolution

**Theorem 2.1 [proof].** Let K be a convex body in R^3 invariant under all rotations about
the z-axis. Then c(K) <= 6. More precisely c(K) <= 5 if the top or the bottom of K is a
single point and c(K) <= 4 if exactly one of them is a point. The cylinder over a disc
shows that 6 is attained.

We did not find this statement in the literature; it is elementary.

*Setup.* Write K = {(r cos phi, r sin phi, z) : z0 <= z <= z1, 0 <= r <= rho(z)} with rho
concave and positive on (z0, z1). Let R0 = rho(z0), R1 = rho(z1). A direction d
illuminates x in the boundary iff <d, u> < 0 for every nonzero u in the normal cone N(x).

*Normal cones.* Let x = (r cos phi, r sin phi, z) with r > 0 and t = (-sin phi, cos phi, 0).
The rotated copies of x lie in K, so differentiating <u, R_psi x - x> <= 0 at psi = 0
gives <u, t> = 0 for u in N(x). Testing with the point (-r cos phi, -r sin phi, z) of K
shows that the horizontal part of u points outward. Hence the unit vectors of N(x) are
u(beta) = (cos beta cos phi, cos beta sin phi, sin beta) for beta in an interval
[beta1(x), beta2(x)] contained in [-pi/2, pi/2], and beta = pi/2 (resp. -pi/2) occurs only
if x lies in the top plane z = z1 (resp. bottom plane z = z0). The only boundary points
on the axis are p1 = (0,0,z1) and p0 = (0,0,z0). If R1 = 0, every nonzero u in N(p1) has
u_z > 0: testing with (0,0,z), z < z1, gives u_z >= 0, and if u_z = 0 a point of a slice
just below p1 in the direction of u gives <u, y - p1> > 0. If R1 > 0, N(p1) is the ray of
e3. The same holds at p0 with signs reversed.

*Directions.* For theta in {0, 2pi/3, 4pi/3} and s real let d_theta(s) = (cos theta,
sin theta, s). For every phi some theta has cos(phi - theta) <= -1/2, and then for
u(beta) in N(x) (cos beta >= 0):
<d_theta(s), u(beta)> <= -(1/2) cos beta + s sin beta.     (*)
(a) s = 0 handles every non-axis x with -pi/2 < beta1 <= beta2 < pi/2.
(b) s = -t (t > 0) handles every non-axis x with beta1 > -arctan(1/(2t)) (for beta >= 0 the
    right side of (*) is negative, for beta < 0 use |tan beta| < 1/(2t)).
(c) s = +t handles every non-axis x with beta2 < arctan(1/(2t)).

*Compactness.* The graph {(x, u) : u in N(x)} is closed. Hence:
(i) if R0 = 0 there is eps > 0 with beta1(x) >= -pi/2 + eps for every non-axis x with
    beta2(x) >= 0 (otherwise a limit point x would have -e3 in N(x), so x = p0, and also a
    unit normal with u_z >= 0, contradicting u_z < 0 on N(p0));
(ii) there is eps > 0 such that every non-axis x has beta1 >= -pi/2 + eps or
    beta2 <= pi/2 - eps (a limit point would have both e3 and -e3 as normals).

*Case R0 = R1 = 0.* Use d_theta(0) (three directions), e3 and -e3. Non-axis points have
beta in (-pi/2, pi/2) and are handled by (a); -e3 illuminates p1 and e3 illuminates p0.
Five directions.

*Case R1 > 0 = R0.* Use d_theta(-t) with arctan(1/(2t)) > pi/2 - eps (eps from (i)) and
e3. A non-axis point with beta2 < 0 is illuminated by e3 (<e3, u(beta)> = sin beta < 0);
one with beta2 >= 0 has beta1 >= -pi/2 + eps and is handled by (b). The top disc
(normal e3) is illuminated by d_theta(-t), and p0 by e3. Four directions. The case
R0 > 0 = R1 is symmetric.

*Case R0, R1 > 0.* Use d_theta(-t) and d_theta(t) with arctan(1/(2t)) > pi/2 - eps (eps
from (ii)): by (ii) every non-axis point falls under (b) or (c), the top disc is
illuminated by d_theta(-t) and the bottom disc by d_theta(t). Six directions.

*Sharpness.* For the cylinder D x [0,1] a direction illuminating a point of the top rim
must point downwards and have inward horizontal part, so it illuminates at most an open
half of the top rim; the top rim needs three downward directions and the bottom rim three
upward ones. QED

Products. For a planar convex body L that is not a parallelogram, c(L x I) <= 2 c(L) = 6
by Levi's theorem and the product inequality c(A x B) <= c(A) c(B). So all prisms and
cylinders other than parallelepipeds are covered too (known).

## 3. The short-arc method cannot give 7 when a(K) <= 4

The method of arXiv:2611.32334 uses two directions +-w and covers the shadow boundary
gamma_w by arcs of p_D-length < 1 (D = K - K), each of which is illuminated by one
direction. To reach 7 one would need a segment-free direction w with
L_D(gamma_w) < 5. Since c(K) >= a(K), a natural hope was that a(K) <= 4 forces such a w.

**Proposition 3.1 [exact].** Let T be the cube [-1,1]^3 with all eight corners cut off by
the planes +-x +-y +-z = 14/5 (24 vertices: two coordinates +-1 and one coordinate +-4/5).
Then a(T) = 4, I(T) = c(T) = 4, and for every direction w that is not parallel to a facet,
the shadow boundary of T has p_D-length at least 27/5 > 5.

*Certificate.* `code/cert_truncated_cube.py` (rational arithmetic only) checks the facet
description, computes a(T) = 4 from the normal cones of all 74 faces (two points are
antipodal iff 0 lies in the convex hull of the generators of the two normal cones), gives
four integer directions illuminating all vertices, and evaluates the shadow length for all
2^7 sign patterns of w against the seven facet-normal pairs. T is o-symmetric, so
p_D = p_T / 2; the 12 long edges have p_D-length 4/5 and the 24 short ones 1/10, and the
minimum 27/5 = 6(4/5) + 6(1/10) is attained by shadows with six long and six short edges.

So for bodies with a(K) <= 4 the remaining case needs arcs that are longer than 1 but
still fit in a smaller translate (Helly: no "tight" set of at most four points), not a
pure length count. Near the cube this is consistent with Livshyts-Tikhomirov, whose
argument is local.

## 4. Examples in the open range a(K) <= 4

**Proposition 4.1 [proof].** The cylinder Z = B^2 x [0,1] has a(Z) = 4 and c(Z) = 6.

*Proof.* c(Z) = 6 by Theorem 2.1 and its sharpness part. For a(Z): a linear functional
(g, c) attains its maximum over Z at (x, z) iff g(x) = max g on the disc and c z = max c z,
and similarly for the minimum. Let X be pairwise antipodal and split it into top points T
(z = 1), bottom points B (z = 0) and side points M. Two points of T ∪ M can only be
separated by a functional with c = 0, so their projections are distinct and antipodal in
the disc; the disc has a = 2, so |T ∪ M| <= 2. Likewise |B ∪ M| <= 2. Hence |X| <= 4,
and two opposite points of each rim give 4. QED

So the remaining range a(K) <= 4 contains bodies that need six directions, and any
argument for it must be sharp enough to reach at least 6 there. Polytope examples found
so far in this range need at most 5 (Section 5); prisms over polygons have a = 6 and are
outside the range.

## 5. Computational exploration [num]

`code/illum.py` computes I(P) of a polytope exactly up to floating point: it enumerates
the cells of the great-circle arrangement of the facet normals around every arrangement
vertex, records which vertex cones contain each cell, and solves the set cover by integer
programming. `antipodal_number` computes a(P) from the normal cones of all faces.

Random polytopes (`code/explore.py`, seeds 1-4, 120 trials each, 9-24 random points):

| (a, I) | count |
|---|---|
| (2, 4) | 4 |
| (3, 4) | 259 |
| (4, 4) | 215 |
| (5, 5) | 2 |

Checks: cube 8, cube minus a vertex 7, octahedron 6, cube with one corner cut 7, cube
with all corners cut 4 (Proposition 3.1). A hill-climbing search that maximizes I(P) under
a(P) <= 4 (9-14 vertices, 2000 steps each, random and near-cube starts) never left I = 4.
None of this is evidence of a proof; it only shows that the range a(K) <= 4 is not where
large illumination numbers are easy to find.

## 6. Where it stands

Proved here (with the cited preprint where marked):
- every 3-polytope with at most 8 vertices (in particular at most 6 facets) other than a
  parallelepiped has c <= 7 [proof];
- every 3-polytope with at most 11 vertices (in particular at most 7 facets) other than a
  parallelepiped has c <= 7 [cond: Wu];
- every convex body of revolution has c <= 6 [proof];
- the short-arc length method of arXiv:2611.32334 cannot give 7 in the range a(K) <= 4
  [exact certificate].

Still open: c(K) <= 7 for all convex bodies with a(K) <= 4 (with Wu this is equivalent to
the full question). Facet counts: a simple 3-polytope with F facets has 2F - 4 vertices,
so F <= 6 gives at most 8 vertices and F = 7 at most 10.

Why the polytope bound stops at 11 vertices. For n = 12 and a(P) <= 4 the matching bound
fails only if the non-antipodality graph has matching number 4; by the Tutte-Berge
formula this forces the graph to be a disjoint union of four cliques of odd sizes (each
component odd, and alpha = 4 forces each component to be a clique). In the case
3 + 3 + 3 + 3 one needs a single triangle of pairwise intersecting vertex cones with a
common point, and pairwise intersection does not imply this in general (about 15% of
such triangles in random polytopes have no common point). This is the first genuinely
geometric step beyond Theorem 1.3.

## 7. Second round: where the vertex-count method breaks, and the routes tried

### 7.1 The exact obstruction at 12 vertices [proof]

Let P have n = 12 vertices and a(P) <= 4, and let G be the non-antipodality graph of
Section 1. Theorem 1.3 fails to give 7 only if the deficiency n - 2 nu(G) equals 4. By the
Tutte-Berge formula, 4 = max_U (odd(G - U) - |U|). If the maximum were attained with
|U| = k >= 1, the k + 4 odd components of G - U would give k + 4 pairwise antipodal
vertices, contradicting a(P) <= 4. So U = {} and G has at least 4 odd components; as one
vertex from each component gives an antipodal set, G has exactly 4 components, all odd,
and alpha(G) = 4 forces each to be a clique. Hence

> V = Q1 ⊔ Q2 ⊔ Q3 ⊔ Q4 with odd sizes (3,3,3,3), (1,3,3,5), (1,1,5,5), (1,1,3,7) or
> (1,1,1,9); vertices in different classes are antipodal, vertices in the same class are
> not.

Since cones of different classes are disjoint, I(P) = tau(Q1) + ... + tau(Q4) exactly,
where tau(Q) is the least number of directions meeting every C_v, v in Q. So the
12-vertex case is equivalent to: in this structure, tau(Q1) + ... + tau(Q4) <= 7.

In terms of the normal fan: the tiles N_v (normal cones of vertices) tile S^2, the union
U_i of the tiles of class i satisfies U_i ∩ (-U_i) = ∅, and every tile of class i meets
the antipode of every tile of every other class. tau(Q_i) = 1 iff U_i lies in an open
hemisphere. By the Lusternik-Schnirelmann theorem S^2 cannot be covered by three closed
antipode-free sets, so four classes is the least possible: the obstruction is exactly
the tight Lusternik-Schnirelmann situation.

### 7.2 The type (1,1,1,9) occurs, but harmlessly [proof]

Let x, y, z be the vertices of a triangle in the plane z = 0 and F a regular 9-gon in the
plane z = 1 whose vertical projection lies in the interior of the triangle; P = conv.
Then x, y, z are pairwise antipodal (horizontal functionals), every vertex of F is
antipodal to x, y, z (the height), and two vertices p, q of F are not antipodal. Indeed,
write f = g + c z with g horizontal. Every vertex of F projects into the interior of the
triangle, so min(g(x), g(y), g(z)) < g(v) < max(g(x), g(y), g(z)) for every vertex v of F
unless g = 0.
If c >= 0, f(q) = g(q) + c is not the minimum of f over P (some base vertex is lower or,
when g = 0, the whole base is lower); if c <= 0, f(p) is not the maximum. A numerical
check also gives a(P) = 4 for this P.
So G is K1 ⊔ K1 ⊔ K1 ⊔ K9. The straight-down direction illuminates all of F (all side
facets at F have upward-pointing normals), so I(P) = 3 + 1 = 4.

### 7.3 Realizability search for the other types [num]

A penalty search (`code/realize_classes.py`, not needed for the proofs)
that asks for exactly the class structure (cross pairs with disjoint cones, inner pairs
with overlapping cones, 12 vertices in convex position, started near a truncated
tetrahedron) did not reach zero penalty for any of the five types in 2000 steps; the
type (1,1,1,9) came closest, consistent with 7.2. The truncated tetrahedron itself has a
connected non-antipodality graph with a perfect matching.

### 7.4 A natural lemma is false [num]

To finish 7.1 it would suffice in most types to know tau(Q) <= 2 for every set Q of
pairwise non-antipodal vertices (with one class of tau 1 in type (3,3,3,3)). This is
false in general: random polytopes with 29-39 vertices contain cliques of 8 and 12
pairwise non-antipodal vertices with tau = 3. One example is stored in
`certificates/tau3_clique_example.json` (29 points rounded to 6 decimals, the clique,
and tau = 3, recomputed after rounding; floating-point only).
So the 12-vertex case needs a lemma that uses the cross-antipodality in 7.1, not just
the clique property.

### 7.5 Routes for general bodies with a(K) <= 4 and why they stop

1. *Short arcs on one shadow boundary* (arXiv:2611.32334 with 5 instead of 6 arcs):
   impossible in general, Proposition 3.1.
2. *Matching on the antipodality graph* (polytopes): gives
   I(P) <= floor((n + 4)/2), so it can never pass 14 vertices even with a perfect
   matching; beyond that, groups of three or more vertices with a common direction are
   needed, and pairwise intersection of cones does not give a common point (Section 6).
3. *Class decomposition*: a(K) <= 4 suggests splitting the Gauss image into four
   antipode-free regions (the Lusternik-Schnirelmann minimum) and illuminating each
   region with two directions. This gives 4 x 2 = 8, not 7, and 7.4 shows that even two
   per region is not automatic. Getting 7 needs one region inside an open hemisphere,
   i.e. a genuinely new geometric input.
4. *Random rotation of a fixed direction set* (the method of Arman-Kaire-Prymak for cap
   bodies, arXiv:2507.08712): it controls points whose normal cones are small; for
   a(K) <= 4 we found no way to bound the number or the arrangement of points with large
   normal cones (thin long tiles can be numerous).

Conclusion of the second round: the n = 12 polytope case is reduced to the precise
statement in 7.1, the type (1,1,1,9) is settled there by an explicit example only
(not in general), and no route to the general case a(K) <= 4 was found.

## 8. Third round: the 12-vertex case

### 8.1 One triple suffices [proof]

In the structure of 7.1 every class Q has pairwise intersecting vertex cones, so pairing
gives tau(Q) <= (|Q| + 1)/2, and the five types give exactly
tau-sum <= 3 + 5, 2 + 2 + 4, 2 + 3 + 3, 1 + 2 + 2 + 3, 2 + 2 + 2 + 2 = 8.
If some class Q with |Q| >= 3 contains three vertices whose cones have a common point,
that triple takes one direction and the remaining |Q| - 3 (an even number) are paired,
so tau(Q) <= (|Q| - 1)/2 and the sum drops to 7 in every type. Hence:

> **Proposition 8.1.** A 3-polytope with 12 vertices that is not a parallelepiped has
> c(P) <= 7 (using Wu's theorem for a(P) >= 5) unless it has the structure of 7.1 and
> **every** triple of vertices inside each class is *tight* (no common illuminating
> direction).

A triple a, b, c of pairwise non-antipodal vertices is tight iff there are outer normals
p_a, p_b, p_c in N(a), N(b), N(c) that lie on one great circle and positively span its
plane (Gordan's alternative for the cone system, one point per convex cone).

### 8.2 The planar analogue holds [proof]

*Lemma 8.2.* In a convex polygon, among any five pairwise non-antipodal vertices some
three have a common illuminating direction. More generally, the vertices of any pairwise
non-antipodal set split into two groups, each with a common direction.

*Proof.* The union U of their normal arcs is closed and U ∩ (-U) = ∅. Two disjoint
nonempty closed sets cannot cover the connected circle, so some p has p, -p not in U.
The two open semicircles bounded by p and -p contain every arc (an arc avoiding p and -p
lies in one of them), and a direction opposite to the midpoint of a semicircle
illuminates every vertex whose arc lies in it. With five arcs one semicircle holds three.
QED

### 8.3 The spatial analogue: evidence only [num]

*Conjecture 8.3.* Among any five pairwise non-antipodal vertices of a 3-polytope, some
three have a common illuminating direction.

`code/tight_sets.py` searched 800 random polytopes (8-39 vertices, normal, uniform and
near-spherical point clouds) for the largest pairwise non-antipodal vertex set in which
every triple is tight: the maximum found was 4 in every run.
Conjecture 8.3 would settle every type of 7.1 except (3,3,3,3), which would still need
one non-tight class among the four triangles.

Why the planar proof does not lift: on S^2 a closed antipode-free set U still misses
some pair p, -p, but splitting needs a whole great circle missing U, and that can fail
(three caps of radius 30 degrees around three vertices of a regular tetrahedron form an
antipode-free set that meets every great circle). The abstract convexity version is also
false: five thin lunes arranged like five lines in general position give five convex
sets that pairwise intersect with no common point of three. What a proof must use is
that the tiles N(v) are interior-disjoint (any two are separated by a great circle);
the line-arrangement example violates exactly this.

### 8.4 Outcome

The 12-vertex case is **not closed**. It is reduced to Proposition 8.1: show that some
class contains a non-tight triple. Conjecture 8.3 (numerically supported) would leave
only the type (3,3,3,3). No realization of the types other than (1,1,1,9) was found
(7.3), and in the realized example of 7.2 the large class has a common direction.
