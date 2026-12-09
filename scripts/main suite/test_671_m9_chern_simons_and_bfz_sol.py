"""test_671: M9's two independent checks: Chern-Simons along Cartan's family, and Bryant-Florit-Ziller's f_{-1} is Sol.

Serves: M9 (working draft, `working docs/current/maths_drafts_dec26/M9_bundle/`), Theorem 4.1(2), Proposition 4.3,
Proposition 4.4, Theorem 6.2 and Remark 6.4. Written 8 December 2026 in the review of Gemini's M9 draft, by routes
the draft does not use.

Conventions.
- Left-invariant metric on SU(2) with Milnor frame [e_2,e_3] = l1 e_1 (cyclic), l_i > 0; connection
  nabla_{e_i} e_j = mu_i eps_{ijk} e_k with mu_i = (l1+l2+l3)/2 - l_i; dtheta^k = -l_k theta^i ^ theta^j (cyclic);
  volume 16 pi^2/(l1 l2 l3) (2 pi^2 at the unit round metric l = (2,2,2)).
- CS_Pont = -(1/(8 pi^2)) int tr(omega ^ d omega + (2/3) omega ^ omega ^ omega), MB Proposition 5.21's normalisation,
  with omega the so(3)-valued connection form of the Milnor frame. Chern and Simons (1974): a closed 3-manifold
  conformally immersed in E^4 (or S^4) has (1/2) CS_Pont an integer for any global frame.
- BFZ = Bryant, Florit and Ziller, Adv. Math. 475 (2025) 110338, Section 4.1: g0 = sqrt2 (cos x cos y, cos x sin y,
  sin x cos y, sin x sin y), xi = (g0)_{xy}/sqrt2, g = (g0, 1) (their (14)), and
  f_{-1}(x,y,t) = (1/sqrt2)(cosh t g0 + sqrt2 sinh t xi, 2 cosh t) (their (15)), in R^{4,1} with eta = diag(1,1,1,1,-1).

Registered claims (8 December 2026, before the run).
P1 [exact] Normalisation and MB 5.21's range: the raw integral at the unit round metric l = (2,2,2) times
   -1/(8 pi^2) is exactly -2 (P1a); at two rational Milnor triples with M > 0 (in U), CS_Pont lies strictly inside
   (-4, -2), as MB 5.21 states for non-round metrics of U (P1b).
P2 [symbolic] On Cartan's family l = (p^2, q^2, (p+q)^2), CS_Pont is exactly -20 for all p, q > 0 (simplified
   difference zero), so (1/2) CS_Pont = -10 is an integer constant along the family, as Chern-Simons requires of
   metrics induced on hypersurfaces of S^4.
P3 [exact] At the unit Berger sphere l = (2/r, 2/r, 2r), CS_Pont = -2r^4 + 4r^2 - 4 identically in r (control on the
   computation away from the family; the Berger spheres in U are MB's).
P4 [symbolic] From BFZ (15) alone: <f,f> = -1, <g,g> = 1, g orthogonal to f and its three derivatives; the induced
   metric in u = (x+y)/sqrt2, v = (x-y)/sqrt2, z = -t is e^{2z} du^2 + e^{-2z} dv^2 + dz^2 (Sol's).
P5 [symbolic] The intrinsic Ricci endomorphism of that metric, computed from its Christoffel symbols, has eigenvalues
   {0, 0, -2} (scalar curvature -2).
P6 [symbolic] With normal g, the shape operator has determinant on its rank-two block equal to 2, and its nonzero
   principal curvatures are sqrt2 e^{t} and sqrt2 e^{-t} (checked as roots: trace 2 sqrt2 cosh t, product 2).
Controls (must fail).
C1 The Berger sphere at r = 3/2 (outside Cartan's family) does not give an integer (1/2) CS_Pont.
C2 BFZ's Corollary 15 lists Ricci {-2, -4, -4} for f_{-1}: this differs from P5's eigenvalues.
C3 BFZ Section 4.1 lists principal curvatures {cosh t + sinh t, cosh t - sinh t, 0}: their product, 1, differs from
   P6's determinant 2.
"""
import sys
import sympy as sp

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def eps(i, j, k):
    return sp.LeviCivita(i, j, k)


def cs_raw(l1, l2, l3):
    """int tr(omega ^ d omega + 2/3 omega^3) over SU(2) for the Milnor frame, exact."""
    lam = [sp.sympify(l1), sp.sympify(l2), sp.sympify(l3)]
    s = sp.Rational(1, 2) * sum(lam)
    mu = [s - x for x in lam]
    w = [[[mu[i] * eps(i, j, k) for i in range(3)] for j in range(3)] for k in range(3)]  # omega^k_j

    def d1(a):  # exterior derivative of a constant-coefficient 1-form
        out = {}
        for k in range(3):
            i, j = (k + 1) % 3, (k + 2) % 3
            key = tuple(sorted((i, j)))
            sgn = 1 if (i, j) == key else -1
            out[key] = out.get(key, 0) + a[k] * (-lam[k]) * sgn
        return out

    def w11(a, b):
        out = {}
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                key = tuple(sorted((i, j)))
                sgn = 1 if (i, j) == key else -1
                out[key] = out.get(key, 0) + a[i] * b[j] * sgn
        return out

    def w12(a, B):
        tot = 0
        for (i, j), c in B.items():
            k = 3 - i - j
            tot += a[k] * c * eps(k, i, j)
        return tot

    tot = 0
    for a in range(3):
        for b in range(3):
            tot += w12(w[a][b], d1(w[b][a]))
            for c in range(3):
                tot += sp.Rational(2, 3) * w12(w[a][b], w11(w[b][c], w[c][a]))
    return sp.simplify(tot * 16 * sp.pi**2 / (lam[0] * lam[1] * lam[2]))


def cs_pont(l1, l2, l3):
    return sp.simplify(-cs_raw(l1, l2, l3) / (8 * sp.pi**2))


# P1: normalisation and MB 5.21 at two rational triples in U
raw_round = cs_raw(2, 2, 2)
check("P1a [exact]: -(1/8pi^2) * raw integral at the unit round metric = -2", sp.simplify(-raw_round / (8 * sp.pi**2) + 2) == 0,
      f"raw={sp.sympify(raw_round)}")


def mb521(l1, l2, l3):
    """MB Prop 5.21 closed form -4 + 2XYZ/(ABC) with X, Y, Z the shape-operator eigenvalues k_i
    (K-tilde = sqrt(det M) M^{-1}) and A, B, C the M-eigenvalues, in MB's own normalisation (ABC = det M,
    XYZ = det K-tilde = sqrt det M), so 2XYZ/ABC = 2/sqrt(det M) * ... computed directly from the frame here."""
    lam = [sp.sympify(l1), sp.sympify(l2), sp.sympify(l3)]
    s = sp.Rational(1, 2) * sum(lam)
    mu = [s - x for x in lam]
    m = [mu[i] * lam[i] - mu[(i + 1) % 3] * mu[(i + 2) % 3] for i in range(3)]
    detM = m[0] * m[1] * m[2]
    k = [sp.sqrt(detM) / mi for mi in m]
    return m, k


# MB 5.21's closed form in its own variables is tied to its own Milnor normalisation; here we test the structural
# statement it rests on: CS_Pont in (-4, -2] on U with -2 only at the round metric, at two rational points of U.
for trip in [(2, 2, sp.Rational(5, 2)), (sp.Rational(9, 4), 2, sp.Rational(7, 4))]:
    m, k = mb521(*trip)
    inU = all(sp.sympify(x) > 0 for x in m)
    val = cs_pont(*trip)
    check(f"P1b [exact]: Milnor {tuple(trip)} lies in U (M > 0) and CS_Pont lies in (-4, -2)", inU and (-4 < val < -2),
          f"M={m}, CS_Pont={sp.sympify(val)}")

# P2: Cartan's family
p, q, r = sp.symbols('p q r', positive=True)
fam = cs_pont(p**2, q**2, (p + q)**2)
check("P2 [symbolic]: CS_Pont on l = (p^2, q^2, (p+q)^2) simplifies to -20 for all p, q > 0",
      sp.simplify(fam + 20) == 0, f"CS_Pont={sp.simplify(fam)}")

# P3: Berger control formula
ber = cs_pont(2 / r, 2 / r, 2 * r)
check("P3 [exact]: Berger l = (2/r, 2/r, 2r): CS_Pont = -2r^4 + 4r^2 - 4 identically",
      sp.simplify(ber - (-2 * r**4 + 4 * r**2 - 4)) == 0, f"CS_Pont(r)={sp.factor(ber)}")

# C1: Berger r = 3/2 is not integral
cval = sp.sympify(ber.subs(r, sp.Rational(3, 2)))
check("C1 [control]: Berger r = 3/2 gives non-integer (1/2) CS_Pont (as it must fail)", not (cval / 2).is_integer,
      f"(1/2)CS_Pont={cval/2}")

# P4-P6: BFZ (15)
x, y, t = sp.symbols('x y t', real=True)
s2 = sp.sqrt(2)
g0 = s2 * sp.Matrix([sp.cos(x) * sp.cos(y), sp.cos(x) * sp.sin(y), sp.sin(x) * sp.cos(y), sp.sin(x) * sp.sin(y)])
xi = sp.diff(g0, x, y) / s2
f = sp.Matrix(list((sp.cosh(t) * g0 + s2 * sp.sinh(t) * xi) / s2) + [2 * sp.cosh(t) / s2])
gN = sp.Matrix(list(g0) + [1])
eta = sp.diag(1, 1, 1, 1, -1)


def ip(a, b):
    return sp.simplify((a.T * eta * b)[0])


X = [x, y, t]
D = [sp.diff(f, v) for v in X]
norms = (ip(f, f), ip(gN, gN), ip(gN, f), [ip(gN, d) for d in D])
check("P4a [symbolic]: <f,f> = -1, <g,g> = 1, g orthogonal to f and to f_x, f_y, f_t",
      norms[0] == -1 and norms[1] == 1 and norms[2] == 0 and all(z == 0 for z in norms[3]), f"{norms}")
G = sp.Matrix(3, 3, lambda i, j: ip(D[i], D[j]))
u, v, z = sp.symbols('u v z', real=True)
sub = {x: (u + v) / s2, y: (u - v) / s2, t: -z}
Jac = sp.Matrix(3, 3, lambda i, j: sp.diff([(u + v) / s2, (u - v) / s2, -z][i], [u, v, z][j]))
Guvz = sp.simplify(Jac.T * G.subs(sub) * Jac)
target = sp.diag(sp.exp(2 * z), sp.exp(-2 * z), 1)
check("P4b [symbolic]: induced metric in (u, v, z) is e^{2z}du^2 + e^{-2z}dv^2 + dz^2",
      sp.simplify((Guvz - target).applyfunc(lambda e: sp.simplify(e.rewrite(sp.exp)))) == sp.zeros(3, 3), f"{Guvz}")

# P5: intrinsic Ricci of the (x, y, t) metric
n = 3
Gi = sp.simplify(G.inv())
Gam = [[[sp.simplify(sum(Gi[a, d] * (sp.diff(G[d, b], X[c]) + sp.diff(G[d, c], X[b]) - sp.diff(G[b, c], X[d]))
                         for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]


def riem(a, b, c, d):
    return (sp.diff(Gam[a][b][d], X[c]) - sp.diff(Gam[a][b][c], X[d])
            + sum(Gam[a][c][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][c] for e in range(n)))


Ric = sp.Matrix(n, n, lambda b, d: sp.simplify(sum(riem(a, b, a, d) for a in range(n))))
RicEnd = sp.simplify(Gi * Ric)
lam_s = sp.symbols('lam')
charpoly = sp.factor(sp.simplify((RicEnd - lam_s * sp.eye(3)).det()))
check("P5 [symbolic]: Ricci endomorphism's characteristic polynomial is -lam^2 (lam + 2): eigenvalues {0, 0, -2}",
      sp.simplify(charpoly - (-(lam_s**2) * (lam_s + 2))) == 0, f"charpoly={charpoly}")

# P6: shape operator
II = sp.Matrix(3, 3, lambda i, j: ip(sp.diff(gN, X[i]), D[j]))
S = sp.simplify(Gi * II)
tr_S = sp.simplify(S.trace())
sig2 = sp.simplify((S.trace()**2 - (S * S).trace()) / 2)
detS = sp.simplify(S.det())
check("P6 [symbolic]: shape operator has det 0, sigma_2 = 2 and trace 2 sqrt2 cosh t, so principal curvatures "
      "sqrt2 e^{+t}, sqrt2 e^{-t}, 0",
      detS == 0 and sp.simplify(sig2 - 2) == 0 and sp.simplify(tr_S - 2 * s2 * sp.cosh(t)) == 0,
      f"tr={tr_S}, sigma2={sig2}, det={detS}")

# C2, C3: BFZ's stated values against the computation
ric_eigs = sorted([sp.sympify(e) for e in RicEnd.subs(t, 0).eigenvals(multiple=True)])
check("C2 [control]: BFZ Cor. 15's {-2,-4,-4} differs from the computed Ricci eigenvalues",
      ric_eigs != sorted([-2, -4, -4]), f"computed={ric_eigs}")
prod_bfz = sp.simplify((sp.cosh(t) + sp.sinh(t)) * (sp.cosh(t) - sp.sinh(t)))
check("C3 [control]: BFZ's stated principal curvatures have product 1, not the computed sigma_2 = 2",
      sp.simplify(prod_bfz - sig2) != 0, f"product={prod_bfz}, sigma2={sig2}")

print(f"=== SUMMARY: {len(FAIL)} failure(s) ===")
sys.exit(1 if FAIL else 0)
