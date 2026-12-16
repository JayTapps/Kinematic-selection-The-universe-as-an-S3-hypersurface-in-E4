"""test_686: why the leaf has three dimensions in four. The coincidences of a three-dimensional hypersurface in
four-dimensional flat space that the octality matrix leans on (derivation §61; paper S6, Section 5). Claude,
16 December 2026.

P1 [exact] Gauss's count. A metric on an n-manifold has n(n+1)/2 components and its curvature tensor
   n^2(n^2-1)/12; they are equal only at n = 3 (checked for n = 2..20). At n = 3 Gauss's equation
   R_ijkl = K_ik K_jl - K_il K_jk can therefore be solved for K: with M = -G (G the Einstein tensor computed from the
   curvature tensor), adj(M)/sqrt(det M) = sign(det K) K, on 200 random shape operators (derivation Thm 11.4, row 91).
P2 [numeric] The Newton tensors. For a hypersurface of flat R^(n+1) the Einstein tensor computed from Gauss's
   equation is G = -T_2(K), T_2 = sigma_2 I - sigma_1 K + K^2, in every dimension; adj(K) = T_(n-1)(K). So
   adj K = -G only at n = 3 (random K, n = 2..6): in three dimensions the matrix M of Gauss's equation is both the
   adjugate of the shape operator and minus the Einstein tensor.
P3 [exact + numeric] The Einstein-Hilbert rung is linear in the support function only at n = 3. Pointwise,
   sigma_2(K) dV = sigma_(n-2)(L) dnu with L = K^(-1) the radii of curvature (random K, n = 3..6), so
   int R dV = 2 int sigma_(n-2)(L_h) dnu; and sigma_(n-2) is additive, e_(n-2)(a + b) = e_(n-2)(a) + e_(n-2)(b),
   only at n = 3 (symbolic, n = 3..7). At n = 3 total scalar curvature is a Minkowski-additive, degree-one functional
   of the support function: the mean width (paper G2).
P4 [exact] so(4) = so(3) + so(3). The commutant of the adjoint representation of so(n) has dimension 2 at n = 4 and 1
   at n = 3, 5, 6, 7 (so(n) is simple except at n = 4); the self-dual and anti-self-dual 2-forms of R^4 commute with
   each other and each closes as su(2); the Hodge star on k-forms scales as lambda^(D - 2k) under g -> lambda^2 g, so
   on 2-forms it is scale-free only at D = 4.
P5 [exact] The log. In R^D, Delta^2 ln r = -2(D - 2)(D - 4)/r^4, so ln r is biharmonic away from the origin only at
   D = 4 (at D = 2 it is already harmonic); -ln r/8 pi^2 has Delta of -1/4 pi^2 r^2, minus the Laplacian's Green
   function, so it is the Green function of Delta^2 in four dimensions, scale-free.
P6 [exact] The Hurwitz lattice. The 24 Hurwitz units are closed under quaternion multiplication (the binary
   tetrahedral group); left multiplication by 1 + i carries them onto the 24 roots (+-1, +-1, 0, 0) of D_4, so the
   24-cell is self-dual; D_4's shortest vectors number 24 (derivation §109.4, row 163).
P7 [exact] The ladder: d^2/(d + 1) = (d/2)^2 only at d = 3 for d = 1..60, and there it is 9/4 (derivation §69.3,
   row 130; test_606 P6 checks the Fisher metric itself).
P8 [exact] What holds in every dimension: on S^d in R^(d+1) the interior and exterior Dirichlet-to-Neumann maps on
   degree-l data are l and l + d - 1, so their half-sum is l + (d - 1)/2, the eigenvalue of
   B_d = sqrt(-Delta + ((d - 1)/2)^2), for d = 2..7 (test_606 P1 checks d = 3).
C1 [control, must differ] At n = 4: the counts are 10 and 20, adj K differs from -G on a random K, and e_2 is not
   additive.
C2 [control, must differ] In four dimensions the Laplacian's log fails, Delta ln r = 2/r^2 != 0, and the 2-form star
   scales at D = 3 and D = 5.
"""
import itertools
import numpy as np, sympy as sp

ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
rng = np.random.default_rng(686)

def riemann_from_K(K):
    n = K.shape[0]
    R = np.zeros((n, n, n, n))
    for i, j, k, l in itertools.product(range(n), repeat=4):
        R[i, j, k, l] = K[i, k]*K[j, l] - K[i, l]*K[j, k]
    return R
def einstein_from_K(K):
    R = riemann_from_K(K)
    Ric = np.einsum('ikjk->ij', R)          # R_ij = R^k_ikj with the flat (identity) metric
    Rs = np.trace(Ric)
    return Ric - 0.5*Rs*np.eye(K.shape[0])
def adj(A):
    n = A.shape[0]
    C = np.zeros_like(A)
    for i in range(n):
        for j in range(n):
            minor = np.delete(np.delete(A, i, 0), j, 1)
            C[j, i] = (-1)**(i + j)*(np.linalg.det(minor) if n > 1 else 1.0)
    return C
def esym(vals, k):
    return sum(np.prod(c) for c in itertools.combinations(vals, k)) if k > 0 else 1.0
def sym(n):
    A = rng.normal(size=(n, n))
    return (A + A.T)/2

# P1
counts = {n: (n*(n + 1)//2, n**2*(n**2 - 1)//12) for n in range(2, 21)}
equal = [n for n, (a, b) in counts.items() if a == b]
dev = 0.0
for _ in range(200):
    K = sym(3)
    M = -einstein_from_K(K)
    Kt = adj(M)/np.sqrt(np.linalg.det(M))
    dev = max(dev, np.abs(Kt - np.sign(np.linalg.det(K))*K).max())
check("P1 n(n+1)/2 = n^2(n^2-1)/12 only at n = 3; there adj(M)/sqrt(det M) = sign(det K) K with M = -G",
      equal == [3] and dev < 1e-9, f"equal at {equal}; max deviation {dev:.1e}")

# P2
res = {}
for n in range(2, 7):
    dG, dA = 0.0, 0.0
    for _ in range(50):
        K = sym(n)
        G = einstein_from_K(K)
        ev = np.linalg.eigvalsh(K)
        T2 = esym(ev, 2)*np.eye(n) - esym(ev, 1)*K + K @ K
        dG = max(dG, np.abs(G + T2).max())
        dA = max(dA, np.abs(adj(K) + G).max())
    res[n] = (dG, dA)
gt2 = all(v[0] < 1e-9 for v in res.values())
only3 = [n for n, v in res.items() if v[1] < 1e-9]
check("P2 G = -T_2(K) for n = 2..6; adj K = -G only at n = 3",
      gt2 and only3 == [3], "; ".join(f"n={n}: |G+T2| {v[0]:.0e}, |adjK+G| {v[1]:.1e}" for n, v in res.items()))

# P3
pw = 0.0
for n in range(3, 7):
    for _ in range(50):
        K = sym(n) + 3*np.eye(n)
        ev = np.linalg.eigvalsh(K)
        lhs = esym(ev, 2)/np.prod(ev)                    # sigma_2(K) dV / dnu, dnu = det K dV
        rhs = esym(1/ev, n - 2)
        pw = max(pw, abs(lhs - rhs)/max(1.0, abs(rhs)))
additive = []
for n in range(3, 8):
    a = sp.symbols(f'a0:{n}'); b = sp.symbols(f'b0:{n}')
    e = lambda v: sum(sp.prod(c) for c in itertools.combinations(v, n - 2))
    diff = sp.expand(e([a[i] + b[i] for i in range(n)]) - e(a) - e(b))
    if diff == 0:
        additive.append(n)
check("P3 sigma_2(K) dV = sigma_(n-2)(K^-1) dnu (n = 3..6); e_(n-2) additive only at n = 3",
      pw < 1e-9 and additive == [3], f"pointwise max rel. dev {pw:.1e}; additive at {additive}")

# P4
def so_basis(n):
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n)); E[i, j], E[j, i] = 1, -1
            B.append(E)
    return B
def ad_matrices(n):
    B = so_basis(n); m = len(B)
    flat = np.array([b.flatten() for b in B]).T
    ads = []
    for X in B:
        cols = []
        for Y in B:
            Z = X @ Y - Y @ X
            cols.append(np.linalg.lstsq(flat, Z.flatten(), rcond=None)[0])
        ads.append(np.array(cols).T)
    return ads, m
commutant = {}
for n in range(3, 8):
    ads, m = ad_matrices(n)
    rows = []
    for A in ads:                                        # vec(C A - A C) = (A^T (x) I - I (x) A) vec C
        rows.append(np.kron(A.T, np.eye(m)) - np.kron(np.eye(m), A))
    Mbig = np.vstack(rows)
    s = np.linalg.svd(Mbig, compute_uv=False)
    commutant[n] = int(np.sum(s < 1e-9))
def E(i, j):
    X = np.zeros((4, 4)); X[i, j], X[j, i] = 1, -1
    return X
Jp = [E(0, 1) + E(2, 3), E(0, 2) - E(1, 3), E(0, 3) + E(1, 2)]
Jm = [E(0, 1) - E(2, 3), E(0, 2) + E(1, 3), E(0, 3) - E(1, 2)]
comm_pm = max(np.abs(a @ b - b @ a).max() for a in Jp for b in Jm)
def closes(J):
    flat = np.array([x.flatten() for x in J]).T
    worst = 0.0
    for a, b in itertools.combinations(J, 2):
        Z = (a @ b - b @ a).flatten()
        c = np.linalg.lstsq(flat, Z, rcond=None)[0]
        worst = max(worst, np.abs(flat @ c - Z).max())
    return worst
lam, D, k = sp.symbols('lambda D k', positive=True)
star_scaling = lam**(D - 2*k)                            # sqrt(g) g^{-1}...g^{-1}: lambda^D * lambda^(-2k)
scale_free_D = sp.solve(sp.Eq(D - 2*2, 0), D)
check("P4 so(n) commutant dims {3:1, 4:2, 5:1, 6:1, 7:1}; Lambda^2_+ and Lambda^2_- commute and each closes; "
      "the star on 2-forms is scale-free only at D = 4",
      commutant == {3: 1, 4: 2, 5: 1, 6: 1, 7: 1} and comm_pm < 1e-12 and closes(Jp) < 1e-12 and closes(Jm) < 1e-12
      and scale_free_D == [4], f"commutants {commutant}; [L+, L-] max {comm_pm:.0e}")

# P5
r, Dd = sp.symbols('r D', positive=True)
lap = lambda f: sp.diff(f, r, 2) + (Dd - 1)/r*sp.diff(f, r)
bil_log = sp.factor(sp.simplify(lap(lap(sp.log(r)))))
target = -2*(Dd - 2)*(Dd - 4)/r**4
G2 = -sp.log(r)/(8*sp.pi**2)
lapG2_4 = sp.simplify(lap(G2).subs(Dd, 4))
check("P5 Delta^2 ln r = -2(D-2)(D-4)/r^4; at D = 4 Delta(-ln r/8pi^2) = -1/(4 pi^2 r^2)",
      sp.simplify(bil_log - target) == 0 and sp.simplify(lapG2_4 + 1/(4*sp.pi**2*r**2)) == 0,
      f"Delta^2 ln r = {bil_log}; Delta G = {lapG2_4}")

# P6
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
H = sp.Rational(1, 2)
units = set()
for i in range(4):
    for s in (1, -1):
        v = [0, 0, 0, 0]; v[i] = s; units.add(tuple(sp.Integer(x) for x in v))
for signs in itertools.product((H, -H), repeat=4):
    units.add(tuple(signs))
closed = all(qmul(p, q) in units for p in units for q in units)
roots = set()
for i, j in itertools.combinations(range(4), 2):
    for si, sj in itertools.product((1, -1), repeat=2):
        v = [0, 0, 0, 0]; v[i], v[j] = si, sj; roots.add(tuple(sp.Integer(x) for x in v))
image = {qmul((1, 1, 0, 0), u) for u in units}
lat = [v for v in itertools.product(range(-2, 3), repeat=4) if sum(v) % 2 == 0 and any(v)]
mn = min(sum(x*x for x in v) for v in lat)
shortest = sum(1 for v in lat if sum(x*x for x in v) == mn)
check("P6 24 Hurwitz units closed under multiplication; (1+i) x units = the 24 roots of D_4; kissing number 24",
      len(units) == 24 and closed and image == roots and shortest == 24, f"|units| {len(units)}, shortest {shortest}")

# P7
eq = [d for d in range(1, 61) if sp.Rational(d*d, d + 1) == sp.Rational(d*d, 4)]
check("P7 d^2/(d+1) = (d/2)^2 only at d = 3, value 9/4", eq == [3] and sp.Rational(3*3, 3 + 1) == sp.Rational(9, 4),
      f"equal at {eq}")

# P8
l_ = sp.symbols('l', nonnegative=True)
okd = True
for dv in range(2, 8):
    lap_d = lambda f: sp.diff(f, r, 2) + dv/r*sp.diff(f, r) - l_*(l_ + dv - 1)/r**2*f      # R^(d+1), degree l
    fin, fout = r**l_, r**(-l_ - dv + 1)
    harm = sp.simplify(lap_d(fin)) == 0 and sp.simplify(lap_d(fout)) == 0
    dtn_in = sp.simplify(sp.diff(fin, r).subs(r, 1))
    dtn_out = sp.simplify(-sp.diff(fout, r).subs(r, 1))
    half = sp.simplify((dtn_in + dtn_out)/2)
    Bd = sp.sqrt(l_*(l_ + dv - 1) + sp.Rational(dv - 1, 2)**2)
    okd &= harm and sp.simplify(half - (l_ + sp.Rational(dv - 1, 2))) == 0 and sp.simplify(Bd**2 - half**2) == 0
check("P8 on S^d the Dirichlet-to-Neumann half-sum is l + (d-1)/2 = B_d, d = 2..7", okd)

# C1
K4 = sym(4)
c1 = (counts[4] == (10, 20)) and np.abs(adj(K4) + einstein_from_K(K4)).max() > 1e-3 and 4 not in additive
check("C1 [control] at n = 4: counts 10 vs 20, adj K != -G, e_2 not additive", c1,
      f"|adj K + G| = {np.abs(adj(K4) + einstein_from_K(K4)).max():.2f}")

# C2
lap_log4 = sp.simplify(lap(sp.log(r)).subs(Dd, 4))
c2 = lap_log4 != 0 and all(star_scaling.subs({D: Dv, k: 2}) != 1 for Dv in (3, 5))
check("C2 [control] Delta ln r = 2/r^2 in four dimensions; the 2-form star scales at D = 3, 5", c2,
      f"Delta ln r = {lap_log4}")

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
raise SystemExit(0 if ok_all else 1)
