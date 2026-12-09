#!/usr/bin/env python3
"""
Classification: EXPLORATORY — KO-era exploratory check of algebraic Gauss condition det M >= 0 (lacks Codazzi; superseded for realizability by test_58_radial_graph_embedding.py).

test_embedding_rigidity.py  (KO framework, candidate Test 15)

Question: which 3-geometries can be a C^2 hypersurface in E^4?

Tool: the Gauss equation R_ijkl = K_ik K_jl - K_il K_jk requires, in an
orthonormal frame, that the curvature operator M on 2-forms (3x3 symmetric,
pairs (23),(31),(12)) equal cof(K) for some symmetric K.
Since det(cof K) = (det K)^2 >= 0, a NECESSARY local condition is

        det M >= 0          (algebraic Gauss criterion)

and when det M > 0, K is recovered algebraically (T.Y. Thomas rigidity):
        K = +/- cof(M) / sqrt(det M).
(Codazzi is a further differential condition -- NOT tested here.)

Tests:
 A: round S^3            -> det M > 0, K = I/a (round sphere in E^4)
 B: hyperbolic H^3       -> det M < 0  (Cartan obstruction, algebraic form)
 C: Schwarzschild t=const slice -> det M sign, recover K, compare Flamm
 D: linearised conformal perturbation g=(1+2eps psi)delta -> symbolic M
 E: numeric blob psi = A exp(-r^2/2s^2): det M sign for A>0 (overdensity)
    vs A<0 (void), at centre and shoulder
 F: random Gaussian field: volume fraction with det M < 0
"""
import sympy as sp
import numpy as np

# ---------- curvature machinery (diagonal metrics) ----------
def christoffel(g, coords):
    n = len(coords); ginv = g.inv()
    Gam = [[[sp.S(0)]*n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                s = sp.S(0)
                for d in range(n):
                    s += ginv[a, d]*(sp.diff(g[d, b], coords[c])
                                     + sp.diff(g[d, c], coords[b])
                                     - sp.diff(g[b, c], coords[d]))
                Gam[a][b][c] = sp.simplify(s/2)
    return Gam

def riemann_low(g, coords):
    n = len(coords); Gam = christoffel(g, coords)
    Rup = [[[[sp.S(0)]*n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    t = sp.diff(Gam[a][b][d], coords[c]) - sp.diff(Gam[a][b][c], coords[d])
                    for e in range(n):
                        t += Gam[a][c][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][c]
                    Rup[a][b][c][d] = t
    Rlow = [[[[sp.S(0)]*n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    s = sp.S(0)
                    for e in range(n):
                        s += g[a, e]*Rup[e][b][c][d]
                    Rlow[a][b][c][d] = sp.simplify(s)
    return Rlow

PAIRS = [(1, 2), (2, 0), (0, 1)]   # A=0:(23), A=1:(31), A=2:(12)

def curvature_operator(g, coords):
    """M_AB in orthonormal frame, diagonal metric assumed."""
    R = riemann_low(g, coords)
    M = sp.zeros(3, 3)
    for A, (i, j) in enumerate(PAIRS):
        for B, (k, l) in enumerate(PAIRS):
            norm = sp.sqrt(g[i, i]*g[j, j]*g[k, k]*g[l, l])
            M[A, B] = sp.simplify(R[i][j][k][l]/norm)
    return M

# ---------- Test A: round S^3 ----------
chi, th, ph, a = sp.symbols('chi theta phi a', positive=True)
gS = sp.diag(a**2, a**2*sp.sin(chi)**2, a**2*sp.sin(chi)**2*sp.sin(th)**2)
MS = curvature_operator(gS, [chi, th, ph])
print("A) S^3  curvature operator M =", [sp.simplify(MS[i, i]) for i in range(3)],
      " det =", sp.simplify(MS.det()))

# ---------- Test B: H^3 ----------
gH = sp.diag(a**2, a**2*sp.sinh(chi)**2, a**2*sp.sinh(chi)**2*sp.sin(th)**2)
MH = curvature_operator(gH, [chi, th, ph])
print("B) H^3  curvature operator M =", [sp.simplify(MH[i, i]) for i in range(3)],
      " det =", sp.simplify(MH.det()))

# ---------- Test C: Schwarzschild t=const slice ----------
r, m = sp.symbols('r m', positive=True)
gSch = sp.diag(1/(1 - 2*m/r), r**2, r**2*sp.sin(th)**2)
MSch = curvature_operator(gSch, [r, th, ph])
MSch = sp.simplify(MSch)
detSch = sp.simplify(MSch.det())
print("C) Schwarzschild slice M diag =", [sp.simplify(MSch[i, i]) for i in range(3)],
      " det =", detSch)
# recover K = cof(M)/sqrt(det M) and compare with Flamm paraboloid
cof = sp.simplify(MSch.adjugate().T)          # adjugate = cof^T; symmetric here
K = sp.simplify(cof/sp.sqrt(detSch))
print("   recovered K (orthonormal frame) diag =", [sp.simplify(K[i, i]) for i in range(3)])
# Flamm embedding w(r) = sqrt(8m(r-2m)): principal curvatures (orthonormal):
# radial: kappa_r = -sqrt(m/2)/r^(3/2) * ... compute directly from embedding
wr = sp.sqrt(8*m*(r - 2*m))
wp = sp.diff(wr, r)
# surface of revolution x=(r,Omega) with height w(r); induced g_rr = 1+w'^2 = 1/(1-2m/r) check:
print("   Flamm check 1 + w'^2 =", sp.simplify(1 + wp**2), " (should be 1/(1-2m/r))")
# principal curvatures of revolution hypersurface in E^4:
kap_r = sp.simplify(sp.diff(wp, r)/(1 + wp**2)**sp.Rational(3, 2))
kap_t = sp.simplify(wp/(r*sp.sqrt(1 + wp**2)))
print("   Flamm principal curvatures: kappa_r =", sp.simplify(kap_r),
      ", kappa_tangential =", sp.simplify(kap_t))
print("   products: k_t*k_t =", sp.simplify(kap_t**2), " (compare M_rr-pair...)",
      " k_r*k_t =", sp.simplify(kap_r*kap_t))

# ---------- Test D: linearised conformal perturbation ----------
x, y, z, eps = sp.symbols('x y z epsilon')
psi = sp.Function('psi')(x, y, z)
gP = sp.eye(3)*(1 + 2*eps*psi)
MP = curvature_operator(gP, [x, y, z])
MP1 = MP.applyfunc(lambda e: sp.series(e, eps, 0, 2).removeO().coeff(eps))
MP1 = sp.simplify(MP1)
H = sp.Matrix(3, 3, lambda i, j: sp.diff(psi, [x, y, z][i], [x, y, z][j]))
lap = sum(sp.diff(psi, c, 2) for c in (x, y, z))
print("D) linearised M  ==  Hess(psi) - Lap(psi) I ?",
      sp.simplify(MP1 - (H - lap*sp.eye(3))) == sp.zeros(3, 3))
print("   linearised M  ==  Lap(psi) I - Hess(psi) ?",
      sp.simplify(MP1 - (lap*sp.eye(3) - H)) == sp.zeros(3, 3))
print("   M1 (for the record):"); sp.pprint(MP1)

# ---------- Test E: Gaussian blob, overdensity vs void ----------
A_, s_ = 0.01, 1.0
def Mlin_num(psi_hess, sign_formula):
    Hn = psi_hess
    return sign_formula(Hn)

def blob_hess(Aamp, sig, pos):
    X = np.array(pos, float); r2 = X @ X
    f = Aamp*np.exp(-r2/(2*sig**2))
    # Hess of A e^{-r^2/2s^2}: f * (X X^T / s^4 - I/s^2)
    return f*(np.outer(X, X)/sig**4 - np.eye(3)/sig**2)

# decide formula sign using Test C consistency: for vacuum exterior psi=m/r,
# exact Schwarzschild gave M=diag(?,?,?) with det>0; harmonic psi -> lap=0 ->
# M = +Hess or -Hess.  Hess(m/r) = m(3 x x^T/r^5 - I/r^3): radial eig +2m/r^3,
# tangential -m/r^3. Exact M (test C) tells which sign matches.
print("E) blob test (numeric), A=%.3f sigma=%.1f" % (A_, s_))
for label, Aamp in [("overdensity (psi>0)", +A_), ("void (psi<0)", -A_)]:
    for ptlabel, pt in [("centre", (1e-6, 0, 0)), ("shoulder r=1.5s", (1.5, 0, 0))]:
        Hn = blob_hess(Aamp, s_, pt)
        lapn = np.trace(Hn)
        M_a = Hn - lapn*np.eye(3)      # candidate sign 1
        M_b = lapn*np.eye(3) - Hn      # candidate sign 2
        print(f"   {label:22s} {ptlabel:16s} det(H-LapI)={np.linalg.det(M_a):+.3e}"
              f"  det(LapI-H)={np.linalg.det(M_b):+.3e}")

# ---------- Test F: random Gaussian field, fraction det<0 ----------
rng = np.random.default_rng(42)
N = 64; L = 2*np.pi
k1 = np.fft.fftfreq(N, d=L/N)*2*np.pi
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
K2 = KX**2 + KY**2 + KZ**2
amp = np.where(K2 > 0, K2**(-1.0), 0.0)   # red-ish spectrum
phases = rng.uniform(0, 2*np.pi, (N, N, N))
field_k = amp*np.exp(1j*phases)
psi_f = np.fft.ifftn(field_k).real
psi_f *= 0.01/psi_f.std()
def d2(f, i, j):
    ki = [KX, KY, KZ]
    return np.fft.ifftn(-ki[i]*ki[j]*np.fft.fftn(f)).real
Hxx, Hyy, Hzz = d2(psi_f,0,0), d2(psi_f,1,1), d2(psi_f,2,2)
Hxy, Hxz, Hyz = d2(psi_f,0,1), d2(psi_f,0,2), d2(psi_f,1,2)
lapF = Hxx + Hyy + Hzz
# det of M = H - Lap I  (sign choice 1); fraction <0 identical for choice 2 by oddness? no:
# M_b = -M_a + stuff... compute both.
def detfield(sign):
    Mxx = sign*(Hxx) - sign*0  # build properly below
    pass
def det_M(H_list, lap, mode):
    Hxx,Hyy,Hzz,Hxy,Hxz,Hyz = H_list
    if mode == 1:   # H - Lap I
        a,b,c = Hxx-lap, Hyy-lap, Hzz-lap; d,e,f = Hxy,Hxz,Hyz
    else:           # Lap I - H
        a,b,c = lap-Hxx, lap-Hyy, lap-Hzz; d,e,f = -Hxy,-Hxz,-Hyz
    return a*(b*c - f*f) - d*(d*c - f*e) + e*(d*f - b*e)
H_list = (Hxx,Hyy,Hzz,Hxy,Hxz,Hyz)
for mode in (1, 2):
    D = det_M(H_list, lapF, mode)
    print(f"F) random field: fraction det<0 (sign mode {mode}) = {(D<0).mean():.3f}")

print("\n[EXPLORATORY] test_15_embedding_rigidity.py: KO-era exploratory check of algebraic Gauss condition det M >= 0 (lacks Codazzi; superseded for realizability by test_58_radial_graph_embedding.py).", flush=True)
