#!/usr/bin/env python3
"""
test_700 -- THE OVERLAP ON THE HURWITZ LATTICE, WITH THE ADVANCE ALONG A HURWITZ UNIT, IS REFLECTION POSITIVE
FOR 0 < M0 < M0* = 0.58852587; ALONG THAT AXIS THE SCALARS AND CELMASTER'S TRIANGLES ARE TOO, AND IN EVERY
REFLECTION-SYMMETRIC SU(2) BACKGROUND TRIED THE OVERLAP'S REFLECTED KERNEL STAYS POSITIVE.

Ledger row 163; derivation §109.4. Built from the row-163 bundle (writeup and scripts 1, 3 and 4), with its
fixed-background test rewritten in the reflection pairing of test_657 and calibrated on Wilson's hypercubic action.

Conventions. Hermitian Euclidean gammas, gamma_4 along the advance. Hurwitz lattice H = Z^4 u (Z + 1/2)^4, its 24
units u (sum_u u_mu u_nu = 6 delta_mu nu), the advance along the unit (0,0,0,1), so the layers sit at x_4 in Z/2.
Wilson kernel on the 24 units, r = 1:
    D_W(k) = (-M0 + (1/6) sum_u (1 - cos k.u)) + (i/6) sum_u (u.gamma) sin k.u,
overlap D_ov = M0 (1 + gamma_5 sgn(gamma_5 D_W)), massive form D = (1 - m/2M0) D_ov + m. Since
(gamma_5 D_W)^2 = W^2 + s^2, D_ov = M0 (1 + D_W/rho), rho = sqrt(W^2 + s^2), in closed form.
Site reflection x_4 -> -x_4. The reflected one-particle form on fields at x_4 > 0 is
    M_(x a),(y b) = -[G(y, theta x) gamma_4]_(b a),   G = D^-1                      (test_657's form)
and at fixed leaf momentum p it is the Hankel matrix gamma_4 G_p(t + t'), t, t' > 0 (eigenvalues unchanged).
The leaf momentum p runs over [-pi, pi)^3 and k_4 over [0, 4 pi): the zone of the Hurwitz lattice (dual 2 pi D4).

Pre-registered checks:
  P1 [exact]   Along a D4 axis the W(F4) Wilson forward block A = -sqrt2 C + 2 r C g4 - i sqrt2 g4 (S.gamma) obeys
               (A + sqrt2 C)^2 = (4 r^2 C^2 + 2|S|^2) I, so it is indefinite at every r when S != 0 (test_657 P4
               in one line).
  P2 [exact]   Along a Hurwitz unit every unit triangle with vertices on both sides of x_4 = 0 has x_4 = (-1/2, 0,
               1/2), its off-plane vertices joined by a pure-advance unit, so it is its own mirror image; and the
               free scalar's reflected covariance on the layers x_4 = 1/2 .. 4 is positive semidefinite on the
               8^3 leaf grid (m = 0.3).
  P3 [exact]   At p = 0, k_4 = i omega, x = cosh(omega/2), Mt = 3 M0/2: (9/4)(W^2 + s_4^2) equals
               f(x) = 4x^3 + (3 + 2Mt)x^2 + (8Mt - 36)x + (Mt - 5)^2 + 4 identically; its two branch points
               x > 1 merge at M0* = 0.58852587 (bisection, to 1e-8), a double root at x > 1.
  P4 [numeric] Along a D4 axis, at p* = (pi/2, pi/2, pi/2): tr(g4 G) = 0 at every k_4 and the folded reflected
               block is indefinite, for the massive (m = 0.2) and massless overlap.
  P5 [numeric] Hurwitz unit, free: the reflected Hankel matrix (integer layers t = 1..5, and all layers
               t = 1/2..4) is positive semidefinite, min/max >= -1e-12, on the 8^3 leaf grid with the zone boundary
               and 100 random momenta, at M0 = 0.3, 0.5, 0.58 and m = 0.2, 0.01.
  C1 [control] M0 = 0.59 and 0.60 (above M0*): negative at p = 0, min/max < -1e-6.
  P6 [40 digits] The worst grid case of P5, p = (pi, pi, pi), M0 = 0.58, m = 0.01, all layers: smallest eigenvalue
               > 0; and at p = 0, M0 = 0.59 it is < 0.
  P7 [numeric] Position space, torus L = (2, 2, 2, 6), free, M0 = 0.45, m = 0.2: the reflected form is positive,
               smallest eigenvalue 6.061e-6 (the bundle's value).
  P8 [numeric] Fixed reflection-symmetric SU(2) backgrounds (U on a link equals U on its mirror image, crossing
               links set to 1), form M above:
               (a) calibration: Wilson's hypercubic action, r = 1, link reflection, L = (3, 3, 3, 4), g = 0.6:
                   positive semidefinite, as Osterwalder and Seiler require;
               (b) the Hurwitz-unit overlap, M0 = 0.45, m = 0.2: positive at g = 0.3 (three seeds) on (2, 2, 2, 6)
                   and at g = 0.6 on (2, 2, 2, 4).
  C2 [control] The form without the transpose, gamma_4 G(y, theta x) placed at (x, y) as in the bundle's script 4:
               Wilson's calibrated action fails it at g = 0.05, so that form cannot decide.
  C3 [control] The 24-unit Wilson action itself (free, m = 0.2) is indefinite on (2, 2, 2, 6) (test_657 P4), and
               the overlap above M0*, M0 = 0.9 at g = 0.3, is indefinite.

Runs under python3 -I with numpy, sympy and mpmath.
"""
import sys
from itertools import product
import numpy as np
import sympy as sp
import mpmath as mp

RESULTS = []
def check(tag, cond, msg):
    RESULTS.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}", flush=True)

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex); Z2 = np.zeros((2, 2), complex)
g4 = np.block([[Z2, I2], [I2, Z2]]); GAM = [np.block([[Z2, -1j*s], [1j*s, Z2]]) for s in (s1, s2, s3)] + [g4]
g5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]; I4 = np.eye(4, dtype=complex)
UNITS = [tuple(sg if k == i else 0.0 for k in range(4)) for i in range(4) for sg in (-1.0, 1.0)]
UNITS += [tuple(x/2 for x in s) for s in product((-1.0, 1.0), repeat=4)]
U24 = np.array(UNITS)
ROOTS = np.array([tuple(si if k == i else (sj if k == j else 0) for k in range(4))
                  for i in range(4) for j in range(i+1, 4) for si in (-1, 1) for sj in (-1, 1)], float)

# ---------------- P1: the D4-axis Wilson obstruction in one line ----------------
sg = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
z2, e2 = sp.zeros(2), sp.eye(2)
G4s = sp.BlockMatrix([[z2, e2], [e2, z2]]).as_explicit()
Gjs = [sp.BlockMatrix([[z2, -sp.I*s], [sp.I*s, z2]]).as_explicit() for s in sg]
r, C, S1, S2, S3 = sp.symbols('r C S1 S2 S3', real=True)
A = sp.simplify(G4s*(2*r*C*sp.eye(4) - sp.sqrt(2)*C*G4s - sp.I*sp.sqrt(2)*(S1*Gjs[0] + S2*Gjs[1] + S3*Gjs[2])))
ok_h = sp.simplify(A.H - A) == sp.zeros(4)
ok_sq = sp.simplify((A + sp.sqrt(2)*C*sp.eye(4))**2 - (4*r**2*C**2 + 2*(S1**2 + S2**2 + S3**2))*sp.eye(4)) == sp.zeros(4)
check("P1", ok_h and ok_sq, "A hermitian; (A + sqrt2 C)^2 = (4r^2C^2 + 2|S|^2) I, so spec A = -sqrt2 C +/- sqrt(4r^2C^2 + 2|S|^2)")

# ---------------- P2: triangles and the free scalar along a Hurwitz unit ----------------
u2 = set(tuple(int(round(2*c)) for c in u) for u in UNITS)
sites = [v for v in product(range(-3, 4), repeat=4) if len(set(c % 2 for c in v)) == 1]
bad = selfmirror = 0
for v in sites:
    if v[3] not in (-1, 0, 1): continue
    nb = [tuple(v[k] + u[k] for k in range(4)) for u in u2]
    for i, a in enumerate(nb):
        for b in nb[i+1:]:
            if tuple(b[k] - a[k] for k in range(4)) in u2:
                tri = [v, a, b]; zs = sorted(t[3] for t in tri)
                if zs[0] < 0 < zs[2]:
                    lo = [t for t in tri if t[3] == -1]; hi = [t for t in tri if t[3] == 1]
                    if zs == [-1, 0, 1] and lo[0][:3] == hi[0][:3]: selfmirror += 1
                    else: bad += 1
def scalar_hankel(p, m, ts, nq=1024):
    ks = (np.arange(nq) + 0.5)*(4*np.pi/nq)
    k = np.concatenate([np.broadcast_to(p, (nq, 3)), ks[:, None]], 1)
    Gk = 1.0/(m**2 + (1/3)*np.sum(1 - np.cos(k @ U24.T), 1))
    Hm = np.array([[np.sum(np.exp(1j*ks*(t + u))*Gk)/nq for u in ts] for t in ts])
    e = np.linalg.eigvalsh(0.5*(Hm + Hm.conj().T)); return e[0]/e[-1]
GRID = [tuple(-np.pi + 2*np.pi*j/8 for j in js) for js in product(range(8), repeat=3)]
w_sc = min(scalar_hankel(np.array(p), 0.3, [0.5*i for i in range(1, 9)]) for p in GRID)
check("P2", bad == 0 and selfmirror > 0 and w_sc > -1e-12,
      f"crossing triangles: {selfmirror} self-mirrored (-1/2, 0, 1/2), {bad} others; scalar Hankel min/max = {w_sc:+.1e}")

# ---------------- P3: the branch-point cubic and M0* ----------------
y, M0s = sp.symbols('y M0', positive=True)
ch = lambda a: (y**(2*a) + y**(-2*a))/2           # cosh(a omega) with y = exp(omega/2)
sh = lambda a: (y**(2*a) - y**(-2*a))/2
W = -M0s + sp.Rational(1, 6)*sum(1 - ch(sp.nsimplify(u[3])) for u in UNITS)
s4 = sp.Rational(1, 6)*sum(sp.nsimplify(u[3])*sp.I*sh(sp.nsimplify(u[3])) for u in UNITS)
xx = (y + 1/y)/2; Mt = sp.Rational(3, 2)*M0s
f = 4*xx**3 + (3 + 2*Mt)*xx**2 + (8*Mt - 36)*xx + (Mt - 5)**2 + 4
ident = sp.simplify(sp.expand(sp.Rational(9, 4)*(W**2 + s4**2) - f)) == 0
def cubic_min(M0):
    Mt_ = 1.5*M0; xs = (-(3 + 2*Mt_) + np.sqrt((3 + 2*Mt_)**2 - 12*(8*Mt_ - 36)))/12.0
    return 4*xs**3 + (3 + 2*Mt_)*xs**2 + (8*Mt_ - 36)*xs + (Mt_ - 5)**2 + 4, xs
lo_, hi_ = 0.50, 0.65
for _ in range(80):
    mid = 0.5*(lo_ + hi_)
    if cubic_min(mid)[0] < 0: lo_ = mid
    else: hi_ = mid
M0STAR = 0.5*(lo_ + hi_); xs_star = cubic_min(M0STAR)[1]
check("P3", ident and abs(M0STAR - 0.58852587) < 1e-8 and xs_star > 1,
      f"(9/4)H_W^2 = f(x) identically: {ident}; M0* = {M0STAR:.9f}, double root at x = {xs_star:.6f} > 1")

# ---------------- overlap in closed form ----------------
def overlap_coeffs(p, ks, M0, m, units=U24, lam=6.0):
    k = np.concatenate([np.broadcast_to(p, (len(ks), 3)), ks[:, None]], 1)
    d = k @ units.T
    Wv = -M0 + (1/lam)*np.sum(1 - np.cos(d), 1); sv = (np.sin(d) @ units)/lam
    rho = np.sqrt(Wv**2 + np.sum(sv**2, 1)); c = (1 - m/(2*M0))*M0
    a = c*(1 + Wv/rho) + m; b = c*sv/rho[:, None]; den = a**2 + np.sum(b**2, 1)
    return a/den, b/den[:, None]                     # G = (a - i b.gamma)/den
def G_of(a, b): return a*I4 - 1j*sum(b[mu]*GAM[mu] for mu in range(4))
def free_hankel(p, M0, m, ts, nq=2048):
    ks = (np.arange(nq) + 0.5)*(4*np.pi/nq)
    Av, Bv = overlap_coeffs(np.array(p, float), ks, M0, m)
    taus = sorted(set(round(t + u, 6) for t in ts for u in ts)); ph = np.exp(1j*np.outer(taus, ks))/nq
    FA, FB = ph @ Av, ph @ Bv; blk = {tau: g4 @ G_of(FA[i], FB[i]) for i, tau in enumerate(taus)}
    n = len(ts); R = np.zeros((4*n, 4*n), complex)
    for i, t in enumerate(ts):
        for j, u in enumerate(ts): R[4*i:4*i+4, 4*j:4*j+4] = blk[round(t + u, 6)]
    e = np.linalg.eigvalsh(0.5*(R + R.conj().T)); return np.max(np.abs(R - R.conj().T)), e[0], e[-1]

# ---------------- P4: the D4-axis overlap at p* ----------------
def D_ov_matrix(k, units, lam, M0, m):
    dots = units @ k
    Dw = (-M0 + (1/lam)*np.sum(1 - np.cos(dots)))*I4 + 1j*sum(((np.sin(dots) @ units)[mu]/lam)*GAM[mu] for mu in range(4))
    ev, V = np.linalg.eigh(g5 @ Dw); Do = M0*(I4 + g5 @ ((V*np.sign(ev)[None, :]) @ V.conj().T))
    return (1 - m/(2*M0))*Do + m*I4
pstar = np.array([np.pi/2]*3); nq4 = 256; ks4 = (np.arange(nq4) + 0.5)*(2*np.pi/nq4); ok4 = []
for m in (0.2, 0.0):
    Gp = np.array([np.linalg.inv(D_ov_matrix(np.append(pstar, k), ROOTS, 12.0, 1.0, m)) for k in ks4])
    Gm = np.array([np.linalg.inv(D_ov_matrix(np.append(-pstar, k), ROOTS, 12.0, 1.0, m)) for k in ks4])
    tr = max(abs(np.trace(g4 @ G)) for G in Gp); R8 = np.zeros((8, 8), complex)
    for i, t in enumerate((1, 2)):
        for j, u in enumerate((1, 2)):
            dt = t + u; ph = np.exp(1j*ks4*dt)
            Gl = 0.5*(np.tensordot(ph, Gp, axes=([0], [0])) + ((-1)**dt)*np.tensordot(ph, Gm, axes=([0], [0])))/nq4
            R8[4*i:4*i+4, 4*j:4*j+4] = g4 @ Gl
    e = np.linalg.eigvalsh(0.5*(R8 + R8.conj().T)); ok4.append((tr < 1e-13 and e[0] < -1e-4, tr, e[0], e[-1]))
check("P4", all(o[0] for o in ok4),
      "; ".join(f"m={m}: max|tr g4 G|={o[1]:.1e}, eigs [{o[2]:+.3e}, {o[3]:+.3e}]" for m, o in zip((0.2, 0.0), ok4)))

# ---------------- P5, C1: free Hurwitz-unit overlap across the zone ----------------
rng = np.random.default_rng(163)
ZONE = GRID + [tuple(rng.uniform(-np.pi, np.pi, 3)) for _ in range(100)]
T_INT = [1.0, 2.0, 3.0, 4.0, 5.0]; T_ALL = [0.5*i for i in range(1, 9)]
worst, hmax, where = 1.0, 0.0, None
for M0 in (0.3, 0.5, 0.58):
    for m in (0.2, 0.01):
        for p in ZONE:
            for ts in (T_INT, T_ALL):
                h, lo, hi = free_hankel(p, M0, m, ts); hmax = max(hmax, h)
                if lo/hi < worst: worst, where = lo/hi, (M0, m, tuple(np.round(p, 3)), len(ts))
check("P5", worst >= -1e-12 and hmax < 1e-12,
      f"{len(ZONE)} momenta x 2 Hankels x 6 (M0, m): worst min/max = {worst:+.2e} at {where}; hermiticity {hmax:.1e}")
c1 = [free_hankel((0, 0, 0), M0, 0.01, T_ALL) for M0 in (0.59, 0.60)]
check("C1", all(lo/hi < -1e-6 for _, lo, hi in c1), "p = 0, M0 = 0.59, 0.60: min/max = " + ", ".join(f"{lo/hi:+.2e}" for _, lo, hi in c1))

# ---------------- P6: 40 digits ----------------
mp.mp.dps = 40
def mp_hankel(p, M0, m, ts, nq=1024):
    M0 = mp.mpf(M0); m = mp.mpf(m); c = (1 - m/(2*M0))*M0; j = mp.mpc(0, 1)
    units = [tuple(mp.mpf(int(round(2*x)))/2 for x in u) for u in UNITS]
    taus = sorted(set(t + u for t in ts for u in ts)); FA = {t: mp.mpc(0) for t in taus}; FB = {t: [mp.mpc(0)]*4 for t in taus}
    for n in range(nq):
        k4 = (n + mp.mpf(1)/2)*4*mp.pi/nq; k = list(p) + [k4]; Wv = -M0; sv = [mp.mpf(0)]*4
        for u in units:
            d = sum(k[i]*u[i] for i in range(4)); Wv += (1 - mp.cos(d))/6; sd = mp.sin(d)
            for i in range(4): sv[i] += u[i]*sd/6
        rho = mp.sqrt(Wv**2 + sum(x**2 for x in sv)); a = c*(1 + Wv/rho) + m; b = [c*x/rho for x in sv]
        den = a**2 + sum(x**2 for x in b)
        for t in taus:
            e = mp.expjpi(k4*t/mp.pi)/nq; FA[t] += e*a/den; FB[t] = [FB[t][i] + e*b[i]/den for i in range(4)]
    g4m = mp.matrix(g4.real.tolist()); gm = [mp.matrix([[mp.mpc(z.real, z.imag) for z in row] for row in G.tolist()]) for G in GAM]
    nt = len(ts); R = mp.zeros(4*nt, 4*nt)
    for x_, t in enumerate(ts):
        for y_, u in enumerate(ts):
            G = FA[t + u]*mp.eye(4)
            for i in range(4): G -= j*FB[t + u][i]*gm[i]
            B = g4m*G
            for a_ in range(4):
                for b_ in range(4): R[4*x_ + a_, 4*y_ + b_] = B[a_, b_]
    ev = sorted(mp.eighe((R + R.H)/2, eigvals_only=True)); return ev[0], ev[-1]
T_MP = [mp.mpf(i)/2 for i in range(1, 9)]
lo6, hi6 = mp_hankel((mp.pi, mp.pi, mp.pi), 0.58, 0.01, T_MP)
loc, hic = mp_hankel((0, 0, 0), 0.59, 0.01, T_MP)
check("P6", lo6 > 0 and loc < 0, f"(pi,pi,pi), M0 = 0.58: min = {mp.nstr(lo6, 5)} (max {mp.nstr(hi6, 5)}); p = 0, M0 = 0.59: min = {mp.nstr(loc, 5)}")

# ---------------- position space: tori and backgrounds ----------------
def rand_su2(rg, st):
    a = rg.normal(size=3)*st; n = np.linalg.norm(a)
    return I2.copy() if n < 1e-14 else np.cos(n)*I2 + 1j*np.sin(n)*(a[0]*s1 + a[1]*s2 + a[2]*s3)/n
def reflected_form(G, pos, mr, transpose=True):
    G4c = np.kron(g4, I2); R = np.zeros((8*len(pos), 8*len(pos)), complex)
    for a, ma in enumerate(mr):
        for b, pb in enumerate(pos):
            if transpose: R[8*b:8*b+8, 8*a:8*a+8] = -(G[8*pb:8*pb+8, 8*ma:8*ma+8] @ G4c)
            else:         R[8*a:8*a+8, 8*b:8*b+8] = -(G4c @ G[8*pb:8*pb+8, 8*ma:8*ma+8])
    e = np.linalg.eigvalsh(0.5*(R + R.conj().T)); return np.max(np.abs(R - R.conj().T)), e[0], e[-1]
def overlap_from(Dw, Ns, M0, m):
    G5 = np.kron(np.eye(Ns), np.kron(g5, I2)); ev, V = np.linalg.eigh(G5 @ Dw)
    Do = M0*(np.eye(8*Ns) + G5 @ ((V*np.sign(ev)[None, :]) @ V.conj().T))
    return np.linalg.inv((1 - m/(2*M0))*Do + m*np.eye(8*Ns))
def hurwitz(L, M0, m, gs, seed=42, kind="overlap", transpose=True):
    L3 = L[3]; st = [v for v in product(*(range(2*x) for x in L)) if len(set(c % 2 for c in v)) == 1]
    Ns = len(st); idx = {v: i for i, v in enumerate(st)}; us = [tuple(int(round(2*c)) for c in u) for u in UNITS]
    mir = lambda v: (v[0], v[1], v[2], (-v[3]) % (2*L3)); rg = np.random.default_rng(seed); UL = {}
    for v in st:
        for u in us:
            if (v, u) in UL: continue
            vn = tuple((v[k] + u[k]) % (2*L[k]) for k in range(4)); mv, mu = mir(v), (u[0], u[1], u[2], -u[3]); mvn = mir(vn)
            Ux = I2.copy() if (abs(u[3]) == 2 and v[3] in (1, 2*L3 - 1, L3 - 1, L3 + 1)) else rand_su2(rg, gs)
            UL[(v, u)] = Ux; UL[(vn, tuple(-c for c in u))] = Ux.conj().T; UL[(mv, mu)] = Ux; UL[(mvn, tuple(-c for c in mu))] = Ux.conj().T
    Dw = np.zeros((8*Ns, 8*Ns), complex)
    for i, v in enumerate(st):
        Dw[8*i:8*i+8, 8*i:8*i+8] += ((-M0 if kind == "overlap" else m) + 4.0)*np.eye(8)
        for u in us:
            ap = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= 2*L3) else 1.0
            jj = idx[tuple((v[k] + u[k]) % (2*L[k]) for k in range(4))]
            Dw[8*i:8*i+8, 8*jj:8*jj+8] += ap*np.kron(-(1/6)*I4 + (1/6)*sum((u[mu]/2)*GAM[mu] for mu in range(4)), UL[(v, u)])
    G = overlap_from(Dw, Ns, M0, m) if kind == "overlap" else np.linalg.inv(Dw)
    pos = [i for i, v in enumerate(st) if 1 <= v[3] <= L3 - 1]; mr = [idx[mir(st[i])] for i in pos]
    return reflected_form(G, pos, mr, transpose)
def hypercubic_wilson(L, m, gs, seed=42, transpose=True):
    L3 = L[3]; st = list(product(*(range(x) for x in L))); Ns = len(st); idx = {v: i for i, v in enumerate(st)}
    axes = [tuple(sg_ if k == mu else 0 for k in range(4)) for mu in range(4) for sg_ in (-1, 1)]
    mir = lambda v: (v[0], v[1], v[2], (L3 - 1 - v[3]) % L3); rg = np.random.default_rng(seed); UL = {}
    for v in st:
        for u in axes:
            if (v, u) in UL: continue
            vn = tuple((v[k] + u[k]) % L[k] for k in range(4)); mv, mu_ = mir(v), (u[0], u[1], u[2], -u[3]); mvn = mir(vn)
            cr = abs(u[3]) == 1 and ((v[3] == 0 and u[3] == -1) or (v[3] == L3 - 1 and u[3] == 1)
                                     or (v[3] == L3//2 - 1 and u[3] == 1) or (v[3] == L3//2 and u[3] == -1))
            Ux = I2.copy() if cr else rand_su2(rg, gs)
            UL[(v, u)] = Ux; UL[(vn, tuple(-c for c in u))] = Ux.conj().T; UL[(mv, mu_)] = Ux; UL[(mvn, tuple(-c for c in mu_))] = Ux.conj().T
    Dw = np.zeros((8*Ns, 8*Ns), complex)
    for i, v in enumerate(st):
        Dw[8*i:8*i+8, 8*i:8*i+8] += (4.0 + m)*np.eye(8)
        for u in axes:
            ap = -1.0 if (v[3] + u[3] < 0 or v[3] + u[3] >= L3) else 1.0
            jj = idx[tuple((v[k] + u[k]) % L[k] for k in range(4))]
            Dw[8*i:8*i+8, 8*jj:8*jj+8] += ap*np.kron(-0.5*I4 + 0.5*sum(u[mu]*GAM[mu] for mu in range(4)), UL[(v, u)])
    G = np.linalg.inv(Dw); pos = [i for i, v in enumerate(st) if 0 <= v[3] < L3//2]; mr = [idx[mir(st[i])] for i in pos]
    return reflected_form(G, pos, mr, transpose)

h7, lo7, hi7 = hurwitz((2, 2, 2, 6), 0.45, 0.2, 0.0)
check("P7", h7 < 1e-13 and lo7 > 0 and abs(lo7 - 6.061e-6) < 2e-9,
      f"L = (2,2,2,6), free: min = {lo7:+.4e}, max = {hi7:.6f}, hermiticity {h7:.1e}")

hw, low, hiw = hypercubic_wilson((3, 3, 3, 4), 0.2, 0.6)
bg = [hurwitz((2, 2, 2, 6), 0.45, 0.2, 0.3, seed=s) for s in (42, 7, 2026)] + [hurwitz((2, 2, 2, 4), 0.45, 0.2, 0.6, seed=42)]
check("P8", low > -1e-13 and all(lo > 0 and h < 1e-13 for h, lo, _ in bg),
      f"(a) hypercubic Wilson r=1, g=0.6: min = {low:+.1e}; (b) Hurwitz-unit overlap: min = " + ", ".join(f"{lo:+.2e}" for _, lo, _ in bg))

_, loc2, _ = hypercubic_wilson((3, 3, 3, 4), 0.2, 0.05, transpose=False)
check("C2", loc2 < -1e-4, f"untransposed form, hypercubic Wilson r=1 at g=0.05: min = {loc2:+.3e} (the calibrated action fails it)")

_, low24, _ = hurwitz((2, 2, 2, 6), 0.45, 0.2, 0.0, kind="wilson")
_, lo9, _ = hurwitz((2, 2, 2, 6), 0.9, 0.2, 0.3, seed=42)
check("C3", low24 < -1e-4 and lo9 < -1e-5, f"24-unit Wilson free: min = {low24:+.3e}; overlap M0 = 0.9, g = 0.3: min = {lo9:+.3e}")

n_ok = sum(RESULTS)
print(f"SUMMARY: {n_ok}/{len(RESULTS)} PASS")
print("OVERALL:", "PASS" if n_ok == len(RESULTS) else "FAIL")
sys.exit(0 if n_ok == len(RESULTS) else 1)
