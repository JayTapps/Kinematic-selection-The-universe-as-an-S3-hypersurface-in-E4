#!/usr/bin/env python3
"""test_799: the matrix sweep checked (Opus 5.6's o75a, promoted for canon items 94-96 on 1 January 2027).

o75a: independent checks of AI Studio's matrix sweep (30 December), and what it opens.
Run with python3 -I. Nothing here uses the sweep's own script."""
import itertools
import numpy as np, sympy as sp
from fractions import Fraction as Fr
R = []
def check(name, ok, info=""):
    R.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + " | " + info)

# quaternions, X = (x0,x1,x2,x3) = x0 + x1 i + x2 j + x3 k
def qm(a, b):
    a0,a1,a2,a3 = [a[...,i] for i in range(4)]; b0,b1,b2,b3 = [b[...,i] for i in range(4)]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0], -1)
def qc(a): return a*np.array([1,-1,-1,-1.])

# ---- P1: the one 6 pi, on spectra with multiplicities, any wall ------------------------------------------------
# round S^3: -Lap has k^2 = n^2-1, multiplicity n^2. Smooth wall w(k/L). E_zp = (1/2) sum k w.
# Subtract the volume term; the next term must be (1/2) * 2 Res_{1/2} * L^2 M1, Res_{1/2} = int R/(48 pi^2).
import mpmath as mp
mp.mp.dps = 30
V, intR = 2*mp.pi**2, 6*2*mp.pi**2
res = intR/(48*mp.pi**2)
out = []
for nm, w, M1, M3 in [("gauss", lambda x: mp.e**(-x*x), mp.mpf(1)/2, mp.mpf(1)/2),
                      ("exp(-x^4)", lambda x: mp.e**(-x**4), mp.gamma(mp.mpf(1)/2)/4, mp.mpf(1)/4)]:
    L = mp.mpf(300)
    s = mp.fsum(mp.mpf(n)**2*mp.sqrt(n*n-1)*w(mp.sqrt(n*n-1)/L) for n in range(2, int(8*L)))/2
    curv = s - V*L**4*M3/(4*mp.pi**2)
    out.append((nm, float(curv/(res*L**2*M1))))
check("P1a the curvature term of the zero-point sum is Res_{1/2} x (wall's first moment) x Lambda^2",
      all(abs(r-1) < 2e-4 for _, r in out), str(out))
# E = int R/(8 pi G) is twice the action's int R/(16 pi G); so E = 2 M1 L^2 Res, and = L^2 Res for M1 = 1/2.
G = lambda M1: 3*mp.pi/M1            # G L^2 from matching 1/(16 pi G) int R
lhs = [(6*mp.pi/G(M))/(2*M) for M in (mp.mpf(1)/2, mp.mpf(1)/6, mp.mpf(1))]
d = sp.symbols('d', positive=True)
check("P1b (6 pi/G) Res = 2 M1 L^2 Res for every wall: the heat term's 6 pi is wall-blind, G L^2 = 3 pi/M1 is not; one 6 pi at M1 = 1/2",
      all(abs(x-1) < 1e-20 for x in lhs) and sp.solve(sp.Eq(2/(d-1), 1), d) == [3], "sharp wall: 2/(d-1) = 1 only at d = 3")

# ---- P2: row 72, an uneven slip on a round leaf ----------------------------------------------------------------
eta, x1, x2, s = sp.symbols('eta x1 x2 s', real=True)
W = sp.Function('W')(eta)
# threads X = e^s exp(s W(eta) xi) x, xi: both phases turn together (Hopf)
X = [sp.exp(s)*sp.cos(eta)*sp.cos(x1+s*W), sp.exp(s)*sp.cos(eta)*sp.sin(x1+s*W),
     sp.exp(s)*sp.sin(eta)*sp.cos(x2+s*W), sp.exp(s)*sp.sin(eta)*sp.sin(x2+s*W)]
dot = lambda a, b: sp.simplify(sum(sp.diff(q, a)*sp.diff(q, b) for q in X).subs(s, 0).doit())
gss = dot(s, s); A = [sp.simplify(dot(s, c)/gss) for c in (eta, x1, x2)]
f = W/(1+W**2)
al = [0, sp.cos(eta)**2, sp.sin(eta)**2]
okA = all(sp.simplify(A[i]-f*al[i]) == 0 for i in range(3))
dA = lambda A: (sp.diff(A[2], x1)-sp.diff(A[1], x2), sp.diff(A[0], x2)-sp.diff(A[2], eta), sp.diff(A[1], eta)-sp.diff(A[0], x1))
hel = lambda A: sp.simplify(sum(a*b for a, b in zip(A, dA(A))))
c0, c1 = sp.symbols('c0 c1', real=True)
H = sp.simplify(sp.integrate(sp.expand_trig(sp.expand(hel([(c0+c1*sp.cos(2*eta))*a for a in al]))), (eta, 0, sp.pi/2))*4*sp.pi**2)
okH = sp.simplify(H**2-(4*sp.pi**2*(c0**2+c1**2/3))**2) == 0
check("P2a an uneven slip W(x) leaves the leaf round and gives A = W/(1+W^2) alpha at each point", okA and gss == 1+W**2, f"A = {A}")
check("P2b its helicity is 4 pi^2 (c0^2 + c1^2/3) for A = (c0 + c1 cos 2eta) alpha: continuous, not quantized", okH, str(sp.factor(H)))
ws = np.linspace(-50, 50, 200001); fm = np.max(np.abs(ws/(1+ws**2)))
check("P2c |W/(1+W^2)| <= 1/2, so along the Hopf circles the helicity is at most pi^2, a quarter of a unit (C: the sweep's c0 = 1 is past the bound)",
      abs(fm-0.5) < 1e-6 and not (1.0 <= fm), f"max f = {fm:.6f}, max helicity/4pi^2 = {fm**2:.4f}")

# ---- P3: the leaf's own frame does quantize, a third from each direction ---------------------------------------
# bumpy closed leaf, no symmetry: r(x) = 1 + polynomial. nu: leaf -> S^3. A+ = 2 nu^* theta (gauge with A- = 0).
rng = np.random.default_rng(7)
def leaf(pt, amp, C2, C3):
    u = pt/np.linalg.norm(pt, axis=-1, keepdims=True)
    r = 1+amp*(np.einsum('...i,ij,...j', u, C2, u)+np.einsum('...i,...j,...k,ijk', u, u, u, C3))
    return u*r[..., None]
def coords(e, a, b): return np.stack([np.cos(e)*np.cos(a), np.cos(e)*np.sin(a), np.sin(e)*np.cos(b), np.sin(e)*np.sin(b)], -1)
def normal(e, a, b, *P):
    h = 1e-3; F = lambda *q: leaf(coords(*q), *P)
    D = lambda i: (lambda dp: (8*(F(*(q+dp[k]*h for k, q in enumerate((e,a,b))))-F(*(q-dp[k]*h for k, q in enumerate((e,a,b)))))
                 -(F(*(q+2*dp[k]*h for k, q in enumerate((e,a,b))))-F(*(q-2*dp[k]*h for k, q in enumerate((e,a,b))))))/(12*h))([int(j == i) for j in range(3)])
    T = np.stack([D(0), D(1), D(2)], -2)
    n = np.stack([(-1)**m*np.linalg.det(T[..., [j for j in range(4) if j != m]]) for m in range(4)], -1)
    n /= np.linalg.norm(n, axis=-1, keepdims=True)
    return n*np.sign(np.sum(n*F(e, a, b), -1, keepdims=True))
def shares(P, N=(40, 48, 48)):
    xg, wg = np.polynomial.legendre.leggauss(N[0]); e = (xg+1)*np.pi/4; we = wg*np.pi/4
    a = np.arange(N[1])*2*np.pi/N[1]; b = np.arange(N[2])*2*np.pi/N[2]
    E, Aa, B = np.meshgrid(e, a, b, indexing='ij'); w = we[:, None, None]*(2*np.pi/N[1])*(2*np.pi/N[2])
    h = 2e-3; q = [E, Aa, B]
    th = lambda q: None
    def frame(q):          # A+^a_i = 2 (nu^-1 d_i nu)_a
        n = normal(*q, *P); o = []
        for i in range(3):
            up = [x+(h if k == i else 0) for k, x in enumerate(q)]; dn = [x-(h if k == i else 0) for k, x in enumerate(q)]
            u2 = [x+(2*h if k == i else 0) for k, x in enumerate(q)]; d2 = [x-(2*h if k == i else 0) for k, x in enumerate(q)]
            dnu = (8*(normal(*up, *P)-normal(*dn, *P))-(normal(*u2, *P)-normal(*d2, *P)))/(12*h)
            o.append(2*qm(qc(n), dnu)[..., 1:])
        return np.stack(o, -1)        # [..., a, i]
    F0 = frame(q); dF = []
    H = 4e-3
    for i in range(3):
        s1 = lambda c: frame([x+(c*H if k == i else 0) for k, x in enumerate(q)])
        dF.append((8*(s1(1)-s1(-1))-(s1(2)-s1(-2)))/(12*H))
    dF = np.stack(dF, -1)             # [..., a, i, j] = d_j A_i
    curl = np.stack([dF[..., 2, 1]-dF[..., 1, 2], dF[..., 0, 2]-dF[..., 2, 0], dF[..., 1, 0]-dF[..., 0, 1]], -1)
    dens = np.sum(F0*curl, -1)        # pointwise A^a ^ dA^a for each a
    tot = np.array([np.sum(w*dens[..., c]) for c in range(3)])
    spread = np.max(np.abs(dens-dens.mean(-1, keepdims=True)))/np.max(np.abs(dens))
    return tot, spread, dens
C2 = rng.normal(size=(4, 4)); C2 = (C2+C2.T)/2; C3 = rng.normal(size=(4, 4, 4))/3
unit = 48*np.pi**2
def ratio(d, N=(40, 48, 48)):   # Gauss-map Jacobian over the round one, sign included
    xg, _ = np.polynomial.legendre.leggauss(N[0]); e = (xg+1)*np.pi/4
    return d[..., 0]/(-8*np.cos(e)*np.sin(e))[:, None, None]
t0, sp0, _ = shares((0.0, C2, C3), (16, 16, 16)); t1, sp1, d1 = shares((0.13, C2, C3), (56, 64, 64))
sg = np.sign(t0[0]); r1 = ratio(d1, (56, 64, 64))*np.sign(ratio(shares((0.0, C2, C3), (8, 8, 8))[2], (8, 8, 8)).mean())
check("P3a round leaf: each of the three directions carries a third of the degree", np.allclose(sg*t0/unit, 1/3, atol=1e-6), str(sg*t0/unit))
check("P3b bumpy, folded leaf with no symmetry: still a third each, and equal at every point",
      np.allclose(sg*t1/unit, 1/3, atol=2e-4) and sp1 < 1e-4 and r1.min() < 0,
      f"shares {np.round(sg*t1/unit,6)}, largest pointwise difference {sp1:.1e}; the Gauss map's Jacobian runs from {r1.min():.2f} to {r1.max():.2f} of the round one")
xg_, wg_ = np.polynomial.legendre.leggauss(40); e_ = (xg_+1)*np.pi/4
f_ = 1+0.3*np.cos(2*e_)          # one leg times an uneven factor: no longer a leg of a flat frame
c1v = 8*4*np.pi**2*np.sum(wg_*np.pi/4*np.cos(e_)*np.sin(e_)*f_**2)/unit
check("C1 the same leg times an uneven factor is not a leg of a flat frame, and its share is not a third", abs(c1v-1/3) > 5e-3, f"{c1v:.4f}")

# ---- P4: the lattice's three spinors and o74's three modes -----------------------------------------------------
U = [tuple(Fr(sg_) if i == j else Fr(0) for j in range(4)) for i in range(4) for sg_ in (1, -1)]
U += [tuple(Fr(x, 2) for x in t) for t in itertools.product((1, -1), repeat=4)]
qmF = lambda a, b: (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
                    a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
Q8 = set(U[:8]); om = (Fr(1, 2),)*4; c1s = {qmF(om, q) for q in Q8}
z = np.exp(2j*np.pi/3); cls = lambda g: 0 if g in Q8 else (1 if g in c1s else 2)
half = lambda g: 2*float(g[0]); one = lambda g: 4*float(g[0])**2-1
m = [round((sum(half(g)*one(g)*np.conj(half(g)*z**(k*cls(g))) for g in U)/24).real, 9) for k in range(3)]
homo = all((cls(qmF(a, b))-cls(a)-cls(b)) % 3 == 0 for a in U for b in U)
check("P4a spin 1/2 times o74's three modes (a spin-1 triplet) is each of the lattice's three spinors once: 2 x 3 = 2 + 2' + 2''", homo and m == [1, 1, 1], str([int(q) for q in m]))
# the three modes 1, z, z^2 under a third of a turn; and the cycle i->j->k of the leaf's three directions
P = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]]); ev = np.sort_complex(np.round(np.linalg.eigvals(P), 9))
tri = np.sort_complex(np.round(np.array([1, z, z*z]), 9))
check("P4b a third of a turn gives 1, z, z^2 the phases 0, 1/3, 2/3; so does cycling the leaf's three directions", np.allclose(ev, tri), str(ev))

# ---- P5: 17.11 / 17.6: what bounds the strain ------------------------------------------------------------------
sig, et_ = 1.0, 0.1
lam = 1e3; p = 1e4
K = np.diag([sig+p-2*et_*lam, sig+p+et_*lam, sig+p+et_*lam])
check("C2 the stiffness alone does not bound the strain: a stretching flow at strain 1000 with high pressure has K > 0", np.linalg.eigvalsh(K).min() > 0 and lam > sig/(2*et_), f"min K = {np.linalg.eigvalsh(K).min():.1f}")
# walled field: sup|dv| <= sqrt(sum_{k<L} k^2/V) ||v||: check on a torus with modes below L, and the bound is met by the best packet
Lb, L = 2*np.pi, 6
ks = np.array([k for k in itertools.product(range(-L, L+1), repeat=3) if 0 < np.dot(k, k) <= L*L], float)
bound = np.sqrt((ks[:, 0]**2).sum()/Lb**3)
worst = 0
for _ in range(400):
    a = rng.normal(size=len(ks))+1j*rng.normal(size=len(ks)); a /= np.sqrt((abs(a)**2).sum()*Lb**3)
    worst = max(worst, abs((1j*ks[:, 0]*a).sum()))
opt = ks[:, 0]*(-1j); opt = opt/np.sqrt((abs(opt)**2).sum()*Lb**3); best = abs((1j*ks[:, 0]*opt).sum())
check("P5 the wall does: with no wavenumber above Lambda the strain is at most a fixed multiple of the energy's root, viscous or not",
      worst < bound and abs(best/bound-1) < 1e-9, f"random {worst:.3f} < bound {bound:.3f} = best packet {best:.3f}")

# ---- P6: 25.12, is the horizon an extremal cut? ----------------------------------------------------------------
def horizon_H(a, w, x):
    a = np.array(a, float); w = np.array(w, float)/np.linalg.norm(w)
    nu = lambda y: (y/a**2)/np.linalg.norm(y/a**2)
    F = lambda y: np.sum((y/a)**2); Gf = lambda y: nu(y)@w
    def m_(y):
        h = 1e-5; g = np.array([(Gf(y+h*e)-Gf(y-h*e))/(2*h) for e in np.eye(4)]); n = nu(y); g -= (g@n)*n; return g/np.linalg.norm(g)
    n, mm = nu(x), m_(x); h = 1e-4
    J = np.array([(m_(x+h*e)-m_(x-h*e))/(2*h) for e in np.eye(4)]).T
    Pj = np.eye(4)-np.outer(n, n)
    return np.trace(Pj@J@Pj)
xg = np.array([0.2, -0.8, 0, 4*np.sqrt(0.8)])
h1 = horizon_H([1, 2, 3, 4], [1, 1, 0, 0], xg)
x2_ = np.array([0, 2*0.6, 0, 4*0.8]); h2 = horizon_H([1, 2, 3, 4], [1, 0, 0, 0], x2_); h3 = horizon_H([1, 1, 1, 1], [1, 1, 0, 0], np.array([.5, -.5, .5, .5]))
check("P6 the horizon is an extremal surface of the leaf on a round leaf and along an axis, and not in general", abs(abs(h1)-0.3426) < 1e-3 and abs(h2) < 1e-4 and abs(h3) < 1e-4,
      f"tilted {h1:.4f}, axis {h2:.1e}, round {h3:.1e}")

# ---- P7: 31.12, the distortion in nats uses the stretch quantum's own spread ------------------------------------
n = sp.symbols('n', positive=True)
F2h = n**2*(n**2-1)**2/2                                  # |F|^2 per |h|^2 (canon 88.x, P3^2/2)
var = n**2*(n**2-1)**sp.Rational(3, 2)                    # <|F_n|^2> a^2/8 pi G at rest (cell 31.6)
D = sp.simplify(F2h/(2*var))                              # relative entropy of a displacement, times 8 pi G/a^2
sweep = sp.simplify(F2h/(n*(n**2-1)))
check("P7 31.12: |F|^2 = 8(n^2-1)|d2J| holds; in nats the canon spread gives D ~ sqrt(n^2-1), a frequency, where the sweep's P3^-1 gives n(n^2-1)/2",
      sp.simplify(F2h/(n**2*(n**2-1)/16)-8*(n**2-1)) == 0 and sp.simplify(D-sp.sqrt(n**2-1)/4) == 0 and sp.simplify(sweep-n*(n**2-1)/2) == 0, f"D = {D}, sweep = {sp.factor(sweep)}")

# ---- P8: 29.10 Minkowski's identities on the bumpy support function; 37.12 QFI ----------------------------------
h_ = lambda u: 1+0.03*(np.einsum('...i,ij,...j', u, C2, u))
def Lmat(u):               # L = Hess h + h on S^3 for h = 1 + q(u): use the 1-homogeneous extension's Hessian
    H1 = lambda y: np.linalg.norm(y)*h_(y/np.linalg.norm(y))
    k = 1e-3; Hs = np.array([[(H1(u+k*(a+b))-H1(u+k*(a-b))-H1(u-k*(a-b))+H1(u-k*(a+b)))/(4*k*k) for b in np.eye(4)] for a in np.eye(4)])
    return Hs
xq, wq = np.polynomial.legendre.leggauss(10); e = (xq+1)*np.pi/4; we = wq*np.pi/4*np.cos(e)*np.sin(e); ph = np.arange(12)*np.pi/6
S = np.zeros(8)
for ei, w0 in zip(e, we):
    for a_ in ph:
        for b_ in ph:
            u = coords(ei, a_, b_); lam_ = np.linalg.eigvalsh(Lmat(u)); i0 = np.argmin(abs(lam_)); lam_ = np.delete(lam_, i0)
            s1_, s2_, s3_ = lam_.sum(), lam_[0]*lam_[1]+lam_[0]*lam_[2]+lam_[1]*lam_[2], lam_.prod(); hh = h_(u); w_ = w0*(np.pi/6)**2
            S += w_*np.array([3*s3_, hh*s2_, s2_, hh*s1_, s1_, 3*hh, 0, 0])
check("P8 29.10: 3W0 = int h s2, W1 = int h s1, W2 = 3 int h (Minkowski's identities; the sweep states them, its script does not test them)",
      np.allclose(S[0], S[1], rtol=1e-4) and np.allclose(S[2], S[3], rtol=1e-4) and np.allclose(S[4], S[5], rtol=1e-4), str(np.round(S[:6], 4)))
print(f"\n{sum(R)}/{len(R)} passed")
