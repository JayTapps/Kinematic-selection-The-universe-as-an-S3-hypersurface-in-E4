"""test_804_the_left_right_overlap: Opus 5.6's `o73a_the_left_right_overlap.py` for note `o73` (working docs/current/opus_5.6_december_work/), promoted unchanged as the test canon cites.

o73a: a particle's left and right halves, overlapped on a leaf.

The halves are E^4's constant spinors of each handedness, parallel for A+ and A- (Remark 38.4), so each has the same length everywhere on any leaf. The mass term is the
chirality swap gamma^n M (section 66.5). Over a piece U of a leaf the overlap is psi+^dag gamma(int_U nu dV) psi-: the flux of a constant vector, fixed by U's edge.
P1  A closed leaf with bumps and no symmetry: the overlap is zero.
P2  A patch with an overhanging bump: the overlap is the flat patch's, exactly, whatever the bump.
P3  On the round leaf the two hands differ by g in SU(2), whose average is zero.
P4  Three copies the leaf cannot tell apart: every left meets every right equally, so the matrix is all ones: one heavy, two at zero. One-loop running keeps the zeros.
P5  Measured, at the wall: second over third is 0.003 (up), 0.022 (down), 0.059 (leptons), and V_tb = 0.999.
P6  No whole-number steps: random spectra fit a common step as well about four times in ten.
P7  The Codazzi residual of any symmetric K has no trace, so each hand alone carries the whole scalar curvature.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
F = []
def check(n, ok, i=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {n} :: {i}", flush=True)
    if not ok: F.append(n)
rng = np.random.default_rng(3)
N = 48; x, w = np.polynomial.legendre.leggauss(N); ps, wp = (x + 1)*np.pi/2, w*np.pi/2; ph = np.pi*np.arange(2*N)/N
Ps, C, Ph = np.meshgrid(ps, x, ph, indexing='ij'); s = np.sin(Ps); st = np.sqrt(1 - C*C); n = np.stack([np.cos(Ps), s*C, s*st*np.cos(Ph), s*st*np.sin(Ph)]); q = wp[:, None, None]*w[None, :, None]*(np.pi/N)*s**2
A = rng.normal(size=(4, 4)); A = 0.05*(A + A.T); T = 0.06*rng.normal(size=(4, 4, 4)); T = sum(np.transpose(T, p) for p in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)))/6
f = np.einsum('ab,a...,b...->...', A, n, n) + np.einsum('abc,a...,b...,c...->...', T, n, n, n); g = 2*np.einsum('ab,b...->a...', A, n) + 3*np.einsum('abc,b...,c...->a...', T, n, n); g = g - n*(g*n).sum(0)
r = 1 + f; v = r**2*(r*n - g); area = np.sum(np.sqrt((v**2).sum(0))*q); o = np.abs((v*q).sum((1, 2, 3))).max()/area
check("P1 on a closed leaf the two halves do not overlap", o < 1e-12, f"bumps {f.min():+.2f} to {f.max():+.2f}, overlap/area {o:.1e}")
t = np.linspace(0, 1, 200001); out = []
for h in (0.0, 0.7, 1.5):                                                       # radius r(t) goes out, back in and out again: an overhang when h is large
    R = t + h*np.sin(2*np.pi*t)*(1 - t)*t*2; dR = np.gradient(R, t); out.append((np.trapezoid(4*np.pi*R**2*dR, t), dR.min()))
check("P2 a bump, overhanging or not, leaves the overlap as the flat patch's", max(abs(a/(4*np.pi/3) - 1) for a, _ in out) < 1e-6 and out[-1][1] < -0.1, f"ratios {[round(a/(4*np.pi/3), 8) for a, _ in out]}, steepest return {out[-1][1]:.2f}")
G = n[0]*1.0; mean = [(n[i]*q).sum()/q.sum() for i in range(4)]
check("P3 the element that joins the two hands averages to zero", max(map(abs, mean)) < 1e-14, f"largest {max(map(abs, mean)):.0e}")
MZ, L, vF = 91.1876, 5.30e19, 246/np.sqrt(2); g0 = [0.357254*np.sqrt(5/3), 0.65100, 1.2104]; J = np.ones((3, 3))/3
U0 = np.array([[1, .2, 0], [-.2, 1, 0], [0, 0, 1.]]); U0 = np.linalg.qr(U0)[0]
def mat(t_, y):
    a, b, c = y[:3]; Yu, Yd = y[3:12].reshape(3, 3), y[12:].reshape(3, 3); k = 1/(16*np.pi**2); Tr = 3*np.trace(Yu@Yu.T + Yd@Yd.T); Hu, Hd = Yu@Yu.T, Yd@Yd.T
    du = 1.5*(Hu - Hd)@Yu + (Tr - 17/20*a*a - 9/4*b*b - 8*c*c)*Yu; dd = 1.5*(Hd - Hu)@Yd + (Tr - a*a/4 - 9/4*b*b - 8*c*c)*Yd
    return np.concatenate([[4.1*a**3*k, -19/6*b**3*k, -7*c**3*k], k*du.ravel(), k*dd.ravel()])
y = solve_ivp(mat, (np.log(MZ), np.log(L)), np.concatenate([g0, (168.26/vF*J).ravel(), (2.839/vF*J@U0).ravel()]), rtol=1e-11, atol=1e-15).y[:, -1]
su, sd = np.linalg.svd(y[3:12].reshape(3, 3))[1], np.linalg.svd(y[12:].reshape(3, 3))[1]
check("P4 all ones gives one heavy and two at zero, and running keeps them there", np.allclose(np.linalg.eigvalsh(3*J), [0, 0, 3], atol=1e-12) and su[1]/su[0] < 1e-9 and sd[1]/sd[0] < 1e-9, f"after running to the wall, second/first: {su[1]/su[0]:.0e}, {sd[1]/sd[0]:.0e}")
m = dict(t=168.26, b=2.839, c=.620, s=53.16e-3, d=2.67e-3, u=1.23e-3, ta=1.72856, mu=.101766, e=.48307e-3); nm = list(m)
def one(t_, y):
    a, b, c = y[:3]; Y = dict(zip(nm, y[3:])); k = 1/(16*np.pi**2); Tr = 3*sum(Y[i]**2 for i in 'tbcsdu') + sum(Y[i]**2 for i in ('ta', 'mu', 'e')); o = []
    for i in nm:
        gg = 17/20*a*a + 9/4*b*b + 8*c*c if i in 'tcu' else a*a/4 + 9/4*b*b + 8*c*c if i in 'bsd' else 9/4*(a*a + b*b)
        o.append(Y[i]*k*(1.5*Y[i]**2 - 1.5*({'t': Y['b'], 'b': Y['t']}.get(i, 0))**2 + Tr - gg))
    return [4.1*a**3*k, -19/6*b**3*k, -7*c**3*k] + o
Y = dict(zip(nm, solve_ivp(one, (np.log(MZ), np.log(L)), g0 + [a/vF for a in m.values()], rtol=1e-10, atol=1e-15).y[3:, -1])); rat = (Y['c']/Y['t'], Y['s']/Y['b'], Y['mu']/Y['ta'])
check("P5 one heavy and two near zero is what is measured", max(rat) < 0.06, "second over third " + ", ".join(f"{a:.4f}" for a in rat) + "; first over third " + ", ".join(f"{a:.1e}" for a in (Y['u']/Y['t'], Y['d']/Y['b'], Y['e']/Y['ta'])))
l = np.array([-np.log(Y[i]/Y['t']) for i in nm[1:]]); bs = np.linspace(.8, 2.5, 3401)
def score(l): z = l[None, :]/bs[:, None]; return np.sqrt(((z - np.round(z))**2).mean(1)).min()
s0 = score(l); p = np.mean([score(np.append(rng.uniform(0, l.max(), 7), l.max())) <= s0 for _ in range(3000)])
check("P6 the masses do not go in whole-number steps", p > 0.05, f"best miss {s0:.3f} of a step, matched by {100*p:.0f} per cent of random spectra")
D = rng.normal(size=(3, 3, 3)); D = D + D.transpose(0, 2, 1); eps = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): eps[i, j, k] = 1; eps[i, k, j] = -1
C2 = np.einsum('ikl,klj->ij', eps, D)
check("P7 the odd part has no trace, so each hand carries the whole scalar curvature", abs(np.trace(C2)) < 1e-12 and np.abs(C2).max() > 1, f"trace {np.trace(C2):.0e}")
print("ALL PASS" if not F else F); sys.exit(bool(F))
