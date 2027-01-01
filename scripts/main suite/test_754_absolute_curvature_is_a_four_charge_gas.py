#!/usr/bin/env python3
"""test_754. Cell 36.5: absolute curvature x Liouville, strings, log-gas (derivation §114.11).

Written by Claude (Opus 5.6) as working note o57, 29 December 2026; run blind under python3 -I and brought into canon by
Claude (Opus 5.5) on Jay's go the same day. Fyodorov's random-determinant method (PRL 92, 240601, 2004) on Kac and Rice's
formula; the four-charge density is Mehta's; the peak count is Bardeen, Bond, Kaiser and Szalay's (1986).


A leaf r = a e^u whose log-radius u is a Gaussian field on S^3 with an SO(4)-invariant law, level n having variance c_n.
P1  det K dV = det(I + pp^T - H)/(1 + p^2)^2 dsigma, p = grad u, H = Hess u: exact, for any u (against an explicit embedding in E^4).
P2  H = tI + G: G a GOE matrix (beta = 1) of strength b = sum (n^2-1)(n^2-4)c_n/15, t an independent shift of variance b + s^2, s^2 = sum (n^2-1)c_n/3.
P3  without the absolute value the mean is 1 at every roughness: the degree 2 pi^2 is Gaussian integration by parts.
P4  with it, E|det(x - G)| is the density of a fourth charge at x: D(x) = (6/sqrt(pi))(x^2+1)e^{-x^2/4} + x(x^2-3)erf(x/2).
P5  simulated closed leaves against the formula, tilt included; and where the leaf is level, against the four charges alone.
P6  read from E^4, leaf = level set of |x|^2/2 - phi, phi homogeneous: the four charges are exact at every tilt; signed total 1.
P7  a shallow leaf folds only as exp(-1/(2(3b + s^2))): the cost of one principal curvature reaching zero.
P8  the vacuum's leaf at the wall: each direction is faced 0.0150 (Lambda a)^3 times; the constant is the peak count of a smooth field, 58/(3 sqrt3 sqrt(2 pi)).
C1  control: no roughness beyond a dilation and a translation (n = 1, 2): b = 0, no gas.   C2  control: beta = 2 (complex) charges miss.
C3  control: leaving out the shift's extra s^2 breaks the degree.
"""
import numpy as np, sympy as sp, math
from scipy.integrate import quad
from scipy.special import erf
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
rng = np.random.default_rng(29); I3 = np.eye(3); I4 = np.eye(4)
def harm2(n): A = rng.normal(size=(n, 4, 4)); A = (A + A.transpose(0, 2, 1))/2; return A - np.trace(A, axis1=1, axis2=2)[:, None, None]*I4/4
def harm3(n):
    T = rng.normal(size=(n, 4, 4, 4)); T = sum(np.transpose(T, (0,) + tuple(1 + i for i in p)) for p in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)])/6
    v = np.einsum('nijj->ni', T); return T - (np.einsum('ij,nk->nijk', I4, v) + np.einsum('ik,nj->nijk', I4, v) + np.einsum('jk,ni->nijk', I4, v))/6
def pH(x, E, A, T):                                                     # gradient and Hessian on S^3 from the ambient polynomial
    F1 = 2*np.einsum('nij,nj->ni', A, x) + 3*np.einsum('nijk,nj,nk->ni', T, x, x); F2 = 2*A + 6*np.einsum('nijk,nk->nij', T, x)
    return np.einsum('nia,ni->na', E, F1), np.einsum('nia,nij,njb->nab', E, F2, E) - np.einsum('ni,ni->n', x, F1)[:, None, None]*I3
def frames(x): return np.linalg.qr(np.concatenate([x[:, :, None], rng.normal(size=(len(x), 4, 3))], 2))[0][:, :, 1:]
def jac(p, H): return np.linalg.det(I3 + np.einsum('na,nb->nab', p, p) - H)/(1 + (p**2).sum(1))**2
def goe(b, n):
    G = np.zeros((n, 3, 3))
    for i in range(3): G[:, i, i] = rng.normal(0, (2*b)**.5, n)
    for i, j in ((0, 1), (0, 2), (1, 2)): G[:, i, j] = G[:, j, i] = rng.normal(0, b**.5, n)
    return G
def leaf(s2, b, n, extra=None): return jac(rng.normal(0, s2**.5, (n, 3)), goe(b, n) + rng.normal(0, (b + (s2 if extra is None else extra))**.5, n)[:, None, None]*I3)

# P1: X = e^u x near a point, curvature by central differences
A, T = .2*harm2(1), .15*harm3(1); x0 = rng.normal(size=4); x0 /= np.linalg.norm(x0); E = frames(x0[None])[0]; h = 2e-3
def X(z): y = x0 + E@np.array(z); y /= np.linalg.norm(y); return y*math.exp(y@A[0]@y + np.einsum('ijk,i,j,k', T[0], y, y, y))
def d(f, i, z): e = I3[i]*h; z = np.array(z, float); return (8*(f(z + e) - f(z - e)) - (f(z + 2*e) - f(z - 2*e)))/(12*h)
X1 = np.array([d(X, i, [0, 0, 0]) for i in range(3)]); X2 = np.array([[d(lambda z: d(X, i, z), j, [0, 0, 0]) for j in range(3)] for i in range(3)])
N = np.linalg.svd(X1)[2][3]; N *= np.sign(N@X([0, 0, 0])); lhs = np.linalg.det(-(X2@N))/np.sqrt(np.linalg.det(X1@X1.T))   # det K sqrt(det g), dsigma = 1 at x0
check("P1 det K dV = det(I + pp - H)/(1 + p^2)^2 dsigma on a generic leaf", abs(lhs/jac(*pH(x0[None], E[None], A, T))[0] - 1) < 1e-7, f"{lhs:.8f}")

n = 400000; x = rng.normal(size=(n, 4)); x /= np.linalg.norm(x, axis=1)[:, None]; E = frames(x); A, T = .12*harm2(n), .10*harm3(n)
c3, c4 = (np.einsum('nij,ni,nj->n', A, x, x)**2).mean(), (np.einsum('nijk,ni,nj,nk->n', T, x, x, x)**2).mean()
s2, b = (8*c3 + 15*c4)/3, (8*5*c3 + 15*12*c4)/15; p, H = pH(x, E, A, T)
got = [(p[:, 0]**2).mean(), (H[:, 0, 1]**2).mean(), (H[:, 0, 0]*H[:, 1, 1]).mean(), (H[:, 0, 0]**2).mean(), (p[:, 0]*H[:, 0, 1]).mean()]; want = [s2, b, b + s2, 3*b + s2, 0]
check("P2 slope s^2, off-diagonal b, cross b + s^2, diagonal 3b + s^2, slope and shape independent", np.allclose(got, want, atol=2.2e-3), str(np.round(got, 4)) + " against " + str(np.round(want, 4)))
b_ = lambda n: (n*n - 1)*(n*n - 4); check("C1 control: b has no part from the dilation or the translations", b_(1) == b_(2) == 0 and b_(3) == 40)
q = sp.symbols('q', positive=True)                                      # E over H of det(M - H) = det M + tr M (cross - offdiag^2) = (1 + q^2) + (3 + q^2)s^2; Stein: E[p.F] = s^2 E[div F], F = p/(1+p^2)
div = sp.simplify(sp.diff(q**3/(1 + q**2), q)/q**2); check("P3 div(p/(1 + p^2)) = (3 + p^2)/(1 + p^2)^2, so the signed mean is 1 at every roughness", sp.simplify(div - (3 + q**2)/(1 + q**2)**2) == 0)
dd = jac(p, H); check("P3 the same on simulated leaves", abs(dd.mean() - 1) < 4*dd.std()/n**.5, f"{dd.mean():.4f} +- {dd.std()/n**.5:.4f}")
bad = leaf(.3, .3, 2000000, extra=0.); check("C3 control: a shift of variance b alone gives the wrong degree", abs(bad.mean() - 1) > 20*bad.std()/2000000**.5, f"{bad.mean():.4f}")

y, t, X_ = sp.symbols('y t x', real=True); phi = lambda j, z: sp.hermite(j, z)*sp.exp(-z**2/2)/sp.sqrt(sp.sqrt(sp.pi)*2**j*sp.factorial(j))
R1 = sum(phi(j, y)**2 for j in range(4)) + sp.sqrt(2)*phi(3, y)*sp.integrate(phi(4, t), (t, 0, y))                    # Mehta: density of four beta = 1 charges
Dx = 6/sp.sqrt(sp.pi)*(X_**2 + 1)*sp.exp(-X_**2/4) + X_*(X_**2 - 3)*sp.erf(X_/2)
gap = [abs(sp.N((4*sp.exp(y**2/2)*R1).subs(y, v/sp.sqrt(2)) - Dx.subs(X_, v), 30)) for v in (0, sp.Rational(1, 2), 1, 2, 4)]
D = lambda z: 6/math.sqrt(math.pi)*(z*z + 1)*np.exp(-z*z/4) + z*(z*z - 3)*erf(z/2)
G = goe(1., 2000000); mc = [(abs(np.linalg.det(v*I3 - G)).mean(), abs(np.linalg.det(v*I3 - G)).std()/2000000**.5) for v in (0., 1., 2.5)]
check("P4 four charges give D(x) (exact), and D(x) is E|det(x - G)| (sampled)", max(gap) < 1e-25 and all(abs(m - D(v)) < 4*e for (m, e), v in zip(mc, (0., 1., 2.5))), [round(float(D(v)), 5) for v in (0., 1., 2.5)])
Zc = rng.normal(size=(1000000, 3, 3)) + 1j*rng.normal(size=(1000000, 3, 3)); Hc = (Zc + np.conj(Zc.transpose(0, 2, 1)))/2; g2 = abs(np.linalg.det(Hc - I3)).mean()  # same off-diagonal variance, complex
check("C2 control: complex (beta = 2) charges miss D(1)", abs(g2/D(1.) - 1) > .02, f"{g2:.3f} against {D(1.):.3f}")

L = lambda al, b: quad(lambda z: b**1.5*D(z/b**.5)*math.exp(-(z - 1)**2/(2*al))/math.sqrt(2*math.pi*al), 1 - 9*al**.5, 1 + 9*al**.5, points=[0, 1], limit=400, epsabs=1e-13)[0]
f = leaf(s2, b, 4000000); check("P5 absolute curvature of simulated closed leaves / 2 pi^2, against the formula", abs(abs(dd).mean() - abs(f).mean()) < 4*dd.std()/n**.5, f"{abs(dd).mean():.4f} +- {dd.std()/n**.5:.4f} against {abs(f).mean():.4f}")
lv = abs(np.linalg.det(I3 - H)); check("P5 where the leaf is level (slope and shape are independent): four charges, no tilt", abs(lv.mean() - L(b + s2, b)) < 4*lv.std()/n**.5, f"{lv.mean():.4f} +- {lv.std()/n**.5:.4f} against {L(b + s2, b):.4f}")

def E4(parts, absolute):                                                # phi with covariance sum v exp(-d^2/2l^2); leaf {|x|^2/2 - phi = 1/2}
    v = sum(p[0] for p in parts); s = sum(p[0]/p[1] for p in parts); mu = sum(p[0]/p[1]**2 for p in parts); var = mu - s*s/v
    def ring(r):
        ph = r*r/2 - .5; m = 1 + s*ph/v; w = math.exp(-ph*ph/(2*v))/math.sqrt(2*math.pi*v)*(1 - math.exp(-r*r/(2*s)))/r**2*r**3
        return w*(quad(lambda z: mu**1.5*D(z/mu**.5)*math.exp(-(z - m)**2/(2*var))/math.sqrt(2*math.pi*var), m - 9*var**.5, m + 9*var**.5, limit=200)[0] if absolute else m**3 + 3*m*(var - mu))
    return quad(ring, 1e-3, 2.5, points=[1.], limit=200)[0], s, mu, var
sg, s_, mu, var = E4([(.002, .12), (.001, .05)], False); ab = E4([(.002, .12), (.001, .05)], True)[0]
check("P6 from E^4: signed total 1, absolute total more", abs(sg - 1) < 1e-10 and ab > 1.05 and var > 0, f"{sg:.12f}, {ab:.4f}")
ex = [(bb, L(2*bb, bb) - 1 - 3*bb) for bb in (.02, .01, .007)]            # s^2 = b here, so the signed part is 1 + 3b and 3b + s^2 = 4b
sl = [(math.log(ex[i + 1][1]) - math.log(ex[i][1]))/(1/ex[i + 1][0] - 1/ex[i][0]) for i in (0, 1)]
check("P7 log of the excess falls as -1/(2(3b + s^2)), here -1/8b", all(e > 0 for _, e in ex) and abs(sl[1] + .125) < .012 and abs(sl[1] + .125) < abs(sl[0] + .125), [round(v, 4) for v in sl])

C = 58/(3*3**.5*math.sqrt(2*math.pi)); Cq = quad(lambda z: D(z)*math.exp(-z*z/2)/math.sqrt(2*math.pi), -20, 20)[0]
bbks = 2*((29 - 6*6**.5) + (29 + 6*6**.5))/(5**1.5*2*(2*math.pi)**2); Tl = quad(lambda r: 4*math.pi*r*r*math.exp(-1.5*r*r)*(1.5/math.pi)**1.5/(1 + r*r)**2, 0, 20)[0]
def wall(N): n_ = np.arange(1, N + 1.); c = 4*n_/N**4; return ((n_**2 - 1)*c).sum()/3, ((n_**2 - 1)*(n_**2 - 4)*c).sum()/15   # c_n = n/(4 pi^2 sigma a^4), Lambda^4 = 16 pi^2 sigma
k = C*(2/45)**1.5*Tl; sw, bw = wall(150); fw = leaf(sw, bw, 2000000)
check("P8 four charges reproduce the peak count of a smooth field", abs(Cq - C) < 1e-10 and abs(bbks*(5/3)**1.5*(2*math.pi)**1.5 - C) < 1e-12, f"{C:.6f}")
check("P8 at the wall s^2 -> 1/3, b -> (2/45)(Lambda a)^2, and each direction is faced 0.0150 (Lambda a)^3 times", abs(wall(4000)[0]*3 - 1) < 1e-3 and abs(wall(4000)[1]/4000**2*22.5 - 1) < 1e-3 and abs(abs(fw).mean()/150**3/k - 1) < .03, f"{k:.5f}; at Lambda a = 150, {abs(fw).mean()/150**3:.5f}")
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
