#!/usr/bin/env python3
"""
test_608 -- ONE LOGARITHM: THE BIHARMONIC PROPAGATOR OF FLAT R^4, RESTRICTED TO ITS ROUND S^3, A GREAT S^2 AND A GREAT
            CIRCLE, IS (IN DIFFERENT VARIABLES) A LOG-CORRELATED FIELD, DYSON'S CIRCULAR ENSEMBLE, FREE FERMIONS,
            VOICULESCU'S FREE ENTROPY AND HALDANE'S LOWEST LANDAU LEVEL ON THE HOPF BASE

For S4 (draft sections 2-5 and Appendix V).

Conventions. G(x) = -(1/8 pi^2) ln|x| on R^4. Unit S^3 in C^2 = R^4 with z = (u, v); Hopf map n = (2 Re(u conj v),
2 Im(u conj v), |u|^2 - |v|^2) onto the unit S^2. On a great circle, points e^{i theta}; chord |e^{i a} - e^{i b}|.
Normalised measures: d theta/2pi on the circle.

PRE-REGISTERED:
  P1 [exact] In R^4: Delta ln r = 2/r^2 and Delta(1/r^2) = 0 for r > 0; the flux of grad(1/r^2) through the sphere of
     radius r is -4 pi^2 (independent of r). Hence Delta^2(-(1/8 pi^2) ln r) = delta: G is the fundamental solution of
     Delta^2, as -(1/2 pi) ln r is of Delta in two dimensions.
  P2 [numeric] Restricted to a great S^2 (unit), -(1/8 pi^2) ln chord acts on degree-l spherical harmonics (l >= 1) by
     1/(4 pi l(l+1)) (Funk-Hecke, d Omega, l = 1..8, 1e-12): (1/4 pi) times the Green function of -Delta_{S^2}.
  P3 [numeric] Restricted to a great circle, -(1/8 pi^2) ln|e^{i a} - e^{i b}| acts on e^{i k theta} (measure d theta)
     by 1/(8 pi |k|), k = 1..8 (1e-12): the trace of the planar free field on the unit circle, up to the factor 1/(4 pi).
  P4 [numeric] beta = 2: for N = 5 random angles, prod_{j<k} |e^{i t_j} - e^{i t_k}|^2 = |det[e^{i m t_j}]_{m=0..N-1}|^2
     (1e-12): Dyson's Boltzmann weight is the squared Slater determinant of N free fermions on the circle. For N = 3, the
     normalised beta = 2 log-gas measure gives E|sum_j e^{i t_j}|^2 = 1 and E|sum_j e^{2 i t_j}|^2 = 2 (grid quadrature,
     1e-10), the values for the trace of a Haar-random unitary of size 3; and Haar sampling (scipy unitary_group,
     200000 samples) gives the same within 5 standard errors.
  P5 [numeric] For a density mu = (1 + sum a_k cos k theta)/(2 pi) on the circle, I[mu] = -iint ln|e^{ia} - e^{ib}| mu mu
     = sum a_k^2/(4k) (2D quadrature, 1e-10), so the biharmonic energy iint G mu mu = I/(8 pi^2) = -(1/8 pi^2) chi[mu],
     where chi[mu] = iint ln|z - w| d mu d mu is Voiculescu's free entropy of a measure on the circle; chi <= 0 with
     equality for the uniform (Haar) density only.
  P6 [exact + numeric] Hopf: (a) u^a v^(N-a) (a = 0..N) are harmonic on R^4 = C^2 (exact, N = 4) and of degree N, so
     they lie in the level n = N + 1 of S^3 with n states: Haldane's lowest Landau level with N flux quanta (2S + 1 = N + 1
     states); (b) det[u_j^a v_j^(N-a)] = +-prod_{j<k} (u_j v_k - u_k v_j) (N = 4, five random points on S^3, 1e-12);
     (c) |u_j v_k - u_k v_j|^2 = (1 - n_j . n_k)/2 (random pairs, 1e-14), so the filled level's |Slater|^2 is the
     beta = 2 two-dimensional Coulomb gas on the sphere.
  P7 [exact] The Hopf fibres' rigid rotation xi = (-x2, x1, -x4, x3) is a unit field on S^3, and its 1-form alpha
     satisfies alpha ^ d alpha = 2 vol_{S^3} with d alpha = 2 (dx1 ^ dx2 + dx3 ^ dx4): xi is a Beltrami field,
     curl xi = 2 xi, the vorticity of a rigid Clifford rotation, and d alpha is the Hopf connection's curvature, the
     uniform magnetic field of the Landau problem on the base.

Re-posed checks: none.
"""
import sys
import time
import itertools
import numpy as np
import sympy as sp
from scipy import integrate, special
from scipy.stats import unitary_group

T0 = time.time()
FAILURES = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ------------------------------------------------------------------------------------------------- P1
print("P1  [exact] Delta^2 (-(1/8pi^2) ln r) = delta in R^4")
r = sp.symbols("r", positive=True)
lap = lambda f: sp.diff(f, r, 2) + 3 * sp.diff(f, r) / r
ok1 = sp.simplify(lap(sp.log(r)) - 2 / r ** 2) == 0 and sp.simplify(lap(1 / r ** 2)) == 0
flux = sp.simplify(sp.diff(1 / r ** 2, r) * 2 * sp.pi ** 2 * r ** 3)
check("Delta ln r = 2/r^2; Delta r^-2 = 0; flux of grad r^-2 = -4 pi^2", ok1 and sp.simplify(flux + 4 * sp.pi ** 2) == 0,
      f"flux = {flux}")

# ------------------------------------------------------------------------------------------------- P2
print("P2  [numeric] restriction to a great S^2: (1/4pi) x Green function of -Delta_{S^2}")
dev2 = 0.0
for l in range(1, 9):
    f = lambda th: -np.log(2 * np.sin(th / 2)) / (8 * np.pi ** 2) * special.eval_legendre(l, np.cos(th)) * np.sin(th)
    val = 2 * np.pi * integrate.quad(f, 0, np.pi, limit=200, epsabs=1e-14, epsrel=1e-13)[0]
    dev2 = max(dev2, abs(val - 1 / (4 * np.pi * l * (l + 1))))
check("eigenvalue on degree l = 1/(4 pi l(l+1)), l = 1..8", dev2 < 1e-12, f"max dev {dev2:.1e}")

# ------------------------------------------------------------------------------------------------- P3
print("P3  [numeric] restriction to a great circle: 1/(8 pi |k|)")
dev3 = 0.0
for k in range(1, 9):
    f = lambda t: -np.log(2 * np.sin(t / 2)) / (8 * np.pi ** 2) * np.cos(k * t)
    val = 2 * integrate.quad(f, 0, np.pi, limit=400, epsabs=1e-14, epsrel=1e-13)[0]
    dev3 = max(dev3, abs(val - 1 / (8 * np.pi * k)))
check("eigenvalue on e^{ik theta} (measure d theta) = 1/(8 pi |k|), k = 1..8", dev3 < 1e-12, f"max dev {dev3:.1e}")

# ------------------------------------------------------------------------------------------------- P4
print("P4  [numeric] beta = 2: Vandermonde = |Slater|^2; the log-gas is the CUE")
rng = np.random.default_rng(608)
N = 5
t = rng.uniform(0, 2 * np.pi, N)
z = np.exp(1j * t)
vdm = np.prod([abs(z[j] - z[k]) ** 2 for j in range(N) for k in range(j + 1, N)])
sl = abs(np.linalg.det(np.array([[zz ** m for m in range(N)] for zz in z]))) ** 2
check("prod |e^{it_j} - e^{it_k}|^2 = |det e^{i m t_j}|^2 (N = 5)", abs(vdm - sl) < 1e-12 * max(1, vdm), f"{vdm:.12f} vs {sl:.12f}")
# N = 3 quadrature of the beta = 2 measure
M = 96
g = 2 * np.pi * np.arange(M) / M
T1, T2, T3 = np.meshgrid(g, g, g, indexing="ij")
Z = [np.exp(1j * T) for T in (T1, T2, T3)]
w = (np.abs(Z[0] - Z[1]) * np.abs(Z[0] - Z[2]) * np.abs(Z[1] - Z[2])) ** 2
w = w / w.sum()
m1 = float(np.sum(w * np.abs(Z[0] + Z[1] + Z[2]) ** 2))
m2 = float(np.sum(w * np.abs(Z[0] ** 2 + Z[1] ** 2 + Z[2] ** 2) ** 2))
ok_q = abs(m1 - 1) < 1e-10 and abs(m2 - 2) < 1e-10
U = unitary_group.rvs(3, size=200000, random_state=7)
tr1 = np.abs(np.trace(U, axis1=1, axis2=2)) ** 2
tr2 = np.abs(np.trace(U @ U, axis1=1, axis2=2)) ** 2
se1, se2 = tr1.std() / np.sqrt(len(tr1)), tr2.std() / np.sqrt(len(tr2))
ok_h = abs(tr1.mean() - m1) < 5 * se1 and abs(tr2.mean() - m2) < 5 * se2
check("N = 3 log-gas: E|sum e^{it}|^2 = 1, E|sum e^{2it}|^2 = 2; Haar unitaries agree", ok_q and ok_h,
      f"gas {m1:.12f}, {m2:.12f}; Haar {tr1.mean():.4f} +- {se1:.4f}, {tr2.mean():.4f} +- {se2:.4f}")

# ------------------------------------------------------------------------------------------------- P5
print("P5  [numeric] the log energy of a density on the circle is minus Voiculescu's free entropy")
ak = {1: 0.4, 2: -0.25, 3: 0.15}
mu = lambda th: (1 + sum(a * np.cos(k * th) for k, a in ak.items())) / (2 * np.pi)
# I[mu] = -iint ln|e^{ia}-e^{ib}| mu(a) mu(b) da db; use the convolution form with the 1D kernel (exact Fourier sum
# avoided): integrate over the difference variable with the log singularity handled by quad
def I_of(mu_):
    Mg = 2048
    a_ = 2 * np.pi * (np.arange(Mg) + 0.5) / Mg
    mua = mu_(a_)
    # autocorrelation c(s) = int mu(a) mu(a+s) da, computed spectrally (mu is a trigonometric polynomial)
    cs = lambda s: np.sum(mua * mu_(a_ + s)) * 2 * np.pi / Mg
    f = lambda s: -np.log(2 * np.sin(s / 2)) * cs(s)
    return integrate.quad(f, 0, 2 * np.pi, limit=400, points=[np.pi], epsabs=1e-13, epsrel=1e-12)[0]


Ival = I_of(mu)
Ipred = sum(a * a / (4 * k) for k, a in ak.items())
Iunif = I_of(lambda th: np.full_like(th, 1 / (2 * np.pi)))
check("I[mu] = sum a_k^2/(4k) > 0; I[uniform] = 0 (so chi = -I <= 0, = 0 only for Haar)",
      abs(Ival - Ipred) < 1e-10 and abs(Iunif) < 1e-10, f"I = {Ival:.12f}, predicted {Ipred:.12f}, uniform {Iunif:.1e}")

# ------------------------------------------------------------------------------------------------- P6
print("P6  [exact + numeric] Hopf: holomorphic harmonics, the filled level's Slater determinant, the plasma on S^2")
x1, x2, x3, x4 = sp.symbols("x1:5", real=True)
uu, vv = x1 + sp.I * x2, x3 + sp.I * x4
Nf = 4
lap4 = lambda f: sum(sp.diff(f, xx, 2) for xx in (x1, x2, x3, x4))
ok_harm = all(sp.expand(lap4(uu ** a * vv ** (Nf - a))) == 0 for a in range(Nf + 1))
pts = rng.normal(size=(Nf + 1, 4))
pts /= np.linalg.norm(pts, axis=1, keepdims=True)
U_ = pts[:, 0] + 1j * pts[:, 1]
V_ = pts[:, 2] + 1j * pts[:, 3]
D = np.linalg.det(np.array([[U_[j] ** a * V_[j] ** (Nf - a) for a in range(Nf + 1)] for j in range(Nf + 1)]))
P = np.prod([U_[j] * V_[k] - U_[k] * V_[j] for j in range(Nf + 1) for k in range(j + 1, Nf + 1)])
ok_det = abs(abs(D) - abs(P)) < 1e-12 * max(1, abs(P))
hopf = lambda u_, v_: np.array([2 * (u_ * np.conj(v_)).real, 2 * (u_ * np.conj(v_)).imag, abs(u_) ** 2 - abs(v_) ** 2])
devp = 0.0
for _ in range(50):
    q = rng.normal(size=(2, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    a_, b_ = q[0, 0] + 1j * q[0, 1], q[0, 2] + 1j * q[0, 3]
    c_, d_ = q[1, 0] + 1j * q[1, 1], q[1, 2] + 1j * q[1, 3]
    devp = max(devp, abs(abs(a_ * d_ - c_ * b_) ** 2 - (1 - hopf(a_, b_) @ hopf(c_, d_)) / 2))
check("(a) u^a v^(N-a) harmonic on R^4, N + 1 states (N = 4)", ok_harm)
check("(b) det[u^a v^(N-a)] = +-prod (u_j v_k - u_k v_j)", ok_det, f"|det| = {abs(D):.12f}, |prod| = {abs(P):.12f}")
check("(c) |u_j v_k - u_k v_j|^2 = (1 - n_j.n_k)/2", devp < 1e-14, f"max dev {devp:.1e}")

# ------------------------------------------------------------------------------------------------- P7
print("P7  [exact] the Hopf rotation is a Beltrami field: alpha ^ d alpha = 2 vol_{S^3}")
X = (x1, x2, x3, x4)
alpha = [-x2, x1, -x4, x3]                         # components of alpha = xi_flat
# d alpha components (i<j): d_i alpha_j - d_j alpha_i
dA = {(i, j): sp.diff(alpha[j], X[i]) - sp.diff(alpha[i], X[j]) for i in range(4) for j in range(i + 1, 4)}
ok_dA = dA[(0, 1)] == 2 and dA[(2, 3)] == 2 and all(v == 0 for k_, v in dA.items() if k_ not in ((0, 1), (2, 3)))


def wedge_1_2(a1, b2):
    # (a ^ b)_{ijk} for a 1-form a and 2-form b given by components b[(p,q)] with p<q
    out = {}
    for (i, j, k) in itertools.combinations(range(4), 3):
        out[(i, j, k)] = a1[i] * b2.get((j, k), 0) - a1[j] * b2.get((i, k), 0) + a1[k] * b2.get((i, j), 0)
    return out


ada = wedge_1_2(alpha, dA)
# vol_{S^3} = iota_x (dx1 dx2 dx3 dx4): components on (i,j,k) = sign * x_l, l the missing index
vol = {}
for (i, j, k) in itertools.combinations(range(4), 3):
    l_ = [m for m in range(4) if m not in (i, j, k)][0]
    perm = [l_, i, j, k]
    sgn = sp.combinatorics.Permutation(perm).signature()
    vol[(i, j, k)] = sgn * X[l_]
ok_ada = all(sp.expand(ada[c_] - 2 * vol[c_]) == 0 for c_ in vol)
unit = sp.expand(sum(a * a for a in alpha) - (x1 ** 2 + x2 ** 2 + x3 ** 2 + x4 ** 2)) == 0
check("d alpha = 2(dx1^dx2 + dx3^dx4); alpha ^ d alpha = 2 vol; |xi| = 1 on S^3", ok_dA and ok_ada and unit)

print(f"run time {time.time() - T0:.1f} s")
if FAILURES:
    print("test_608: FAILURES:", FAILURES)
    sys.exit(1)
print("test_608: ALL PASS")
