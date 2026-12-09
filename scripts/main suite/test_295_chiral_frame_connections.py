#!/usr/bin/env python3
"""
test_295 -- REALIZABILITY IS FLATNESS OF BOTH CHIRAL FRAME CONNECTIONS

Write-up: KS_extensions_writeup_oct26.md, G6 (and B7, §4b, Remark 4b.3a).

SETTING [E4]. On a leaf with orthonormal frame (e1, e2, e3) and normal n, build the so(4)
connection Omega from the leaf's own Levi-Civita connection omega_ij (computed intrinsically,
from the metric alone) and the shape operator, Omega_{n j} = K_kj theta^k. so(4) splits into two
commuting real su(2)'s, the self-dual and anti-self-dual parts: A+ and A-, schematically
Gamma +- K. The leaf used is the radial graph r = 1 + chi-dependent bump over S^3, which is not
umbilic.

PRE-REGISTERED:
  P0 [E4] so(4) = su(2)+ (+) su(2)-: the self-dual and anti-self-dual antisymmetric matrices each
          close and commute with each other. Both halves are real: the split is Euclidean.
  P1 [E4] with the leaf's true K, F = dOmega + Omega^Omega vanishes: its leaf block is Gauss's
          residual and its normal block Codazzi's. Both chiral curvatures F+ and F- vanish.
  P2 [E4] the chiral halves are independent connections: [A+, A-] = 0 and F(A+-) is exactly the
          (anti-)self-dual part of F, for any K.
  P3 [E4] a non-realizable pair fails: lambda K (lambda = 1.3) breaks Gauss (leaf block != 0,
          normal block = 0); a non-Codazzi K breaks Codazzi (normal block != 0). Either way both
          chiral curvatures are non-zero.
  P4 [E4/OS] the reflection n -> -n flips K and swaps the halves: Omega -> R Omega R with
          R = diag(1,1,1,-1), the self-dual part of R Omega R is R (anti-self-dual part of Omega) R,
          and the reflected leaf is realizable too (F = 0). The branch Z2 and chirality
          conjugation are one swap.
  P5 [E4] the realizability operator is the chiral curvature (Gemini, 15 October). For a metric
          that is not realizable, with det M > 0, K~ = sqrt(det M) M^-1 (M = -G) solves Gauss
          identically: the even part of the chiral curvature vanishes, F(A+) = -F(A-), and the
          odd part is Cod(K~) computed independently by covariant derivatives, non-zero. So
          F(g) = Cod(K~) = (F(A+) - F(A-))/2, and a leaf is realizable exactly when it vanishes.
"""
import sys
import itertools
import sympy as sp
import mpmath as mp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)


def star(F):
    return sp.Matrix(4, 4, lambda a, b: sum(sp.LeviCivita(a, b, c, d) * F[c, d] for c in range(4) for d in range(4)) / 2)


def sd(F):
    return (F + star(F)) / 2


def asd(F):
    return (F - star(F)) / 2


# ---------------------------------------------------------------- P0
basis = []
for a, b in itertools.combinations(range(4), 2):
    E = sp.zeros(4, 4)
    E[a, b], E[b, a] = 1, -1
    basis.append(E)
SD = [sd(E) for E in basis]
ASD = [asd(E) for E in basis]
commute = all((P * Q - Q * P) == sp.zeros(4, 4) for P in SD for Q in ASD)
rk = lambda Ms: sp.Matrix([list(M) for M in Ms]).rank()
close_sd = all(rk(SD + [P * Q - Q * P]) == rk(SD) for P in SD for Q in SD)
close_asd = all(rk(ASD + [P * Q - Q * P]) == rk(ASD) for P in ASD for Q in ASD)
check("P0 [E4] su(2)+ and su(2)- each close, have dimension 3, commute, and are real",
      commute and close_sd and close_asd and rk(SD) == 3 and rk(ASD) == 3)

# ---------------------------------------------------------------- the leaf
chi, th, ph = sp.symbols('chi theta phi', positive=True)
q = [chi, th, ph]
r = 1 + sp.Rational(1, 10) * sp.cos(2 * chi) + sp.Rational(1, 25) * sp.cos(chi)
u = sp.Matrix([sp.cos(chi), sp.sin(chi) * sp.cos(th), sp.sin(chi) * sp.sin(th) * sp.cos(ph), sp.sin(chi) * sp.sin(th) * sp.sin(ph)])
X = r * u
Xd = [X.diff(v) for v in q]
g = sp.Matrix(3, 3, lambda i, j: Xd[i].dot(Xd[j]))
offdiag = [sp.simplify(g[i, j]) for i in range(3) for j in range(3) if i != j]
assert all(o == 0 for o in offdiag)
g = sp.diag(*[sp.simplify(g[i, i]) for i in range(3)])
rp = sp.diff(r, chi)
N = (r * u - rp * u.diff(chi)) / sp.sqrt(r ** 2 + rp ** 2)
h = [sp.sqrt(g[i, i]) for i in range(3)]
II = sp.Matrix(3, 3, lambda i, j: X.diff(q[i], q[j]).dot(N))
Ktrue = sp.Matrix(3, 3, lambda i, j: II[i, j] / (h[i] * h[j]))

gi = g.inv()
Gam = [[[sum(gi[a, e] * (g[e, b].diff(q[c]) + g[e, c].diff(q[b]) - g[b, c].diff(q[e])) for e in range(3)) / 2
         for c in range(3)] for b in range(3)] for a in range(3)]
Efr = [[(1 / h[i] if mu == i else 0) for mu in range(3)] for i in range(3)]


def nab(k, j):
    return [sum(Efr[k][mu] * (sp.diff(Efr[j][nu], q[mu]) + sum(Gam[nu][mu][lam] * Efr[j][lam] for lam in range(3)))
                for mu in range(3)) for nu in range(3)]


omega = [[[sum(g[nu, nu] * nab(k, j)[nu] * Efr[i][nu] for nu in range(3)) for k in range(3)] for j in range(3)] for i in range(3)]


def Omega(K):
    Om = []
    for mu in range(3):
        M = sp.zeros(4, 4)
        for i in range(3):
            for j in range(3):
                M[i, j] = omega[i][j][mu] * h[mu]
            M[3, i] = K[mu, i] * h[mu]
            M[i, 3] = -M[3, i]
        Om.append(M)
    return Om


def curv(Om):
    return {(m, n): Om[n].diff(q[m]) - Om[m].diff(q[n]) + Om[m] * Om[n] - Om[n] * Om[m] for m, n in ((0, 1), (0, 2), (1, 2))}


TOL = 1e-12   # sample points are double precision
pts = [{chi: 0.7, th: 1.1, ph: 0.4}, {chi: 1.9, th: 0.6, ph: 2.2}, {chi: 2.5, th: 2.0, ph: 5.0}]


def num(M, p):
    return sp.Matrix(M.shape[0], M.shape[1], lambda a, b: sp.N(M[a, b].subs(p), 25))


def blocks(F, p):
    Fn = num(F, p)
    leaf = max(abs(Fn[i, j]) for i in range(3) for j in range(3))
    norm = max(abs(Fn[i, 3]) for i in range(3))
    return leaf, norm, Fn


def maxabs(M):
    return max(abs(x) for x in M)


# ---------------------------------------------------------------- P1
Om = Omega(Ktrue)
F = curv(Om)
res = [blocks(Fmn, p) for Fmn in F.values() for p in pts]
check("P1 [E4] true K: F = 0 (Gauss and Codazzi both hold)", max(max(rr[0], rr[1]) for rr in res) < TOL,
      f"max |F| = {float(max(max(rr[0], rr[1]) for rr in res)):.1e}")
check("P1 [E4] both chiral curvatures F+ and F- vanish",
      max(max(maxabs(sd(rr[2])), maxabs(asd(rr[2]))) for rr in res) < TOL)

# ---------------------------------------------------------------- P2
lam = sp.Rational(13, 10)
OmL = Omega(lam * Ktrue)
Ap = [sd(M) for M in OmL]
Am = [asd(M) for M in OmL]
comm = max(maxabs(num(Ap[m] * Am[n] - Am[n] * Ap[m], pts[0])) for m in range(3) for n in range(3))
FL = curv(OmL)
FAp, FAm = curv(Ap), curv(Am)
split = max(max(maxabs(num(FAp[k] - sd(FL[k]), p)), maxabs(num(FAm[k] - asd(FL[k]), p))) for k in FL for p in pts[:2])
check("P2 [E4] [A+, A-] = 0 and F(A+) = (F)+, F(A-) = (F)-: two independent connections",
      comm < TOL and split < TOL, f"commutator {float(comm):.1e}, split {float(split):.1e}")

# ---------------------------------------------------------------- P3
resL = [blocks(FL[k], p) for k in FL for p in pts]
check("P3 [E4] lambda K: Gauss fails (leaf block != 0), Codazzi holds (normal block = 0)",
      max(rr[0] for rr in resL) > 1e-2 and max(rr[1] for rr in resL) < TOL,
      f"leaf {float(max(rr[0] for rr in resL)):.3f}, normal {float(max(rr[1] for rr in resL)):.1e}")
check("P3 [E4] lambda K: both chiral curvatures are non-zero",
      min(max(maxabs(sd(rr[2])) for rr in resL), max(maxabs(asd(rr[2])) for rr in resL)) > 1e-2)
Kbad = Ktrue + sp.diag(0, 0, sp.Rational(1, 20) * sp.cos(chi))
Fb = curv(Omega(Kbad))
resB = [blocks(Fb[k], p) for k in Fb for p in pts]
check("P3 [E4] non-Codazzi K: the normal block (Codazzi) is non-zero, and so are F+ and F-",
      max(rr[1] for rr in resB) > 1e-3 and min(max(maxabs(sd(rr[2])) for rr in resB), max(maxabs(asd(rr[2])) for rr in resB)) > 1e-3,
      f"normal {float(max(rr[1] for rr in resB)):.4f}")

# ---------------------------------------------------------------- P4
R = sp.diag(1, 1, 1, -1)
OmR = Omega(-Ktrue)
same = max(maxabs(num(OmR[m] - R * Om[m] * R, pts[1])) for m in range(3))
swap = max(maxabs(num(sd(OmR[m]) - R * asd(Om[m]) * R, pts[1])) for m in range(3))
FR = curv(OmR)
flatR = max(max(blocks(FR[k], p)[0], blocks(FR[k], p)[1]) for k in FR for p in pts[:2])
check("P4 [E4/OS] n -> -n: Omega -> R Omega R, its self-dual part is R (Omega-) R, and the reflected leaf is flat",
      same < TOL and swap < TOL and flatR < TOL, f"{float(same):.1e}, {float(swap):.1e}, {float(flatR):.1e}")

# ---------------------------------------------------------------- P5
mp.mp.dps = 40
dl = sp.Rational(1, 10)
g5 = sp.diag(1, sp.sin(chi) ** 2 * (1 + dl * sp.cos(th) * sp.sin(chi)), sp.sin(chi) ** 2 * sp.sin(th) ** 2)
gi5 = g5.inv()
G5c = [[[sum(gi5[a, e] * (g5[e, b].diff(q[c]) + g5[e, c].diff(q[b]) - g5[b, c].diff(q[e])) for e in range(3)) / 2
         for c in range(3)] for b in range(3)] for a in range(3)]
Ric = sp.zeros(3, 3)
for s_ in range(3):
    for n_ in range(3):
        Ric[s_, n_] = sum(sp.diff(G5c[m_][n_][s_], q[m_]) - sp.diff(G5c[m_][m_][s_], q[n_])
                          + sum(G5c[m_][m_][l_] * G5c[l_][n_][s_] - G5c[m_][n_][l_] * G5c[l_][m_][s_] for l_ in range(3))
                          for m_ in range(3))
Rs = sum(gi5[i, j] * Ric[i, j] for i in range(3) for j in range(3))
Ein = Ric - Rs * g5 / 2
h5 = [sp.sqrt(g5[i, i]) for i in range(3)]
Mfr = sp.Matrix(3, 3, lambda a, b: -Ein[a, b] / (h5[a] * h5[b]))
E5 = [[(1 / h5[i] if mu == i else 0) for mu in range(3)] for i in range(3)]


def nab5(k, j):
    return [sum(E5[k][mu] * (sp.diff(E5[j][nu], q[mu]) + sum(G5c[nu][mu][lam] * E5[j][lam] for lam in range(3)))
                for mu in range(3)) for nu in range(3)]


om5 = [[[sum(g5[nu, nu] * nab5(k, j)[nu] * E5[i][nu] for nu in range(3)) for k in range(3)] for j in range(3)] for i in range(3)]
fM = sp.lambdify(q, Mfr, 'mpmath')
fom = sp.lambdify(q, [[[om5[i][j][k] for k in range(3)] for j in range(3)] for i in range(3)], 'mpmath')
fh = sp.lambdify(q, h5, 'mpmath')
fG = sp.lambdify(q, G5c, 'mpmath')


def Ktil(x):
    M = mp.matrix(fM(*x))
    return mp.sqrt(mp.det(M)) * M ** -1


def Om5(mu, x):
    K = Ktil(x)
    om, hh = fom(*x), fh(*x)
    O = mp.zeros(4, 4)
    for i in range(3):
        for j in range(3):
            O[i, j] = om[i][j][mu] * hh[mu]
        O[3, i] = K[mu, i] * hh[mu]
        O[i, 3] = -O[3, i]
    return O


def dOm(mu, nu, x):          # d/dq_nu of Omega_mu
    return mp.matrix([[mp.diff(lambda s: Om5(mu, [x[k] if k != nu else s for k in range(3)])[a, b], x[nu])
                      for b in range(4)] for a in range(4)])


def Kcoord(x):               # K~ as a coordinate (0,2) tensor
    K, hh = Ktil(x), fh(*x)
    return mp.matrix([[K[a, b] * hh[a] * hh[b] for b in range(3)] for a in range(3)])


def cod(x):                  # Cod_{l m n} = nabla_l K_mn - nabla_m K_ln
    Gm = fG(*x)
    K = Kcoord(x)
    dK = [mp.matrix([[mp.diff(lambda s: Kcoord([x[k] if k != l else s for k in range(3)])[m, n], x[l]) for n in range(3)]
                     for m in range(3)]) for l in range(3)]
    nab = lambda l, m, n: dK[l][m, n] - sum(Gm[r][l][m] * K[r, n] + Gm[r][l][n] * K[m, r] for r in range(3))
    return {(l, m): [nab(l, m, n) - nab(m, l, n) for n in range(3)] for l, m in ((0, 1), (0, 2), (1, 2))}


xs = [mp.mpf('0.9'), mp.mpf('1.2'), mp.mpf('0.5')]
detM = mp.det(mp.matrix(fM(*xs)))
gauss_res, odd_vs_cod, odd_size, anti = 0, 0, 0, 0
C = cod(xs)
hh = fh(*xs)
for (m_, n_) in ((0, 1), (0, 2), (1, 2)):
    Fmn = dOm(n_, m_, xs) - dOm(m_, n_, xs) + Om5(m_, xs) * Om5(n_, xs) - Om5(n_, xs) * Om5(m_, xs)
    gauss_res = max(gauss_res, max(abs(Fmn[i, j]) for i in range(3) for j in range(3)))
    fp = [Fmn[(i + 1) % 3, (i + 2) % 3] + Fmn[i, 3] for i in range(3)]       # su(2)+ components
    fm = [Fmn[(i + 1) % 3, (i + 2) % 3] - Fmn[i, 3] for i in range(3)]       # su(2)- components
    anti = max(anti, max(abs(fp[i] + fm[i]) for i in range(3)))
    odd = [(fp[i] - fm[i]) / 2 for i in range(3)]                             # = F_{i n} = -F_{n i}, frame index i
    codfr = [C[(m_, n_)][j] / hh[j] for j in range(3)]                        # Cod in frame index j
    odd_vs_cod = max(odd_vs_cod, max(abs(-odd[j] - codfr[j]) for j in range(3)))
    odd_size = max(odd_size, max(abs(o) for o in odd))
check("P5 [E4] non-realizable metric with det M > 0: K~ solves Gauss (even part 0), so F(A+) = -F(A-)",
      detM > 0 and gauss_res < mp.mpf('1e-25') and anti < mp.mpf('1e-25'), f"det M = {mp.nstr(detM, 6)}, Gauss {mp.nstr(gauss_res, 3)}")
check("P5 [E4] the odd part is Cod(K~), computed independently, and is non-zero: F(g) = (F(A+) - F(A-))/2",
      odd_vs_cod < mp.mpf('1e-25') and odd_size > mp.mpf('1e-3'), f"|odd| = {mp.nstr(odd_size, 6)}, |odd - Cod| = {mp.nstr(odd_vs_cod, 3)}")

print(f"\ntest_295: {'ALL PASS' if not FAILURES else 'FAILED: ' + ', '.join(FAILURES)}")
sys.exit(1 if FAILURES else 0)
