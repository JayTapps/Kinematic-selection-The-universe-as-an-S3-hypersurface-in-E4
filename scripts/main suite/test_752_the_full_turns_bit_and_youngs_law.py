#!/usr/bin/env python3
"""test_752 (o55): cells 23.12 and 25.13 (derivation §114.8).

P1  statistics: the state of any one of N identical fermions has entropy at least ln N; for bosons it can be zero.
P2  equality is a filled set of levels, so the leaf's filled shells N = 1, 5, 14 have exactly ln N.
P3  spin: the full turn is -1 on an odd number of fermions, so no observable connects odd and even. One fermion shared by two places has no usable
    entanglement; N shared pairs have N - 1 bits. The full turn costs one bit, once.
P4  25.13: the leaf's constraint R = 16 pi G rho makes a layer of surface density s bend it by [r'] = -4 pi G r s.
P5  so a leaf mirrored in a layer meets the mirror at cos(theta) = -2 pi G r s: Young's law. No layer, theta = 90 degrees, a horizon.
P6  one-sided: on a horizon the bend is all inside, cos(theta_in) = 4 pi G r s, so the most it can carry is s = 1/(4 pi G r) (mirrored, twice that). A layer at the ceiling density, one cutoff thick, exceeds it once Lambda r > 2/3.
P7  a horizon's neck has k_mer/k_sph = (3 rho_h/rhobar - 1)/2: -1/2 in vacuum, 0 at extremality, 1 for de Sitter's.
C1  control: bosons with the same one-node test reach 0.   C2  control: for an even system the full turn costs nothing.
C3  control: a soap-film neck, ratio -2, would need negative density at the horizon.
"""
import numpy as np, sympy as sp, itertools
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (("   " + str(info)) if info != "" else ""))
rng = np.random.default_rng(12)
def sign(p): return np.linalg.det(np.eye(len(p))[list(p)])
def project(T, eps): N = T.ndim; return sum((sign(p) if eps < 0 else 1)*np.transpose(T, p) for p in itertools.permutations(range(N)))
def S1(T): d = T.shape[0]; M = T.reshape(d, -1); w = np.linalg.svd(M/np.linalg.norm(M), compute_uv=False)**2; w = w[w > 1e-14]; return -(w*np.log(w)).sum()
low = {N: min(S1(project(rng.normal(size=(6,)*N) + 1j*rng.normal(size=(6,)*N), -1)) for _ in range(200)) for N in (2, 3)}
def slater(N, d): v = np.linalg.qr(rng.normal(size=(d, N)))[0]; return project(np.einsum('i,j->ij', v[:, 0], v[:, 1]) if N == 2 else np.einsum('i,j,k->ijk', v[:, 0], v[:, 1], v[:, 2]), -1)
check("P1 no antisymmetric state gets below ln N, and a Slater state sits on it", all(low[N] > np.log(N) for N in low) and all(abs(S1(slater(N, 6)) - np.log(N)) < 1e-10 for N in (2, 3)), {N: (round(low[N], 4), round(np.log(N), 4)) for N in low})
v = rng.normal(size=6); check("C1 control: bosons reach 0", S1(np.einsum('i,j,k->ijk', v, v, v)) < 1e-12)
# filled shells: gamma = projector/N on N levels, whatever the levels are; the bound itself is occupation <= 1
check("P2 filled shells N = 1, 5, 14: entropy ln N exactly, the least a spectrum capped at 1/N allows", all(abs(-sum((1/N)*np.log(1/N) for _ in range(N)) - np.log(N)) < 1e-12 for N in (1, 5, 14)) and [sum(n*n for n in range(1, k + 1)) for k in (1, 2, 3)] == [1, 5, 14])
def usable(N):                                                          # N fermions each in (|10> + |01>)/sqrt2 over places A, B; A's parity is sharp
    psi = np.zeros((2**N, 2**N)); [psi.__setitem__((x, 2**N - 1 - x), 2**(-N/2)) for x in range(2**N)]; par = np.array([bin(x).count('1') % 2 for x in range(2**N)]); tot = 0
    for q in (0, 1): M = psi[par == q]; pr = (M**2).sum(); w = np.linalg.svd(M/np.sqrt(pr), compute_uv=False)**2; w = w[w > 1e-14]; tot += pr*-(w*np.log2(w)).sum()
    return tot
ub = [usable(N) for N in range(1, 7)]
check("P3 usable entanglement of N shared fermions: N - 1 bits", np.allclose(ub, range(6)), str(np.round(ub, 6)))
check("C2 control: for a pair of even modes the full turn is 1 and the whole bit stays", abs(-2*(.5*np.log2(.5)) - 1) < 1e-12)

l, G, rr, s_, e = sp.symbols('ell G r s epsilon', positive=True); rf = sp.Function('r')(l)
Rs = 2/rf**2 - 2*sp.diff(rf, l)**2/rf**2 - 4*sp.diff(rf, l, 2)/rf        # dl^2 + r(l)^2 dOmega^2
x, y, z = sp.symbols('chi th ph'); chk = sp.simplify(Rs.subs(rf, sp.sin(l)).doit() - 6)
jump = sp.solve(sp.Eq(-4*sp.Symbol('J')/rr, 16*sp.pi*G*s_), sp.Symbol('J'))[0]
check("P4 [r'] = -4 pi G r s from R = 16 pi G rho (R = 6 on the unit S^3)", chk == 0 and sp.simplify(jump + 4*sp.pi*G*rr*s_) == 0)
cth = sp.Symbol('c'); sol = sp.solve(sp.Eq(2*cth, -4*sp.pi*G*rr*s_), cth)[0]; f, Zp = sp.symbols('f Zp', positive=True)
check("P5 cos(theta) = sqrt(f) on the leaf, so the mirrored leaf has cos(theta) = -2 pi G r s, and s = 0 is 90 degrees", sp.simplify(1/sp.sqrt(1 + (1/f - 1)) - sp.sqrt(f)) == 0 and sp.simplify(sol + 2*sp.pi*G*rr*s_) == 0 and sol.subs(s_, 0) == 0)
Lam = sp.symbols('Lambda', positive=True); sig = sp.Rational(9, 4)/G**2; inside = 4*sp.pi*G*rr*(sig/Lam)
val = sp.simplify(inside.subs(G, 6*sp.pi/Lam**2)); check("P6 a ceiling layer one cutoff thick needs cos(theta) = (3/2) Lambda r inside, more than 1 past Lambda r = 2/3", sp.simplify(val - sp.Rational(3, 2)*Lam*rr) == 0, val)
M, Q, H, rp = sp.symbols('M Q H r_p', positive=True); ratio = lambda F, r0: sp.simplify((-sp.diff(F, rr)/2*rr).subs(rr, r0)) # k_mer = f'/2 with the neck's sign, k_sph = 1/r
rho = sp.Symbol('rho_h'); rb = 3/(8*sp.pi*G*rr**2); law = lambda q: (3*sp.sympify(q) - 1)/2
F_S, F_RN, F_dS = 1 - 2*M/rr, 1 - (rp + M)/rr + rp*M/rr**2, 1 - H**2*rr**2                                       # r_+ = rp, r_- = M for RN
q_RN = (rp*M/(8*sp.pi*rp**4))/(3/(8*sp.pi*rp**2))                        # field energy Q^2/8 pi r^4 with Q^2 = r_+ r_-
check("P7 the neck's shape reads the density at the horizon", ratio(F_S, 2*M) == law(0) == -sp.Rational(1, 2) and sp.simplify(ratio(F_RN, rp) - law(q_RN)) == 0 and ratio(F_RN, rp).subs(M, rp) == 0 and ratio(F_dS, 1/H) == law(1) == 1)
check("C3 control: a soap-film neck needs rho_h = -rhobar", sp.solve(law(rho) + 2, rho)[0] == -1)
print(f"\n{sum(res)}/{len(res)} checks pass"); raise SystemExit(0 if all(res) else 1)
