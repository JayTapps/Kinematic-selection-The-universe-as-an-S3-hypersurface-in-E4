"""test_630 -- Maxwell and gravitoelectromagnetism on the advancing leaf (derivation §40a).

Labels: [E4] flat Euclidean four-space, [OS] read through reconstruction, [M] mathematics.
  P1 [E4, symbolic] Write F = d sigma ^ E + B, E_i = F_{sigma i}, B_i = (1/2) eps_ijk F_jk. Then dF = 0 and d*F = 0 are
     div B = 0, d_sigma B = curl E, div E = 0, d_sigma E = curl B, for general fields. So F+- = E +- B satisfy
     d_sigma F+- = +- curl F+-, div F+- = 0: two real first-order systems, since *^2 = +1 on 2-forms in E4, and
     *F = +-F exactly when B = +-E.
  P2 [E4 -> OS, symbolic] The quarter turn sigma = i t with E_E = i E (the advance index turns, the leaf indices do not):
     the system of P1 becomes d_t B = -curl E, d_t E = curl B, div E = div B = 0, vacuum Maxwell; the Euclidean density
     (E_E^2 + B^2)/2 becomes (B^2 - E^2)/2 = -L_Maxwell, while magnetism is unchanged. A self-dual Euclidean mode
     e^{-k sigma} (curl eigenvalue -k) becomes e^{-i k t}: a circularly polarised wave at omega = |k|.
  P3 [E4, Peter-Weyl; floating point, the representation exact] Coexact 1-forms on the unit S^3: curl preserves them,
     curl^2 = Delta_Hodge = nabla^* nabla + 2 (Ric = 2) there, every curl eigenvalue is +-m with m >= 2 an integer, and
     each sign has multiplicity m^2 - 1 for m <= 7. So on S^3(a) the transverse frequencies are m/a, the lowest 2/a
     (Proposition 40.1's gap), carried by the 3 + 3 Killing forms (left- and right-invariant), and the two helicities
     are in balance at every level, total 2(m^2 - 1) = 2 lambda_m (§49).
  P4 [E4, symbolic] Gravitoelectromagnetism. For ds^2 = e^{2(sigma + zeta)}[(d sigma + A)^2 + gamma] with
     d_sigma zeta = d_sigma A = 0, the unit field along the advance has u_flat = e^{sigma + zeta}(d sigma + A) and
     u_flat ^ d u_flat = e^{2(sigma + zeta)} (d sigma + A) ^ dA exactly: the congruence is twist-free iff dA = 0, and
     the twist's advance-leaf part is e^{2(sigma + zeta)} d sigma ^ F_mag, so B_g = curl A is the vorticity.
History: Gemini's note (12 November 2026). P4 replaces derivation §42.4's line u ^ du = -d sigma ^ F_mag, which had
the sign and the factor wrong and dropped the A ^ dA part; test_276 P2 checked the d sigma ^ F component only.
"""
import sys
import numpy as np
import sympy as sp
FAIL = []
def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok: FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

s, x, y, z = sp.symbols('sigma x y z', real=True)
X = [s, x, y, z]
eps = sp.LeviCivita
# ---------- P1
Fs = [[sp.Function(f'F{i}{j}')(*X) if i < j else 0 for j in range(4)] for i in range(4)]
F = sp.Matrix(4, 4, lambda i, j: Fs[i][j] if i < j else (-Fs[j][i] if i > j else 0))
E = [F[0, i] for i in (1, 2, 3)]
B = [sum(sp.Rational(1, 2)*eps(i, j, k)*F[j + 1, k + 1] for j in range(3) for k in range(3)) for i in range(3)]
d3 = [x, y, z]
def curl(V): return [sum(eps(i, j, k)*sp.diff(V[k], d3[j]) for j in range(3) for k in range(3)) for i in range(3)]
def div(V): return sum(sp.diff(V[i], d3[i]) for i in range(3))
# Bianchi dF = 0: d_a F_bc + d_b F_ca + d_c F_ab = 0 ; field equation d_mu F_mu nu = 0 (flat Euclidean)
bianchi = [sp.diff(F[b, c], X[a]) + sp.diff(F[c, a], X[b]) + sp.diff(F[a, b], X[c]) for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]]
fieldeq = [sum(sp.diff(F[m, n], X[m]) for m in range(4)) for n in range(4)]
cE, cB = curl(E), curl(B)
# the split equations as linear combinations
sysB = [sp.diff(B[i], s) - cE[i] for i in range(3)] + [div(B)]
sysE = [sp.diff(E[i], s) - cB[i] for i in range(3)] + [div(E)]
# each split equation must be (up to sign) one of bianchi / fieldeq
def in_span(expr, pool):
    for p in pool:
        if sp.simplify(expr - p) == 0 or sp.simplify(expr + p) == 0:
            return True
    return False
ok1 = all(in_span(e, bianchi) for e in sysB) and all(in_span(e, fieldeq) for e in sysE)
Fp = [E[i] + B[i] for i in range(3)]; Fm = [E[i] - B[i] for i in range(3)]
cFp, cFm = curl(Fp), curl(Fm)
ok1 &= all(sp.simplify((sp.diff(Fp[i], s) - cFp[i]) - (sysE[i] + sysB[i])) == 0 for i in range(3))
ok1 &= all(sp.simplify((sp.diff(Fm[i], s) + cFm[i]) - (sysE[i] - sysB[i])) == 0 for i in range(3))
# Hodge star on 2-forms in E4 with orientation d sigma dx dy dz: (*F)_{0i} = B_i, and *^2 = 1
star = sp.Matrix(4, 4, lambda a, b: sum(sp.Rational(1, 2)*eps(a, b, c, d)*F[c, d] for c in range(4) for d in range(4)))
starstar = sp.Matrix(4, 4, lambda a, b: sum(sp.Rational(1, 2)*eps(a, b, c, d)*star[c, d] for c in range(4) for d in range(4)))
ok1 &= all(sp.simplify(star[0, i + 1] - B[i]) == 0 for i in range(3)) and sp.simplify(starstar - F) == sp.zeros(4, 4)
check("P1 Euclidean Maxwell in the split: d_sigma B = curl E, d_sigma E = curl B, divergences zero; "
      "d_sigma F+- = +-curl F+-; *^2 = 1 and *F = +-F iff B = +-E", ok1)

# ---------- P2
t = sp.Symbol('t', real=True)
El = [sp.Function(f'E{i}')(t, x, y, z) for i in range(3)]
Bl = [sp.Function(f'B{i}')(t, x, y, z) for i in range(3)]
# sigma = i t: d_sigma = -i d_t ; E_E = i E
dsig = lambda f: -sp.I*sp.diff(f, t)
EE = [sp.I*e for e in El]
eqB = [sp.expand(dsig(Bl[i]) - curl(EE)[i]) for i in range(3)]
eqE = [sp.expand(dsig(EE[i]) - curl(Bl)[i]) for i in range(3)]
lorB = [sp.diff(Bl[i], t) + curl(El)[i] for i in range(3)]
lorE = [sp.diff(El[i], t) - curl(Bl)[i] for i in range(3)]
ok2 = all(sp.simplify(eqB[i] + sp.I*lorB[i]) == 0 for i in range(3)) and all(sp.simplify(eqE[i] - lorE[i]) == 0 for i in range(3))
dens = sp.expand(sum(e**2 for e in EE) + sum(b**2 for b in Bl))
ok2 &= sp.simplify(dens - (sum(b**2 for b in Bl) - sum(e**2 for e in El))) == 0
k = sp.Symbol('k', positive=True)
ok2 &= sp.simplify(sp.exp(-k*s).subs(s, sp.I*t) - sp.exp(-sp.I*k*t)) == 0
check("P2 sigma = i t, E_E = i E: Lorentzian vacuum Maxwell; (E_E^2 + B^2) -> B^2 - E^2; e^{-k sigma} -> e^{-i k t}", ok2)

# ---------- P3 Peter-Weyl, coexact 1-forms
def spin(l2):
    l = l2/2; m = np.arange(l, -l - 1, -1); d = len(m)
    Jp = np.zeros((d, d), complex)
    for q in range(1, d):
        Jp[q - 1, q] = np.sqrt(l*(l + 1) - m[q]*(m[q] + 1))
    return [(Jp + Jp.conj().T)/2, (Jp - Jp.conj().T)/(2j), np.diag(m).astype(complex)]
e3 = np.zeros((3, 3, 3))
for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    e3[a, b, c] = 1; e3[b, a, c] = -1
I3 = np.eye(3)
counts = {}; ok_p = ok_w = ok_i = True; worst = 0.0
for l2 in range(0, 9):
    J = spin(l2); dV = l2 + 1; IV = np.eye(dV)
    rho = [-2j*Ja for Ja in J]
    nab = [np.kron(rho[a], I3) - np.kron(IV, e3[a]) for a in range(3)]
    Div = sum(np.kron(IV, I3[b:b + 1, :]) @ nab[b] for b in range(3))
    Curl = sum(np.kron(IV, np.array([[e3[c, a, b] for b in range(3)] for c in range(3)])) @ nab[a] for a in range(3))
    Rough = -sum(nab[a] @ nab[a] for a in range(3))
    u_, sv, vh = np.linalg.svd(Div)
    N = vh[np.sum(sv > 1e-9):].conj().T
    if N.shape[1] == 0:
        continue
    N, _ = np.linalg.qr(N)
    CN = Curl @ N
    ok_p &= np.linalg.norm(CN - N @ (N.conj().T @ CN)) < 1e-9
    Ct = N.conj().T @ CN
    ok_w &= np.linalg.norm(Ct @ Ct - N.conj().T @ Rough @ N - 2*np.eye(N.shape[1])) < 1e-9
    for ev in np.linalg.eigvals(Ct):
        r = round(ev.real); worst = max(worst, abs(ev - r)); ok_i &= abs(r) >= 2
        counts[r] = counts.get(r, 0) + dV
ok_m = all(counts.get(m, 0) == m*m - 1 and counts.get(-m, 0) == m*m - 1 for m in range(2, 8))
check("P3 coexact 1-forms on S^3: curl^2 = nabla*nabla + 2, eigenvalues +-m (m >= 2), multiplicity m^2 - 1 per sign (m <= 7)",
      ok_p and ok_w and ok_i and ok_m and worst < 1e-9,
      "weighted counts " + ", ".join(f"{m}: {counts.get(m, 0)}/{counts.get(-m, 0)}" for m in range(2, 8)))

# ---------- P4 GEM vorticity
zeta = sp.Function('zeta')(x, y, z)
Av = [sp.Function(f'A{c}')(x, y, z) for c in 'xyz']
w = [sp.Integer(1)] + Av                              # d sigma + A
ub = [sp.exp(s + zeta)*wi for wi in w]
du = sp.Matrix(4, 4, lambda i, j: sp.diff(ub[j], X[i]) - sp.diff(ub[i], X[j]))
dA = sp.Matrix(4, 4, lambda i, j: sp.diff(w[j], X[i]) - sp.diff(w[i], X[j]))
def w3(v, M, a, b, c): return v[a]*M[b, c] + v[b]*M[c, a] + v[c]*M[a, b]
ok4 = True
for (a, b, c) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
    lhs = w3(ub, du, a, b, c)
    rhs = sp.exp(2*(s + zeta))*w3(w, dA, a, b, c)
    ok4 &= sp.simplify(lhs - rhs) == 0
# the advance-leaf part is e^{2(sigma+zeta)} F_ij, with no minus sign
ok4 &= sp.simplify(w3(ub, du, 0, 2, 3) - sp.exp(2*(s + zeta))*(sp.diff(Av[2], y) - sp.diff(Av[1], z))) == 0
check("P4 u_flat ^ du_flat = e^{2(sigma+zeta)} (d sigma + A) ^ dA exactly; its d sigma part is +e^{2(sigma+zeta)} F_mag", ok4)
print("\nALL PASS" if not FAIL else f"\nFAILURES: {FAIL}")
sys.exit(1 if FAIL else 0)
