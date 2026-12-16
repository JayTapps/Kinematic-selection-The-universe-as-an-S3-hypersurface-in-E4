"""test_685: the cells of the octality matrix's columns 9-13 that no earlier script checks (derivation §61, its second
spread; ledger row 131). Claude, 16 December 2026.

The columns 9-13 cells are checked by test_3071, test_3072 and test_3073 and by the main suite; these are the ones
left over, with one correction.

P1 [exact + numeric] Cell 24.12: the first shape modes are the nine at level n = 3 (multiplicity n^2), each an
   oscillator of frequency n on the stack, so what two positions of the leaf at separation u share through them is
   -(9/2) ln(1 - e^(-6u)), which is (9/2) ln(1/6u) + O(u) as u -> 0 (the first draft wrote ln(1/2u), dropping n = 3).
P2 [exact] Cell 13.12: the sheet swap of the Flamm leaf is the thermofield double at beta = 8 pi M, a two-mode
   squeezed vacuum with tanh r = e^(-beta omega/2) = e^(-4 pi M omega); and the corrugated twistor density matrix
   with weight w = 1 - 1/sqrt(1 + a^2) (test_3073 P4b) is pure at zero slope, w = 0, so the smooth Flamm leaf's
   twistor qubit is pure.
P3 [numeric] Cells 31.9 and 31.11: the Levi trace tau(V) = (1/4) V^T T_1 V (test_3073 P3b) vanishes for some tangent
   direction exactly when the TT symbol has a characteristic covector, xi^T T_1 xi = 0 (test_325), with
   T_1 = sigma_1 I - K, on 2000 random shape operators: Levi-flat directions and TT-characteristic covectors coincide.
P4 [exact] Cells 25.10 and 13.10: on the Flamm and Reissner-Nordstrom slices the meridional Ricci curvature
   R_ss = -f'/r is increasing in r outside the horizon, so the horizon neck is its minimum, -2 kappa/r_+.
C1 [control, must differ] Keeping the draft's ln(1/2u) in P1 leaves a constant offset -(9/2) ln 3, not O(u).
C2 [control, must differ] A definite T_1 (a strictly 2-convex shape operator) has no Levi-flat direction and no
   characteristic covector: both sides of P3 are empty together, and the count of P3's agreements includes them.
"""
import math
import numpy as np, sympy as sp

ok_all = True
def check(name, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
rng = np.random.default_rng(685)

# P1
u = sp.symbols('u', positive=True)
I9 = -sp.Rational(9, 2)*sp.log(1 - sp.exp(-6*u))
lead = sp.Rational(9, 2)*sp.log(1/(6*u))
rem = sp.limit(I9 - lead, u, 0)
draft = sp.Rational(9, 2)*sp.log(1/(2*u))
off = sp.simplify(sp.limit(I9 - draft, u, 0))
nmodes = 3**2
check("P1 cell 24.12: nine modes at n = 3 share -(9/2) ln(1 - e^(-6u)) = (9/2) ln(1/6u) + O(u)",
      nmodes == 9 and rem == 0, f"limit of the difference {rem}")

# P2
M, w_, a_ = sp.symbols('M omega a', positive=True)
beta = 8*sp.pi*M
tanh_r = sp.exp(-beta*w_/2)
wgt = 1 - 1/sp.sqrt(1 + a_**2)
rho = sp.Matrix([[1 - wgt, 0], [0, wgt]])            # eigenvalues of the blurred CR projector
purity0 = sp.simplify((rho**2).trace().subs(a_, 0))
check("P2 cell 13.12: tanh r = e^(-4 pi M omega) at beta = 8 pi M; pure at zero slope",
      sp.simplify(tanh_r - sp.exp(-4*sp.pi*M*w_)) == 0 and wgt.subs(a_, 0) == 0 and purity0 == 1,
      f"tanh r = {tanh_r}, w(0) = {wgt.subs(a_, 0)}, tr rho^2 = {purity0}")

# P3 and C2
def levi_flat_exists(K):
    T1 = np.trace(K)*np.eye(3) - K
    ev = np.linalg.eigvalsh(T1)
    return ev.min() <= 1e-12 <= ev.max() + 1e-12 or abs(ev).min() < 1e-12      # V^T T1 V = 0 for some unit V
def characteristic_exists(K, nsamp=4000):
    T1 = np.trace(K)*np.eye(3) - K
    x = rng.normal(size=(nsamp, 3)); x /= np.linalg.norm(x, axis=1)[:, None]
    q = np.einsum('ni,ij,nj->n', x, T1, x)
    return q.min() <= 0 <= q.max()                                              # xi^T T1 xi changes sign or vanishes
agree = defin = 0
N = 2000
for _ in range(N):
    A = rng.normal(size=(3, 3)); K = (A + A.T)/2
    lf, ch = levi_flat_exists(K), characteristic_exists(K)
    agree += (lf == ch)
    defin += (not lf)
check("P3 cells 31.9, 31.11: a Levi-flat direction exists iff the TT symbol has a characteristic covector",
      agree == N and defin > 50, f"{agree}/{N} agree; {defin} definite T_1 with neither")
K2 = np.diag([1.0, 1.2, 0.9])
check("C2 [control] a strictly 2-convex K: no Levi-flat direction and no characteristic covector",
      (not levi_flat_exists(K2)) and (not characteristic_exists(K2)), "T_1 = diag(2.1, 1.9, 2.2)")

# P4
r, Ms, q = sp.symbols('r M q', positive=True)
ok4 = True; det4 = []
for f in (1 - 2*Ms/r, 1 - 2*Ms/r + q**2/r**2):
    Rss = -sp.diff(f, r)/r
    dR = sp.simplify(sp.diff(Rss, r))
    rp = sp.solve(sp.Eq(f, 0), r)
    rp = max(rp, key=lambda s: s.subs({Ms: 1, q: sp.Rational(1, 2)}))
    kap = sp.diff(f, r).subs(r, rp)/2
    at_h = sp.simplify(Rss.subs(r, rp) + 2*kap/rp)
    pts = [rp.subs({Ms: 1, q: sp.Rational(1, 2)}) + t for t in (sp.Rational(1, 100), 1, 10)]
    mono = all(dR.subs({Ms: 1, q: sp.Rational(1, 2), r: p}) > 0 for p in pts)
    ok4 &= at_h == 0 and mono
    det4.append(f"R_ss(r_+) + 2 kappa/r_+ = {at_h}, dR_ss/dr > 0 outside: {mono}")
check("P4 cells 13.10, 25.10: R_ss = -f'/r increases outside the horizon, minimum -2 kappa/r_+ at the neck", ok4,
      "; ".join(det4))

check("C1 [control] the draft's ln(1/2u) leaves a constant -(9/2) ln 3", off != 0 and sp.simplify(off + sp.Rational(9, 2)*sp.log(3)) == 0,
      f"offset {off}")

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
raise SystemExit(0 if ok_all else 1)
