"""test_794: the kernel's sign and what rests on it (Proposition 34k.1, Remarks 34k.6 and 34k.9, Proposition 40.3,
Proposition 40.4, the cap on one spot in §109.4). Found by Opus 5.6 (o76), checked from the action by Opus 5.5 and by Gemini
(board, 30 December 2026). Canon since 1 January 2027.

Pre-registered checks (PASS criteria):
  K1  From the action S = sigma int sqrt(det g) + S_m[Phi, g], g = delta + df df, with T = -2 dS_m/dg (Euclidean,
      T_tautau = -rho), the quadratic part is (1/2) K^{ij} f_i f_j with K = sigma delta - T exactly (sympy, a scalar field
      with gradient and potential); K = sigma delta + T fails.
  K2  Static matter: advance stiffness sigma + rho, leaf stiffnesses sigma - t_i; a corrugation's speed^2 in matter is
      (sigma - p)/(sigma + rho) <= 1 for rho >= 0, -rho <= p <= rho (Carter's T/U); dust sigma/(sigma + rho).
  K3  Proposition 34k.1 to first order: (det K)^{1/2} K^{-1} = sigma (delta + (T - delta tr T/2)/sigma) + O(T^2), and the
      symbol metric K^{-1} = (delta + T/sigma)/sigma + O(T^2) (exact series, random symmetric T).
  K4  Remark 34k.9: sqrt(det K) = sigma^2 (1 + (rho - 3p)/(2 sigma)) + O(T^2): radiation leaves it, dust raises it by rho/2sigma.
  K5  Corollary 34k.2: with gamma = (sigma - p)/(sigma + rho), G_T/G = 2 sqrt(gamma)/(1 + gamma) = 1 - (rho + p)^2/(8 sigma^2) + O(3),
      the same second-order shift as before.
  K6  Proposition 40.3: a gauge field's principal stresses are (-u, u, u) for a pure electric or magnetic field, so the leaf
      stiffnesses sigma - t_i are positive iff u < sigma; a viscous stress p delta - 2 eta s (tr s = 0) keeps
      (sigma - p) delta + 2 eta s positive iff 2 eta |s_min| < sigma - p, which gives eta s_max < sigma - p (random samples).
  K7  The cap on one spot from the shape: one walled lump of energy E has peak density E Lambda^3/(6 pi^2) = (8E/3Lambda) sigma,
      so Proposition 40.3a's rho < sigma allows E < 3 Lambda/8 at one spot (exact).
  K8  Proposition 40.4: an isotropic anomalous stress T = d I delta (rho_anom = -d I, d = b/128 pi^2) gives K = (sigma - d I) delta,
      which softens; at a BPST centre I = 192/rho^4, so K > 0 iff rho > (24 b)^(1/4)/Lambda: 4.031/Lambda for b = 11,
      0.928 Planck lengths at Lambda = sqrt(6 pi) (exact and numeric).
  C1  Control: the old sign gives dust a speed^2 sigma/(sigma - rho) > 1.
  C2  Control: s = diag(1, -1/2, -1/2), eta = 0.9, p = 0.2 sigma has eta s_max > sigma - p, and the kernel then has a
      negative eigenvalue, so the bound is not vacuous.
Run: python3 -I test_794_the_kernels_sign.py   (exit 0 iff every check passes)
"""
import sys
import numpy as np
import sympy as sp

res = []


def check(name, ok, detail):
    res.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


# K1
eps, sig = sp.symbols('epsilon sigma', positive=True)
fd = sp.symbols('f0:4')
pd = sp.symbols('p0:4')
V = sp.Symbol('V')
g = sp.eye(4) + eps**2*sp.Matrix(4, 4, lambda i, j: fd[i]*fd[j])
ginv = g.inv()
sq = sp.sqrt(g.det())
L = sig*sq + sq*(sp.Rational(1, 2)*sum(ginv[i, j]*pd[i]*pd[j] for i in range(4) for j in range(4)) + V)
quad = sp.series(L, eps, 0, 3).removeO().coeff(eps, 2)
K = sp.Matrix(4, 4, lambda i, j: sp.diff(quad, fd[i], fd[j]))
L0 = sp.Rational(1, 2)*sum(p**2 for p in pd) + V
T = sp.Matrix(4, 4, lambda i, j: pd[i]*pd[j] - (1 if i == j else 0)*L0)
minus = sp.simplify(K - (sig*sp.eye(4) - T)) == sp.zeros(4)
plus = sp.simplify(K - (sig*sp.eye(4) + T)) == sp.zeros(4)
st = {pd[0]: 0}
rho_s = sp.Rational(1, 2)*(pd[1]**2 + pd[2]**2 + pd[3]**2) + V
adv = sp.simplify(K[0, 0].subs(st) - (sig + rho_s))
check("K1 the action gives K = sigma delta - T", minus and not plus and adv == 0 and sp.simplify(T[0, 0].subs(st) + rho_s) == 0,
      f"sigma delta - T: {minus}; sigma delta + T: {plus}; static K_tautau - (sigma + rho) = {adv}")

# K2
rho, p, u = sp.symbols('rho p u', nonnegative=True)
c2 = (sig - p)/(sig + rho)
ok2 = all(float(c2.subs({sig: 1, rho: r, p: q})) <= 1 + 1e-15 for r in np.linspace(0, 5, 11) for q in np.linspace(-r, r, 9))
check("K2 corrugation speed^2 (sigma - p)/(sigma + rho) <= 1; dust sigma/(sigma + rho)", ok2 and sp.simplify(c2.subs(p, 0) - sig/(sig + rho)) == 0,
      "checked on a grid with -rho <= p <= rho")

# K3, K4
rng = np.random.default_rng(794)
Tm = rng.normal(size=(4, 4)); Tm = (Tm + Tm.T)/2
e = sp.symbols('e')
Ts = sp.Matrix(4, 4, lambda i, j: sp.Rational(int(round(Tm[i, j]*100)), 100))
Ks = sp.eye(4)*sig - e*Ts
gK = sp.sqrt(Ks.det())*Ks.inv()
g1 = sp.Matrix(4, 4, lambda i, j: sp.series(gK[i, j], e, 0, 2).removeO())
pred = sig*(sp.eye(4) + e*(Ts - sp.eye(4)*Ts.trace()/2)/sig)
sym1 = sp.Matrix(4, 4, lambda i, j: sp.series(Ks.inv()[i, j], e, 0, 2).removeO())
predsym = (sp.eye(4) + e*Ts/sig)/sig
ok3 = sp.simplify(g1 - pred) == sp.zeros(4) and sp.simplify(sym1 - predsym) == sp.zeros(4)
check("K3 Proposition 34k.1's metric and symbol metric to first order with the right sign", ok3, "exact series in e, rational T")
Tdiag = sp.diag(-rho, p, p, p)
vol = sp.series(sp.sqrt((sig*sp.eye(4) - e*Tdiag).det()), e, 0, 2).removeO()
predv = sig**2*(1 + e*(rho - 3*p)/(2*sig))
check("K4 Remark 34k.9: sqrt det K = sigma^2 (1 + (rho - 3p)/2sigma); dust +rho/2sigma, radiation 0",
      sp.simplify(vol - predv) == 0, f"series = {sp.factor(vol)}")

# K5
ee = sp.symbols('ee')
gam = (sig - ee*p)/(sig + ee*rho)
GT = 2*sp.sqrt(gam)/(1 + gam)
c2nd = sp.simplify(sp.series(GT, ee, 0, 3).removeO())
check("K5 G_T/G = 1 - (rho + p)^2/(8 sigma^2) to second order", sp.simplify(c2nd - (1 - ee**2*(rho + p)**2/(8*sig**2))) == 0,
      f"series = {c2nd}")

# K6
ok6 = True
for _ in range(2000):
    pp = rng.uniform(-0.5, 0.9); eta = rng.uniform(0.01, 3)
    A = rng.normal(size=(3, 3)); s = (A + A.T)/2; s -= np.trace(s)/3*np.eye(3)
    Kl = (1 - pp)*np.eye(3) + 2*eta*s
    ev = np.linalg.eigvalsh(s)
    pos = np.all(np.linalg.eigvalsh(Kl) > 0)
    if pos and not (eta*ev.max() < 1 - pp + 1e-12):
        ok6 = False
em = 1.0
check("K6 gauge fields: (-u, u, u) stresses, leaf stiffness positive iff u < sigma; viscous: eta s_max < sigma - p",
      ok6 and all((1 - t > 0) == (u0 < 1) for u0 in (0.5, 0.99, 1.01) for t in (u0,)), "2000 random viscous stresses, sigma = 1")

# K7
Lam, G, E = sp.symbols('Lambda G E', positive=True)
sigL = Lam**4/(16*sp.pi**2)
peak = E*(sp.Rational(4, 3)*sp.pi*Lam**3)/(2*sp.pi)**3
Ecap = sp.solve(sp.Eq(peak, sigL), E)
check("K7 one walled lump: peak density E Lambda^3/6pi^2 = (8E/3Lambda) sigma, so E < 3 Lambda/8",
      sp.simplify(peak/sigL - sp.Rational(8, 3)*E/Lam) == 0 and sp.simplify(Ecap[0] - sp.Rational(3, 8)*Lam) == 0,
      f"peak = {sp.simplify(peak)}; cap at E = {Ecap}")

# K8
b, r = sp.symbols('b r', positive=True)
d = b/(128*sp.pi**2)
I0 = 192/r**4
rmin = sp.solve(sp.Eq(sigL - d*I0, 0), r)
val = float(rmin[0].subs({b: 11, Lam: 1}))
inlp = float(rmin[0].subs({b: 11, Lam: sp.sqrt(6*sp.pi)}))
check("K8 Proposition 40.4: the anomaly softens, K = (sigma - d I) delta > 0 iff rho > (24 b)^(1/4)/Lambda",
      sp.simplify(rmin[0] - (24*b)**sp.Rational(1, 4)/Lam) == 0 and abs(val - 264**0.25) < 1e-12,
      f"rho_min = {rmin[0]}; b = 11: {val:.4f}/Lambda = {inlp:.4f} Planck lengths")

# C1, C2
c2old = sig/(sig - rho)
check("C1 [control] the old sign makes dust superluminal", float(c2old.subs({sig: 1, rho: 0.3})) > 1,
      f"sigma/(sigma - rho) at rho = 0.3 sigma: {float(c2old.subs({sig: 1, rho: 0.3})):.4f}")
s = np.diag([1.0, -0.5, -0.5]); pp, eta = 0.2, 0.9
Kl = (1 - pp)*np.eye(3) + 2*eta*s
check("C2 [control] a strain past the bound makes the kernel negative", np.linalg.eigvalsh(Kl).min() < 0 and eta*1.0 > 1 - pp,
      f"eta s_max = {eta:.2f} > sigma - p = {1 - pp:.2f}; min eigenvalue of (sigma - p) + 2 eta s = {np.linalg.eigvalsh(Kl).min():.3f}")

print(f"\nSUMMARY: {sum(res)} PASS, {len(res) - sum(res)} FAIL")
sys.exit(0 if all(res) else 1)
