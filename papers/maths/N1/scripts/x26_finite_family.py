"""x26 -- the finite family, posed so that it is a real test; and Gemini's two notes of 16 November checked.

What was checked by reading before this script (NOTES 23.1): canon's sections 80.1 and 86.3 do carry level one in
the two-leaf formula; canon's section 67.8 already says the modular S on section 46's plane is the OS inversion;
canon's section 69.4 has Polya's kernel Phi on the stack, with transform Xi(r) = xi(1/2 + ir).
Gemini's warning is right: the pole's form on its own has signature (1, 1) and P has at most one positive
direction, so "a contraction between two positive norms" would have been ill-posed. Two well-posed tests follow.

Notation. Even lift profiles f_j(v) = G(v - c_j) + G(v + c_j), G(v) = exp(-v^2/(2 sigma^2)), sigma = 0.15,
c_j = 0, 0.375, ..., 3. Transform fhat(r) = int f e^(irv) dv. A(f) = int f cosh(v/2) dv = fhat(i/2).
For even f, g, with h = fhat ghat and k(v) = (1/2pi) int h(r) cos(rv) dr:
    P(f, g) = k(0) ln pi - (1/2pi) int h(r) Re psi(1/4 + ir/2) dr + 2 sum_n Lambda(n) n^(-1/2) k(ln n)
is the form built from pairs and ignitions alone, and Weil's form is W(f, g) = 2 A(f) A(g) - P(f, g).

Claims registered before the first run (16 November).

K. POLYA'S KERNEL INSIDE THE FORM (Gemini's "four-line theorem"; the algebra is in NOTES 23.3)
 K1. P(Phi, f_j) = 2 A(Phi) A(f_j) = A(f_j) for all nine profiles, computed from pairs and ignitions alone,
     to 1e-25. (Unconditional: Phi's transform vanishes at every zero.)
 K2. P(Phi, Phi) = 2 A(Phi)^2 = 1/2, to 1e-25.
 K3. The 9 x 9 matrix of P ALONE on the even profiles has exactly one positive eigenvalue and eight negative.
     (No null rays added.) Also P = 2 A A^T - W with W from 30 zeros, to 1e-30.
 K4. With the ignitions moved to the wall's spectrum sqrt(n^2 - 1), P alone has at least two positive eigenvalues.

L. THE CONTRACTION, WELL POSED (Cayley transform of Lagarias; Pick's theorem; from memory)
 L1. With F = xi'/xi, the matrix C_jk = (F(s_j) + conj F(s_k))/(s_j + conj s_k - 1) on 18 points with
     Re s - 1/2 in {0.05, 0.3, 1.5} and Im s in {0, 13, 14.5, 17.5, 22, 30} is positive semidefinite
     (smallest eigenvalue > -1e-30 x largest). Equivalent to: S = (1 - F)/(1 + F) is a contraction there.
 L2. Counterfactual: first two zero pairs replaced by a quartet 0.2 off the line at height (g1 + g2)/2.
     The same matrix then has a negative eigenvalue.
     Reported, not gated: whether the six points at Re s - 1/2 = 1.5 alone see it.

M. TWO CORRECTIONS
 M1. To Gemini's note: with E = Xi - i Xi', |E(x+iy)|^2 - |E(x-iy)|^2 = -4y (Xi'^2 - Xi Xi'') + O(y^3): the
     sign is minus (x = 5, y = 0.01, to 1e-3 relative). The Hermite-Biehler function is Xi + i Xi'.
 M2. To my own NOTES 19.4 ("no slack, measured"): the smallest eigenvalue of Weil's form on x22's nine profiles,
     1.6e-11, is set by the family. Nine real coefficients can cancel four zeros; the fifth zero's Gaussian weight
     is 4 pi sigma^2 e^(-sigma^2 g5^2). Prediction: in the lowest eigenvector zeros 1-3 carry under 1% of the
     eigenvalue and zeros 4-5 over 90%; and the eigenvalue is within a factor 20 of that weight.
 M3. To Gemini's stated mechanism for the same number ("the nine Gaussians approximate Phi to 5.5 digits"):
     the best L^2 approximation of Phi by x22's nine Gaussians has relative error above 0.05.
"""
import math

import mpmath as mp

mp.mp.dps = 50
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


xi = lambda z: z*(z - 1)/2*mp.power(mp.pi, -z/2)*mp.gamma(z/2)*mp.zeta(z)
half = mp.mpf(1)/2
sig = mp.mpf('0.15')
cs = [mp.mpf('0.375')*j for j in range(9)]

# ------------------------------------------------------------------ mesh on the turned axis
nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(5, mp.mp.prec)        # 48 points on [-1, 1]
rm, wm = [], []
PW = mp.mpf('0.5')
for p in range(160):
    for x, w in nodes:
        rm.append(p*PW + (x + 1)*PW/2)
        wm.append(w*PW/2)
psi = [mp.re(mp.digamma(mp.mpf(1)/4 + 1j*r/2)) for r in rm]
Xi_m = [mp.re(xi(half + 1j*r)) for r in rm]
gauss = [mp.exp(-sig**2*r*r/2) for r in rm]
print(f"      mesh: {len(rm)} points to r = 80", flush=True)

# (second run, after the crash was fixed: K1 missed its gate at 3e-25 and K3 failed outright, with P differing from
#  2AA^T - W by 5.7. Both were my truncation of the ignition sum at n = 200: a pair of profiles at lifts up to 3
#  correlates out to separation 6, so ignitions to about n = 8000 are needed, as x22 knew (it used 2000 for
#  separations to 3). Now: ignitions to 8000 with the Gaussian correlations in closed form, and to 400 for the
#  forms that involve Phi. No claim changed. The second run's numbers for K3 and K4 are void; its log is kept.)
NMAX = 8000
lam = {}
for p in range(2, NMAX + 1):
    if all(p % q for q in range(2, int(p**0.5) + 1)):
        pk = p
        while pk <= NMAX:
            lam[pk] = mp.log(p)
            pk *= p


def P_form(hvals, pos=lambda n: mp.log(n), nmax=400):
    """P for an even correlation with transform values hvals on the mesh (h even, real)."""
    wh = [w*h for w, h in zip(wm, hvals)]
    k = lambda v: sum(a*mp.cos(r*v) for a, r in zip(wh, rm))/mp.pi          # (1/2pi) int_R = (1/pi) int_0^oo
    arch = k(0)*mp.log(mp.pi) - sum(a*b for a, b in zip(wh, psi))/mp.pi
    return arch + 2*sum(L/mp.sqrt(n)*k(pos(n)) for n, L in lam.items() if n <= nmax)


fhat = [[2*sig*mp.sqrt(2*mp.pi)*g*mp.cos(r*c) for g, r in zip(gauss, rm)] for c in cs]
A = [2*sig*mp.sqrt(2*mp.pi)*mp.exp(sig**2/8)*mp.cosh(c/2) for c in cs]
# (first run crashed here before any gate: xi(0) evaluated through Gamma's pole. xi(0) = xi(1) = 1/2; taken as the
#  limit from just beside the point. No claim changed.)
A_Phi = mp.re(xi(mp.mpf(10)**-45))                                          # Phi's transform at r = i/2 is xi(0) = 1/2

# ------------------------------------------------------------------ K1, K2
errK1 = max(abs(P_form([x*f for x, f in zip(Xi_m, fhat[j])]) - 2*A_Phi*A[j]) for j in range(9))
print(f"      P(Phi, f_j) against 2 A(Phi) A(f_j): largest difference {mp.nstr(errK1, 3)}", flush=True)
gate("K1 P(Phi, f) = 2 A(Phi) A(f) on all nine profiles, from pairs and ignitions alone", errK1 < mp.mpf(10)**-25)
PPP = P_form([x*x for x in Xi_m], nmax=60)
print(f"      P(Phi, Phi) = {mp.nstr(PPP, 30)}", flush=True)
gate("K2 P(Phi, Phi) = 2 A(Phi)^2 = 1/2", abs(PPP - half) < mp.mpf(10)**-25)

# ------------------------------------------------------------------ K3, K4
def P_pair(j, k, pos):
    wh = [w*a*b for w, a, b in zip(wm, fhat[j], fhat[k])]
    kk = lambda v: sig*mp.sqrt(mp.pi)*sum(mp.exp(-(v - e1*cs[j] - e2*cs[k])**2/(4*sig**2)) for e1 in (1, -1) for e2 in (1, -1))
    arch = kk(0)*mp.log(mp.pi) - sum(a*b for a, b in zip(wh, psi))/mp.pi
    return arch + 2*sum(L/mp.sqrt(n)*kk(pos(n)) for n, L in lam.items())
def P_matrix(pos=lambda n: mp.log(n)):
    M = mp.matrix(9, 9)
    for j in range(9):
        for k in range(j, 9):
            M[j, k] = M[k, j] = P_pair(j, k, pos)
    return M
Pm = P_matrix()
gam = [mp.zetazero(j).imag for j in range(1, 31)]
fz = [[2*sig*mp.sqrt(2*mp.pi)*mp.exp(-sig**2*g*g/2)*mp.cos(g*c) for g in gam] for c in cs]
errK3 = max(abs(2*A[j]*A[k] - Pm[j, k] - 2*sum(a*b for a, b in zip(fz[j], fz[k]))) for j in range(9) for k in range(9))
evP = mp.eigsy(Pm, eigvals_only=True)
print(f"      P alone, even profiles: eigenvalues {[mp.nstr(v, 3) for v in evP]}", flush=True)
print(f"      P = 2 A A^T - W(zeros): largest difference {mp.nstr(errK3, 3)}", flush=True)
gate("K3 P alone on the even profiles: exactly one positive eigenvalue, eight negative",
     sum(1 for v in evP if v > 0) == 1 and sum(1 for v in evP if v < 0) == 8 and errK3 < mp.mpf(10)**-30)
evP2 = mp.eigsy(P_matrix(pos=lambda n: mp.log(n*n - 1)/2), eigvals_only=True)
print(f"      ignitions on the wall's spectrum: eigenvalues {[mp.nstr(v, 3) for v in evP2]}", flush=True)
gate("K4 with the wall's spectrum, P alone has at least two positive eigenvalues", sum(1 for v in evP2 if v > 0) >= 2)

# ------------------------------------------------------------------ L
F = lambda s: mp.diff(xi, s)/xi(s)
pts = [half + x + 1j*y for x in (mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf('1.5')) for y in (0, 13, mp.mpf('14.5'), mp.mpf('17.5'), 22, 30)]
Fv = [F(s) for s in pts]
def pick(vals, idx=None):
    idx = range(len(pts)) if idx is None else idx
    idx = list(idx)
    C = mp.matrix(len(idx), len(idx))
    for a, j in enumerate(idx):
        for b, k in enumerate(idx):
            C[a, b] = (vals[j] + mp.conj(vals[k]))/(pts[j] + mp.conj(pts[k]) - 1)
    return mp.eighe(C, eigvals_only=True)
evC = pick(Fv)
print(f"      Pick matrix of xi'/xi on 18 points: smallest eigenvalue {mp.nstr(min(evC), 3)}, largest {mp.nstr(max(evC), 3)}", flush=True)
gate("L1 the Pick matrix is positive semidefinite: the Cayley transform of xi'/xi is a contraction on the grid",
     min(evC) > -mp.mpf(10)**-30*max(evC))
g1, g2 = gam[0], gam[1]
gc, dl = (g1 + g2)/2, mp.mpf('0.2')
old = [half + 1j*g1, half - 1j*g1, half + 1j*g2, half - 1j*g2]
new = [half + dl + 1j*gc, half + dl - 1j*gc, half - dl + 1j*gc, half - dl - 1j*gc]
Fb = [f - sum(1/(s - r) for r in old) + sum(1/(s - r) for r in new) for f, s in zip(Fv, pts)]
evB = pick(Fb)
evFar = pick(Fb, idx=range(12, 18))
print(f"      quartet 0.2 off the line: smallest eigenvalue on all 18 points {mp.nstr(min(evB), 3)}; "
      f"on the six far points alone {mp.nstr(min(evFar), 3)} (largest {mp.nstr(max(evFar), 3)})", flush=True)
gate("L2 with a quartet off the line the Pick matrix has a negative eigenvalue", min(evB) < 0)

# ------------------------------------------------------------------ M1
Xi = lambda z: xi(half + 1j*z)
x0, y0 = mp.mpf(5), mp.mpf('0.01')
E = lambda z: Xi(z) - 1j*mp.diff(Xi, z)
lhs = abs(E(x0 + 1j*y0))**2 - abs(E(x0 - 1j*y0))**2
Xr = lambda t: mp.re(Xi(t))
lag = mp.diff(Xr, x0)**2 - Xr(x0)*mp.diff(Xr, x0, 2)
print(f"      |E(x+iy)|^2 - |E(x-iy)|^2 = {mp.nstr(lhs, 8)};  -4y(Xi'^2 - Xi Xi'') = {mp.nstr(-4*y0*lag, 8)}", flush=True)
gate("M1 for E = Xi - i Xi' the boundary slope is MINUS the Laguerre expression", lhs < 0 and abs(lhs/(-4*y0*lag) - 1) < mp.mpf(10)**-3)

# ------------------------------------------------------------------ M2
W22 = mp.matrix(9, 9)
for j in range(9):
    for k in range(9):
        W22[j, k] = 4*mp.pi*sig**2*sum(mp.exp(-sig**2*g*g)*mp.cos(g*(cs[j] - cs[k])) for g in gam)
ev, vec = mp.eigsy(W22)
i0 = min(range(9), key=lambda i: ev[i])
c0 = [vec[j, i0] for j in range(9)]
contrib = [4*mp.pi*sig**2*mp.exp(-sig**2*g*g)*abs(sum(c*mp.exp(1j*g*cj) for c, cj in zip(c0, cs)))**2 for g in gam]
tot = sum(contrib)
w5 = 4*mp.pi*sig**2*mp.exp(-sig**2*gam[4]**2)
print(f"      lowest eigenvalue {mp.nstr(ev[i0], 4)}; shares of zeros 1..6: {[mp.nstr(c/tot, 3) for c in contrib[:6]]}; "
      f"fifth zero's weight {mp.nstr(w5, 3)}", flush=True)
gate("M2 x22's smallest eigenvalue is set by the family: four zeros cancelled, the fifth's weight left",
     sum(contrib[:3])/tot < mp.mpf('0.01') and (contrib[3] + contrib[4])/tot > mp.mpf('0.9') and mp.mpf(1)/20 < ev[i0]/w5 < 20)

# ------------------------------------------------------------------ M3
mp.mp.dps = 25
Phi = lambda u: mp.nsum(lambda n: 2*mp.pi*n*n*(2*mp.pi*n*n*mp.exp(2*u) - 3)*mp.exp(5*u/2 - mp.pi*n*n*mp.exp(2*u)), [1, 6])
PhiE = lambda u: Phi(abs(u))
Gs = lambda u, c: mp.exp(-(u - c)**2/(2*sig**2))
grid = mp.linspace(-3, 5, 1601)
du = grid[1] - grid[0]
phv = [PhiE(u) for u in grid]
Gm = mp.matrix(9, 9); b = mp.matrix(9, 1)
for j in range(9):
    gj = [Gs(u, cs[j]) for u in grid]
    b[j] = sum(p*g for p, g in zip(phv, gj))*du
    for k in range(9):
        Gm[j, k] = sig*mp.sqrt(mp.pi)*mp.exp(-(cs[j] - cs[k])**2/(4*sig**2))
coef = mp.lu_solve(Gm, b)
n2 = sum(p*p for p in phv)*du
rel = mp.sqrt(max(n2 - (b.T*coef)[0], 0)/n2)
print(f"      best L2 approximation of Phi by x22's nine Gaussians: relative error {mp.nstr(rel, 4)}", flush=True)
gate("M3 x22's nine Gaussians do not approximate Phi (relative error above 0.05)", rel > mp.mpf('0.05'))

print("\nALL PASS" if ok else "\nSOME FAIL")
