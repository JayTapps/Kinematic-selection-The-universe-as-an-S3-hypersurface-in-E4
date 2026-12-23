"""test_699 -- the levels matter: on the bare spectrum the pairs-and-ignitions form loses its signature.

Derivation §69.5 ("The levels matter"), §54.5; ledger rows 53 and 165. The RH draft's Section 4.3 states: move the
ignitions from the conformal levels ln n to the bare spectrum ln sqrt(n^2 - 1), weights unchanged, and on nine even
Gaussian profiles P goes from one positive eigenvalue to five. Fable's x26 (rh/fable_nov26/scripts, K3 and K4)
printed those counts but gated only "at least two"; this test gates the exact counts and their stability.

Notation, as test_664 and x26. Even lift profiles f_j(v) = G(v - c_j) + G(v + c_j), G(v) = exp(-v^2/(2 sigma^2)),
sigma = 0.15, c_j = 0, 0.375, ..., 3. For even f, g with h = fhat ghat and k(v) = (1/2 pi) int h(r) cos(rv) dr,
    P(f, g) = k(0) ln pi - (1/2 pi) int h(r) Re psi(1/4 + ir/2) dr + 2 sum_n Lambda(n) n^(-1/2) k(pos(n)),
with pos(n) = ln n (the conformal levels) or pos(n) = ln sqrt(n^2 - 1) (the bare spectrum, the one that fixes G,
row 165). For two such profiles k is a sum of four Gaussians in closed form.

Claims registered before the run:
 P1. Conformal levels: the 9 x 9 matrix of P has exactly one positive eigenvalue and eight negative, and
     P = 2 A A^T - W(zeros) with W from the first 30 zeros, to 1e-30 (Theorem 4.1 of the draft; row 171).
 P2. Bare spectrum, weights unchanged: exactly five positive eigenvalues and four negative.
 P3. The count is not a truncation or rounding effect: with the ignitions summed to n = 16000 instead of 8000 both
     counts are unchanged and every eigenvalue moves by less than 1e-20; the smallest eigenvalue in absolute value
     on the bare spectrum exceeds 1e-3.
 P4. A second family (sigma = 0.2, c_j = 0, 0.3, ..., 2.4): one positive eigenvalue on the levels, more than one on
     the bare spectrum.
 C1. Control: the bare spectrum shifts each ignition by (1/2) ln(1 - n^-2), at most 0.144 (n = 2). Shifting every
     ignition by a constant 0.144 instead (pos(n) = ln n - 0.144) also breaks the signature, so P2 is a statement
     about where the ignitions sit, not about the weights.

Exits 0 if every check passes, 1 otherwise.
"""
import sys

import mpmath as mp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name, flush=True)


nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(5, mp.mp.prec)
rm, wm = [], []
PW = mp.mpf('0.5')
for p in range(160):
    for x, w in nodes:
        rm.append(p*PW + (x + 1)*PW/2)
        wm.append(w*PW/2)
psi = [mp.re(mp.digamma(mp.mpf(1)/4 + 1j*r/2)) for r in rm]
print(f"      mesh: {len(rm)} points to r = 80", flush=True)


def von_mangoldt(nmax):
    lam = {}
    for p in range(2, nmax + 1):
        if all(p % q for q in range(2, int(p**0.5) + 1)):
            pk = p
            while pk <= nmax:
                lam[pk] = mp.log(p)
                pk *= p
    return lam


LAM16 = von_mangoldt(16000)
LEVELS = lambda n: mp.log(n)
BARE = lambda n: mp.log(n*n - 1)/2


def P_matrix(sig, cs, pos, nmax):
    m = len(cs)
    fhat = [[2*sig*mp.sqrt(2*mp.pi)*mp.exp(-sig**2*r*r/2)*mp.cos(r*c) for r in rm] for c in cs]
    lam = [(n, L) for n, L in LAM16.items() if n <= nmax]
    M = mp.matrix(m, m)
    for j in range(m):
        for k in range(j, m):
            wh = [w*a*b for w, a, b in zip(wm, fhat[j], fhat[k])]
            kk = lambda v: sig*mp.sqrt(mp.pi)*sum(mp.exp(-(v - e1*cs[j] - e2*cs[k])**2/(4*sig**2))
                                                  for e1 in (1, -1) for e2 in (1, -1))
            arch = kk(0)*mp.log(mp.pi) - sum(a*b for a, b in zip(wh, psi))/mp.pi
            M[j, k] = M[k, j] = arch + 2*sum(L/mp.sqrt(n)*kk(pos(n)) for n, L in lam)
    return M, fhat


def counts(ev):
    return sum(1 for v in ev if v > 0), sum(1 for v in ev if v < 0)


sig = mp.mpf('0.15')
cs = [mp.mpf('0.375')*j for j in range(9)]

# P1
Pm, fhat = P_matrix(sig, cs, LEVELS, 8000)
A = [2*sig*mp.sqrt(2*mp.pi)*mp.exp(sig**2/8)*mp.cosh(c/2) for c in cs]
gam = [mp.zetazero(j).imag for j in range(1, 31)]
fz = [[2*sig*mp.sqrt(2*mp.pi)*mp.exp(-sig**2*g*g/2)*mp.cos(g*c) for g in gam] for c in cs]
errW = max(abs(2*A[j]*A[k] - Pm[j, k] - 2*sum(a*b for a, b in zip(fz[j], fz[k]))) for j in range(9) for k in range(9))
ev1 = mp.eigsy(Pm, eigvals_only=True)
print(f"      levels ln n: eigenvalues {[mp.nstr(v, 3) for v in ev1]}", flush=True)
print(f"      P = 2 A A^T - W(30 zeros): largest difference {mp.nstr(errW, 3)}", flush=True)
gate("P1 on the conformal levels P has exactly one positive eigenvalue, eight negative; P = 2AA^T - W",
     counts(ev1) == (1, 8) and errW < mp.mpf(10)**-30)

# P2
Pb, _ = P_matrix(sig, cs, BARE, 8000)
ev2 = mp.eigsy(Pb, eigvals_only=True)
print(f"      bare spectrum ln sqrt(n^2 - 1): eigenvalues {[mp.nstr(v, 3) for v in ev2]}", flush=True)
gate("P2 on the bare spectrum, weights unchanged, P has exactly five positive eigenvalues, four negative",
     counts(ev2) == (5, 4))

# P3
ev1b = mp.eigsy(P_matrix(sig, cs, LEVELS, 16000)[0], eigvals_only=True)
ev2b = mp.eigsy(P_matrix(sig, cs, BARE, 16000)[0], eigvals_only=True)
move = max(max(abs(a - b) for a, b in zip(ev1, ev1b)), max(abs(a - b) for a, b in zip(ev2, ev2b)))
smallest = min(abs(v) for v in ev2)
print(f"      ignitions to 16000: counts {counts(ev1b)}, {counts(ev2b)}; largest eigenvalue move {mp.nstr(move, 3)};"
      f" smallest |eigenvalue| on the bare spectrum {mp.nstr(smallest, 3)}", flush=True)
gate("P3 counts unchanged with ignitions to 16000, eigenvalues stable to 1e-20, none near zero",
     counts(ev1b) == (1, 8) and counts(ev2b) == (5, 4) and move < mp.mpf(10)**-20 and smallest > mp.mpf(10)**-3)

# P4
sig2 = mp.mpf('0.2')
cs2 = [mp.mpf('0.3')*j for j in range(9)]
e1 = mp.eigsy(P_matrix(sig2, cs2, LEVELS, 8000)[0], eigvals_only=True)
e2 = mp.eigsy(P_matrix(sig2, cs2, BARE, 8000)[0], eigvals_only=True)
print(f"      second family (sigma 0.2, step 0.3): levels {counts(e1)}, bare {counts(e2)}", flush=True)
gate("P4 second family: one positive eigenvalue on the levels, more than one on the bare spectrum",
     counts(e1)[0] == 1 and counts(e2)[0] > 1)

# C1
ec = mp.eigsy(P_matrix(sig, cs, lambda n: mp.log(n) - mp.mpf('0.144'), 8000)[0], eigvals_only=True)
print(f"      control, every ignition moved by 0.144: counts {counts(ec)}", flush=True)
gate("C1 control: moving the ignitions off ln n by a constant also breaks the signature", counts(ec)[0] > 1)

print("\nOVERALL: PASS" if ok else "\nOVERALL: FAIL")
sys.exit(0 if ok else 1)
