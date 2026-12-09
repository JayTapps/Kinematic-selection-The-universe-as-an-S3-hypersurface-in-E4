"""test_664 -- Polya's kernel is the one positive direction of the pairs-and-ignitions form.

Derivation §69.4; ledger row 171. From Fable's x26 K1-K2 (rh/fable_nov26, 16 November; Gemini's observation, checked
there), rewritten. Unconditional: it uses only that Phi's transform vanishes at every zero, which is a definition.

Notation (§54.10, §69.4). Even lift profiles f_j(v) = G(v - c_j) + G(v + c_j), G(v) = exp(-v^2/(2 sigma^2)),
sigma = 0.15, c_j = 0, 0.375, ..., 3. Transform fhat(r) = int f e^(irv) dv; A(f) = int f cosh(v/2) dv = fhat(i/2),
the pairing with the continuum. For even f, g with h = fhat ghat and k(v) = (1/2 pi) int h(r) cos(rv) dr,
    P(f, g) = k(0) ln pi - (1/2 pi) int h(r) Re psi(1/4 + ir/2) dr + 2 sum_n Lambda(n) n^(-1/2) k(ln n)
is the form built from the pairs (the Gamma part) and the ignitions alone; Weil's form is W = 2 A A - P.
Phi is Polya's kernel (§69.4), whose transform is Xi(r) = xi(1/2 + ir), and A(Phi) = xi(0) = 1/2.

Claims registered before the run:
 P1. P(Phi, f_j) = 2 A(Phi) A(f_j) for all nine profiles, from pairs and ignitions alone, to 1e-25.
 P2. P(Phi, Phi) = 2 A(Phi)^2 = 1/2, to 1e-25.
 P3. So P splits (symbolic): with f = c Phi + f_perp, c = A(f)/A(Phi), one has A(f_perp) = 0, P(Phi, f_perp) = 0,
     P(f, f) = 2 A(f)^2 + P(f_perp, f_perp), and W(f, f) = -P(f_perp, f_perp).

Run time: a few minutes (the transform mesh is 7680 points at 50 digits).
Exits 0 if every check passes, 1 otherwise.
"""
import sys

import mpmath as mp
import sympy as sp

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

nodes = mp.calculus.quadrature.GaussLegendre(mp.mp).calc_nodes(5, mp.mp.prec)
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

NMAX = 400
lam = {}
for p in range(2, NMAX + 1):
    if all(p % q for q in range(2, int(p**0.5) + 1)):
        pk = p
        while pk <= NMAX:
            lam[pk] = mp.log(p)
            pk *= p


def P_form(hvals, nmax=400):
    wh = [w*h for w, h in zip(wm, hvals)]
    k = lambda v: sum(a*mp.cos(r*v) for a, r in zip(wh, rm))/mp.pi
    arch = k(0)*mp.log(mp.pi) - sum(a*b for a, b in zip(wh, psi))/mp.pi
    return arch + 2*sum(L/mp.sqrt(n)*k(mp.log(n)) for n, L in lam.items() if n <= nmax)


fhat = [[2*sig*mp.sqrt(2*mp.pi)*g*mp.cos(r*c) for g, r in zip(gauss, rm)] for c in cs]
A = [2*sig*mp.sqrt(2*mp.pi)*mp.exp(sig**2/8)*mp.cosh(c/2) for c in cs]
A_Phi = mp.re(xi(mp.mpf(10)**-45))           # xi(0) = 1/2, taken just beside Gamma's pole

err1 = max(abs(P_form([x*f for x, f in zip(Xi_m, fhat[j])]) - 2*A_Phi*A[j]) for j in range(9))
print(f"      P(Phi, f_j) against 2 A(Phi) A(f_j): largest difference {mp.nstr(err1, 3)}", flush=True)
gate("P1 P(Phi, f) = 2 A(Phi) A(f) on all nine profiles, from pairs and ignitions alone", err1 < mp.mpf(10)**-25)
PPP = P_form([x*x for x in Xi_m], nmax=60)
print(f"      P(Phi, Phi) = {mp.nstr(PPP, 30)}", flush=True)
gate("P2 P(Phi, Phi) = 2 A(Phi)^2 = 1/2", abs(PPP - half) < mp.mpf(10)**-25 and abs(A_Phi - half) < mp.mpf(10)**-40)

# P3: the split, for a symmetric bilinear P with P(Phi, f) = 2 A(Phi) A(f)
aP, af, pff = sp.symbols('A_Phi A_f P_ff', real=True)
c = af/aP
Pphi_f = 2*aP*af
Pphi_phi = 2*aP**2
A_perp = af - c*aP
P_phi_perp = Pphi_f - c*Pphi_phi
P_perp_perp = pff - 2*c*Pphi_f + c**2*Pphi_phi
W_ff = 2*af**2 - pff
gate("P3 P splits: A(f_perp) = 0, P(Phi, f_perp) = 0, P(f,f) = 2A(f)^2 + P(f_perp,f_perp), W(f,f) = -P(f_perp,f_perp)",
     sp.simplify(A_perp) == 0 and sp.simplify(P_phi_perp) == 0
     and sp.simplify(pff - (2*af**2 + P_perp_perp)) == 0 and sp.simplify(W_ff + P_perp_perp) == 0)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
