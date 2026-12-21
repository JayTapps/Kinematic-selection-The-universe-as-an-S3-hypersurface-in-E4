"""x01 -- first checks for the running doc (10 Nov 2026).

Cheap identities only. Nothing here re-runs an archive test.
Each claim is stated in words before its gate. Prints PASS/FAIL per gate.
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# P1. Gauss count: (#Riemann components) - (#components of K) = n(n-3)(n+1)(n+2)/12.
#     Negative at n=2 (underdetermined), zero only at n=3, positive for n>=4.
n = sp.symbols('n')
diff = sp.factor(n**2*(n**2 - 1)/12 - n*(n + 1)/2)
gate("P1 Gauss count factors as n(n-3)(n+1)(n+2)/12",
     sp.simplify(diff - n*(n - 3)*(n + 1)*(n + 2)/12) == 0)
vals = {k: diff.subs(n, k) for k in range(2, 7)}
print("      n: excess =", vals)
gate("P1 sign pattern: <0 at n=2, =0 at n=3, >0 for n=4,5,6",
     vals[2] < 0 and vals[3] == 0 and all(vals[k] > 0 for k in (4, 5, 6)))

# P2. The ladder on the round leaf (derivation 34f-g):
#     E = W2/(4 pi G), S = W1/(4G), T = 3 W3/(2 pi W2), W_k = C(3,k) 2 pi^2 a^(3-k).
a, G = sp.symbols('a G', positive=True)
W = [sp.binomial(3, k)*2*sp.pi**2*a**(3 - k) for k in range(4)]
E, S, T = W[2]/(4*sp.pi*G), W[1]/(4*G), 3*W[3]/(2*sp.pi*W[2])
gate("P2 first law dE = T dS along the advance",
     sp.simplify(sp.diff(E, a) - T*sp.diff(S, a)) == 0)
gate("P2 E = 2TS (Smarr; Padmanabhan's equipartition form)", sp.simplify(E - 2*T*S) == 0)
gate("P2 S = pi E a, i.e. half of Bekenstein's 2 pi E R", sp.simplify(S - sp.pi*E*a) == 0)

# P3. Young-Laplace as the first Steiner step.
#     d(area)/da = integral of H: dW0/da = W1. A tension sigma on the leaf balanced by a
#     pressure difference eps across it is stationary at eps = sigma*H = 3 sigma/a
#     (Coleman's thin-wall radius a = 3 sigma/eps).
sig, eps = sp.symbols('sigma epsilon', positive=True)
gate("P3 Steiner step dW0/da = W1", sp.simplify(sp.diff(W[0], a) - W[1]) == 0)
V4 = sp.pi**2*a**4/2                      # enclosed 4-volume
gate("P3 dV4/da = W0 (the rung below the ladder)", sp.simplify(sp.diff(V4, a) - W[0]) == 0)
a_star = sp.solve(sp.diff(sig*W[0] - eps*V4, a), a)
gate("P3 stationary radius a = 3 sigma/eps, i.e. eps = sigma*H with H = 3/a",
     any(sp.simplify(r - 3*sig/eps) == 0 for r in a_star))

# P4. Ashtekar's generalized Wick transform (gr-qc/9511083): T = (i pi/2) * int K_a^i E^a_i.
#     One degree of freedom with {K, E} = 1: D = K*E generates dE/dt = E, dK/dt = -K,
#     a dilation of the triad. At t = i pi/2: E -> iE, K -> -iK.
#     And int K_a^i E^a_i = int (tr K) dV = W1 on a hypersurface.
K_, E_, t = sp.symbols('K E t')
D = K_*E_
flowE = sp.diff(D, K_)       # dE/dt = {E, D} with {K,E}=1 convention -> +E
flowK = -sp.diff(D, E_)      # dK/dt -> -K
gate("P4 D = K*E generates the dilation (dE/dt, dK/dt) = (E, -K)",
     flowE == E_ and flowK == -K_)
gate("P4 at t = i*pi/2 the dilation sends (E, K) to (iE, -iK)",
     sp.simplify(sp.exp(sp.I*sp.pi/2) - sp.I) == 0 and sp.simplify(sp.exp(-sp.I*sp.pi/2) + sp.I) == 0)
gate("P4 it is a quarter turn: four applications give the identity",
     sp.simplify(sp.exp(4*sp.I*sp.pi/2) - 1) == 0)

# P5. F = -ln Z of the conformally coupled scalar on the unit S^3 (leaf coupling xi = 1/8):
#     eigenvalues n^2 - 1/4 = (n - 1/2)(n + 1/2), multiplicity n^2.
#     Known value (Klebanov-Pufu-Safdi 2011): F = ln2/8 - 3 zeta(3)/(16 pi^2).
half, quarter = mp.mpf(1)/2, mp.mpf(1)/4
# sum_n n^2 (n+1/2)^-s = zeta(s-2,3/2) - zeta(s-1,3/2) + zeta(s,3/2)/4
# sum_n n^2 (n-1/2)^-s = zeta(s-2,1/2) + zeta(s-1,1/2) + zeta(s,1/2)/4
dZp = mp.zeta(-2, 1 + half, 1) - mp.zeta(-1, 1 + half, 1) + quarter*mp.zeta(0, 1 + half, 1)
dZm = mp.zeta(-2, half, 1) + mp.zeta(-1, half, 1) + quarter*mp.zeta(0, half, 1)
F = -half*(dZp + dZm)        # F = (1/2) sum n^2 ln(n^2 - 1/4), zeta-regularised
F_known = mp.log(2)/8 - 3*mp.zeta(3)/(16*mp.pi**2)
print("      F =", mp.nstr(F, 20), "  known =", mp.nstr(F_known, 20))
gate("P5 F(S^3, xi=1/8) = ln2/8 - 3 zeta(3)/(16 pi^2)", abs(F - F_known) < mp.mpf(10)**-30)
S1 = -mp.zeta(3)/(8*mp.pi**2)             # cell 26.7's one-leaf constant
gate("P5 cell 26.7's constant is zeta'(-2)/2", abs(S1 - mp.zeta(-2, 1, 1)/2) < mp.mpf(10)**-30)
gate("P5 in the archive's constants: F = ln2/8 + (3/2)*(one-leaf constant)",
     abs(F - (mp.log(2)/8 + mp.mpf(3)/2*S1)) < mp.mpf(10)**-30)

print("\nALL PASS" if ok else "\nSOME FAIL")
