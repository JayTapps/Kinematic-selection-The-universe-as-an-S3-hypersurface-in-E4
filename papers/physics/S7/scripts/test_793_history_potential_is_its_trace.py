"""test_793: S7 Proposition 5.2 and Theorem A(10). The tension's potential on a leaf's history,
V(gamma) = sqrt(det gamma) gamma^{mn} delta_{mn} = sqrt(det gamma) tr(gamma^{-1}), on m x m metrics gamma near delta.

Pre-registered checks (PASS criteria):
  P1  For gamma = I + eps h, h symmetric,
        V = m + (m/2 - 1) eps tr h + ((m - 4)/8) eps^2 ((tr h)^2 - 2 tr h^2) + O(eps^3),
      exactly: symbolic h for m = 2, 3, 4; exact rational random h for m = 5, ..., 8 (five each at m = 5, 6; two at m = 7, 8).
  P2  At m = 4, V(gamma) - tr(gamma) = O(|gamma - delta|^3): the eps and eps^2 coefficients of V(I + eps h) - tr(I + eps h)
      vanish identically (symbolic 4 x 4 h); for m = 3, 5, 6 the eps^2 coefficient of V is not a function of tr h
      (at h = E01 + E10, where tr h = 0, it is -(m - 4)/2, not 0).
  P3  Agreement with F1 (22): the eps^2 term equals (1 - m/4) Q with Q = h_mn h_mn - (1/2)(tr h)^2, for m = 2, ..., 8.
  P4  The statement is about gamma, not about how h enters: in the exponential variable gamma = exp(eps h), at m = 4,
      V(gamma) - tr(gamma) is again O(eps^3) (exact rational h, series in eps), while V(e^{eps h}) itself has the
      quadratic term (1/2) tr h^2 (so a "mass" read off-shell depends on the variable).
  P5  The third order at m = 4 is not zero: for h = diag(1, 0, 0, 0) the eps^3 coefficient of V - tr gamma is nonzero,
      so V = tr gamma holds to second order and no further.
  C1  Control: (tr h)^2 - 2 tr h^2 is not identically zero (h = diag(1, 0, ..., 0) gives -1), so for every m != 4
      the quadratic term is present.
  C2  Control: a wrong coefficient (m - 3)/8 in place of (m - 4)/8 fails P1 at m = 5.
Run: python3 -I test_793_history_potential_is_its_trace.py   (exit 0 iff every check passes)
"""
import sys
import random
import sympy as sp

results = []


def check(name, ok, detail):
    results.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


eps = sp.symbols('epsilon')


def sym_h(m):
    syms = {}
    H = sp.zeros(m, m)
    for i in range(m):
        for j in range(i, m):
            s = sp.Symbol(f'h{i}{j}')
            H[i, j] = s
            H[j, i] = s
    return H


def _coeffs(expr, order):
    """Coefficients c_0..c_{order-1} of a polynomial in eps."""
    P = sp.Poly(sp.expand(expr), eps)
    return [sp.expand(P.coeff_monomial(eps**k)) for k in range(order)]


def _sqrt_series(c, order):
    # s^2 = c with s_0 = 1 (c_0 = 1): s_k = (c_k - sum_{i=1}^{k-1} s_i s_{k-i}) / 2
    s = [sp.Integer(1)] + [0]*(order - 1)
    for k in range(1, order):
        s[k] = sp.expand((c[k] - sum(s[i]*s[k - i] for i in range(1, k)))/2)
    return s


def _inv_series(c, order):
    # q * c = 1 with c_0 = 1
    q = [sp.Integer(1)] + [0]*(order - 1)
    for k in range(1, order):
        q[k] = sp.expand(-sum(c[i]*q[k - i] for i in range(1, k + 1)))
    return q


def _mul(a, b, order):
    return [sp.expand(sum(a[i]*b[k - i] for i in range(k + 1))) for k in range(order)]


def V_series(H, order=3, gamma=None):
    """Truncated eps-series of sqrt(det G) tr(G^{-1}) = sqrt(det G) tr(adj G)/det G, G = I + eps H (or gamma),
    from the exact polynomials det G and tr adj G: only the Taylor series of sqrt and of 1/x are used."""
    m = H.shape[0]
    G = sp.eye(m) + eps*H if gamma is None else gamma
    d = _coeffs(G.det(method='berkowitz'), order)
    a = _coeffs(G.adjugate(method='berkowitz').trace(), order)
    S = _mul(_mul(_sqrt_series(d, order), _inv_series(d, order), order), a, order)
    return sum(S[k]*eps**k for k in range(order))


def predicted(H, c=None):
    m = H.shape[0]
    t1 = H.trace()
    t2 = (H*H).trace()
    cc = sp.Rational(m - 4, 8) if c is None else c
    return m + (sp.Rational(m, 2) - 1)*eps*t1 + cc*eps**2*(t1**2 - 2*t2)


def rand_h(m, rng):
    H = sp.zeros(m, m)
    for i in range(m):
        for j in range(i, m):
            v = sp.Rational(rng.randint(-5, 5), rng.randint(1, 4))
            H[i, j] = v
            H[j, i] = v
    return H


rng = random.Random(793)
ok1 = True
notes = []
for m in (2, 3, 4):
    H = sym_h(m)
    diff = sp.expand(V_series(H) - predicted(H))
    ok1 &= diff == 0
    notes.append(f"m={m} symbolic: {diff}")
for m in (5, 6, 7, 8):
    bad = 0
    reps = 5 if m <= 6 else 2
    for _ in range(reps):
        H = rand_h(m, rng)
        if sp.simplify(V_series(H) - predicted(H)) != 0:
            bad += 1
    ok1 &= bad == 0
    notes.append(f"m={m}: {reps - bad}/{reps} exact")
check("P1 V(I + eps h) = m + (m/2-1) eps tr h + ((m-4)/8) eps^2 ((tr h)^2 - 2 tr h^2) + O(eps^3)", ok1, "; ".join(notes))

H4 = sym_h(4)
G4 = sp.eye(4) + eps*H4
d4 = sp.expand(V_series(H4) - G4.trace())
quad_not_trace = []
for m in (3, 5, 6):
    # h = E01 + E10 has tr h = 0 and tr h^2 = 2: a function of tr h would give 0 at second order
    H = sp.zeros(m, m)
    H[0, 1] = H[1, 0] = 1
    quad_not_trace.append((m, sp.expand(V_series(H)).coeff(eps, 2)))
ok2 = d4 == 0 and all(v != 0 for _, v in quad_not_trace)
check("P2 at m = 4, V(gamma) = tr(gamma) + O(|gamma - delta|^3); elsewhere the second order is not a function of tr h",
      ok2, f"m = 4: V - tr gamma through eps^2 = {d4}; eps^2 coefficient at h = E01 + E10 (tr h = 0): {quad_not_trace}")

ok3 = True
for m in range(2, 9):
    H = sym_h(m) if m <= 4 else rand_h(m, rng)
    t1 = H.trace()
    Qf = sum(H[i, j]**2 for i in range(m) for j in range(m)) - sp.Rational(1, 2)*t1**2
    c2 = sp.expand(predicted(H).coeff(eps, 2))
    ok3 &= sp.expand(c2 - (1 - sp.Rational(m, 4))*Qf) == 0
check("P3 the eps^2 term is F1 (22)'s (1 - m/4) Q, Q = h.h - (tr h)^2/2", ok3, "m = 2, ..., 8")

# P4: exponential variable, exact rational h, m = 4
def expm_series(H, order=4):
    m = H.shape[0]
    E = sp.eye(m)
    term = sp.eye(m)
    for k in range(1, order):
        term = term*(eps*H)/k
        E = E + term
    return E


ok4 = True
quad_terms = []
for _ in range(4):
    H = rand_h(4, rng)
    G = expm_series(H)
    Vs = V_series(H, gamma=G)
    s = sp.expand(Vs - sum(_coeffs(G.trace(), 3)[k]*eps**k for k in range(3)))
    ok4 &= s == 0
    # V(e^{eps h}) = e^{eps tr h/2} tr e^{-eps h}: eps^2 coefficient = tr h^2/2 + (m/8 - 1/2)(tr h)^2, which is tr h^2/2 at m = 4
    quad_terms.append(sp.simplify(Vs.coeff(eps, 2) - (H*H).trace()/2))
    ok4 &= quad_terms[-1] == 0
check("P4 in gamma = exp(eps h), V - tr gamma is again O(eps^3) at m = 4; V's own eps^2 term is tr h^2 / 2",
      ok4, f"V(e^(eps h)) eps^2 coefficient minus tr h^2/2 = {quad_terms}")

h0 = sp.diag(1, 0, 0, 0)
G = sp.eye(4) + eps*h0
c3 = sp.expand(V_series(h0, order=4) - G.trace()).coeff(eps, 3)
check("P5 at m = 4 the agreement stops at second order", c3 != 0, f"eps^3 coefficient of V - tr gamma at h = diag(1,0,0,0): {c3}")

okc1 = True
for m in range(2, 9):
    hd = sp.diag(*([1] + [0]*(m - 1)))
    okc1 &= (hd.trace()**2 - 2*(hd*hd).trace()) == -1
check("C1 [control] (tr h)^2 - 2 tr h^2 = -1 at h = diag(1, 0, ...): the quadratic term is there for m != 4", okc1, "m = 2, ..., 8")

H = rand_h(5, rng)
wrong = sp.simplify(V_series(H) - predicted(H, c=sp.Rational(5 - 3, 8)))
check("C2 [control] the coefficient (m - 3)/8 fails at m = 5", wrong != 0, f"difference = {wrong}")

n_pass = sum(results)
print(f"\nSUMMARY: {n_pass} PASS, {len(results) - n_pass} FAIL")
sys.exit(0 if all(results) else 1)
