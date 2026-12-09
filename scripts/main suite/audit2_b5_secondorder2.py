"""
AUDIT 2 / BATCH 5 — independent re-derivation of the second-order l=1 residual.
(v2 — v1 had an audit-script bug, see lineage.)

Checks KS_second_order_dipole_findings.md sec 2:
    C^(2)_rthr = -2 sin(th) cos(th) cos^2(r) / sin^4(r)
plus C_rthth, C_rphph, C_thphph, and that O(eps^1) vanishes.

Chain: leaf 3-metric -> M = -G -> Ktilde = sqrt(det M) M^-1 -> Codazzi,
carried as an explicit eps-polynomial truncated at order 2 at every step.

Correction lineage (audit-script errors, NOT document errors):
  - 2026-07-29 v1: trunc() applied .coeff(eps,k) to 1/(1+eps*cos th)^2, an
    unexpanded rational, which does not return series coefficients. Background
    came out R = 2/sin^2 r instead of 6. This is the SAME failure the source
    document's own lineage records (sp.together before .coeff). Caught by the
    background assertion, which is why it is there.
    Fix: every non-polynomial step (metric inverse, matrix inverse, sqrt) is
    now done by explicit truncated expansion, and trunc() is self-tested.
"""
import sympy as sp

r, th = sp.symbols('r theta', positive=True)
eps = sp.Symbol('epsilon')
X = [r, th, sp.Symbol('phi')]
N, ORD = 3, 2


def trunc(e):
    """Truncate a POLYNOMIAL-in-eps scalar to O(eps^2). Expand first."""
    e = sp.expand(e)
    return sum(e.coeff(eps, k) * eps**k for k in range(ORD + 1))


def tmat(Mx):
    return sp.Matrix(N, N, lambda i, j: trunc(Mx[i, j]))


# --- self-test of the truncator against a known series --------------------
_t = trunc(sp.expand(sp.series(1 / (1 + eps), eps, 0, 3).removeO()))
assert sp.simplify(_t - (1 - eps + eps**2)) == 0, "truncator self-test failed"

# ---- leaf metric: pure lapse dipole, naive straight-line extension -------
c = sp.cos(th)
A2 = (1 + eps * c)**2                      # g_rr
Phi2 = sp.sin(r)**2
g = sp.diag(sp.expand(A2), Phi2, Phi2 * sp.sin(th)**2)

# exact inverse of g_rr by binomial expansion (NOT .coeff on a rational)
inv_A2 = 1 - 2 * eps * c + 3 * eps**2 * c**2
ginv = sp.diag(inv_A2, 1 / Phi2, 1 / (Phi2 * sp.sin(th)**2))
assert sp.simplify(trunc(sp.expand(g[0, 0] * ginv[0, 0])) - 1) == 0, "ginv wrong"

# ---- Christoffels --------------------------------------------------------
dg = [[[sp.diff(g[i, j], X[k]) for k in range(N)] for j in range(N)] for i in range(N)]
Gam = [[[trunc(sum(ginv[l, m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m])
                   for m in range(N)) / 2)
         for j in range(N)] for i in range(N)] for l in range(N)]

# ---- Ricci / Einstein ----------------------------------------------------
Ric = sp.zeros(N, N)
for i in range(N):
    for j in range(N):
        s = 0
        for l in range(N):
            s += sp.diff(Gam[l][i][j], X[l]) - sp.diff(Gam[l][i][l], X[j])
            for m in range(N):
                s += Gam[l][l][m] * Gam[m][i][j] - Gam[l][j][m] * Gam[m][i][l]
        Ric[i, j] = trunc(s)

Rs = trunc(sum(ginv[i, j] * Ric[i, j] for i in range(N) for j in range(N)))
Mlow = tmat(-(Ric - Rs * g / 2))
# work in MIXED form: M^a_b -- this is the index position in which the corpus
# statement "M0 = I" and "eigenvalues m_i" are the invariant ones.
M = tmat(ginv * Mlow)

# ---- background sanity BEFORE anything downstream is used ---------------
R0 = sp.simplify(Rs.coeff(eps, 0))
M0 = sp.simplify(M.subs(eps, 0) - sp.eye(N))
print("background:  R =", R0, " | M^a_b - I =",
      "zero" if M0.is_zero_matrix else "NONZERO")
assert R0 == 6 and M0.is_zero_matrix, "background wrong - stop"

# ---- Ktilde = sqrt(det M) * M^-1 (mixed), by truncated expansion --------
M1 = sp.Matrix(N, N, lambda i, j: sp.expand(M[i, j]).coeff(eps, 1))
M2 = sp.Matrix(N, N, lambda i, j: sp.expand(M[i, j]).coeff(eps, 2))
Minv = tmat(sp.eye(N) - eps * M1 + eps**2 * (M1 * M1 - M2))
assert sp.simplify(tmat(M * Minv) - sp.eye(N)).is_zero_matrix, "Minv wrong"

detM = trunc(M.det())
d1, d2 = sp.expand(detM).coeff(eps, 1), sp.expand(detM).coeff(eps, 2)
sq = 1 + eps * d1 / 2 + eps**2 * (d2 / 2 - d1**2 / 8)
Kmix = tmat(sq * Minv)
# lower the index: K_ab = g_ac K^c_b   (K0 = gamma, the umbilic round leaf)
K = tmat(g * Kmix)
K0 = sp.simplify(K.subs(eps, 0) - g.subs(eps, 0))
assert K0.is_zero_matrix, "K0 should be gamma"
print("K(eps=0) = gamma (umbilic round leaf): PASS")

# ---- Codazzi  C_ajk = grad_a K_jk - grad_j K_ak -------------------------
def cod(a, j, k):
    t = sp.diff(K[j, k], X[a]) - sp.diff(K[a, k], X[j])
    for m in range(N):
        t += (-Gam[m][a][j] * K[m, k] - Gam[m][a][k] * K[j, m]
              + Gam[m][j][a] * K[m, k] + Gam[m][j][k] * K[a, m])
    return trunc(t)


claims = {
    "C_rthr":   (0, 1, 0, -2 * sp.sin(th) * sp.cos(th) * sp.cos(r)**2 / sp.sin(r)**4),
    "C_rthth":  (0, 1, 1, -sp.sin(th)**2 * sp.cos(r) / sp.sin(r)**3),
    "C_rphph":  (0, 2, 2,  sp.sin(th)**4 * sp.cos(r) / sp.sin(r)**3),
    "C_thphph": (1, 2, 2, -2 * sp.sin(th)**3 * sp.cos(th) / sp.tan(r)**2),
}

print("\n%-10s %-11s %-13s %s" % ("component", "O(eps^1)", "O(eps^2)", "verdict"))
res = {}
for name, (a, j, k, claimed) in claims.items():
    C = cod(a, j, k)
    c1 = sp.simplify(sp.expand(C).coeff(eps, 1))
    c2 = sp.expand(C).coeff(eps, 2)
    res[name] = c2
    ok1 = (c1 == 0)
    ok2 = all(sp.simplify((c2 - claimed).subs(r, rv)) == 0
              for rv in [sp.pi / 3, sp.pi / 4, 2 * sp.pi / 5])
    print("%-10s %-11s %-13s %s" % (name, "0" if ok1 else "NONZERO",
                                    "match" if ok2 else "MISMATCH",
                                    "PASS" if ok1 and ok2 else "FAIL"))

# ---- is the second-order response pure l=2 in theta? --------------------
# project C_rthr's angular part onto sin(th)*P_l'(cos th) content:
# claimed mechanism (l=1)x(l=1) -> l=0 + l=2, l=0 killed by the gradient.
u = sp.Symbol('u')
ang = sp.simplify(res["C_rthr"] / (-2 * sp.cos(r)**2 / sp.sin(r)**4))
print("\nangular part of C^(2)_rthr :", sp.simplify(ang), " (= sin th cos th)")
print("d/dth of P_2(cos th) = -3 sin th cos th  ->  pure l=2 gradient: ",
      sp.simplify(ang + sp.diff(sp.legendre(2, sp.cos(th)), th) / 3) == 0)
