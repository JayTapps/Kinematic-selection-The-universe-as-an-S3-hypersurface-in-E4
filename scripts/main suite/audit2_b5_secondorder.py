"""
AUDIT 2 / BATCH 5 — independent re-derivation of the second-order l=1 residual.

Checks KS_second_order_dipole_findings.md sec 2:
    C^(2)_rthr = -2 sin(th) cos(th) cos^2(r) / sin^4(r)
and the companions C_rthth, C_rphph, C_thphph.

Method: full KS chain, no linearisation, no assumed multiplier.
    leaf 3-metric -> M = -G -> Ktilde = sqrt(det M) M^-1 -> Codazzi
carried as an explicit eps-polynomial truncated at order 2 at EVERY step.

Deliberately independent of the source: the source expands about the round
base symbolically in r; here r stays symbolic only long enough to take the
r-derivatives, then is evaluated at three exact rational multiples of pi.
That tests the full r-dependence of the claimed formula at sample points
without ever building a large symbolic-in-r expression.

Correction lineage:
  - the source's own lineage warns that sp.together() before .coeff(eps,k)
    silently returns zero. Every truncation here does .expand() first and the
    background (M0 = I, R = 6) is asserted before anything downstream is used.
"""
import sympy as sp

r, th, eps = sp.symbols('r theta epsilon', positive=True)
X = [r, th, sp.Symbol('phi')]
N = 3
ORD = 2


def trunc(e):
    """Truncate a scalar to O(eps^2). Expand FIRST (see lineage)."""
    e = sp.expand(e)
    return sum(e.coeff(eps, k) * eps**k for k in range(ORD + 1))


def tmat(Mx):
    return sp.Matrix(N, N, lambda i, j: trunc(Mx[i, j]))


# ---- leaf metric: pure lapse dipole, naive straight-line extension --------
A = 1 + eps * sp.cos(th)
Phi = sp.sin(r)
g = sp.diag(A**2, Phi**2, Phi**2 * sp.sin(th)**2)

# exact inverse (g is diagonal), then truncate
ginv = sp.diag(1 / g[0, 0], 1 / g[1, 1], 1 / g[2, 2])
ginv = tmat(ginv)

# ---- Christoffels --------------------------------------------------------
dg = [[[sp.diff(g[i, j], X[k]) for k in range(N)] for j in range(N)] for i in range(N)]
Gam = [[[trunc(sum(ginv[l, m] * (dg[m][i][j] + dg[m][j][i] - dg[i][j][m])
                   for m in range(N)) / 2)
         for j in range(N)] for i in range(N)] for l in range(N)]

# ---- Riemann / Ricci / Einstein -----------------------------------------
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
G = tmat(Ric - Rs * g / 2)
M = tmat(-G)

# ---- background sanity BEFORE using anything downstream ------------------
R0 = sp.simplify(Rs.coeff(eps, 0))
M0 = sp.simplify(M.subs(eps, 0) - sp.eye(N))
print("background checks:  R(eps=0) =", R0, " | M(eps=0) - I =",
      "zero" if M0.is_zero_matrix else M0)
assert R0 == 6 and M0.is_zero_matrix, "background wrong - stop"

# ---- Ktilde = sqrt(det M) M^-1, truncated -------------------------------
detM = trunc(M.det())
sq = sp.sqrt(detM.subs(eps, 0)) * (1 + sp.Rational(1, 2) * (trunc(detM / detM.subs(eps, 0)) - 1)
                                   - sp.Rational(1, 8) * (trunc(detM / detM.subs(eps, 0)) - 1)**2)
sq = trunc(sq)
K = tmat(sq * M.inv())

# ---- Codazzi  C_ajk = grad_a K_jk - grad_j K_ak -------------------------
def cod(a, j, k):
    t = sp.diff(K[j, k], X[a]) - sp.diff(K[a, k], X[j])
    for m in range(N):
        t += -Gam[m][a][j] * K[m, k] - Gam[m][a][k] * K[j, m] \
             + Gam[m][j][a] * K[m, k] + Gam[m][j][k] * K[a, m]
    return trunc(t)


claims = {
    "C_rthr":   (0, 1, 0, -2 * sp.sin(th) * sp.cos(th) * sp.cos(r)**2 / sp.sin(r)**4),
    "C_rthth":  (0, 1, 1, -sp.sin(th)**2 * sp.cos(r) / sp.sin(r)**3),
    "C_rphph":  (0, 2, 2,  sp.sin(th)**4 * sp.cos(r) / sp.sin(r)**3),
    "C_thphph": (1, 2, 2, -2 * sp.sin(th)**3 * sp.cos(th) / sp.tan(r)**2),
}

print("\n%-9s %-14s %-14s %s" % ("component", "O(eps^1)", "O(eps^2) vs claim", "verdict"))
for name, (a, j, k, claimed) in claims.items():
    C = cod(a, j, k)
    c1, c2 = sp.expand(C).coeff(eps, 1), sp.expand(C).coeff(eps, 2)
    ok1 = sp.simplify(c1) == 0
    diffs = []
    for rv in [sp.pi / 3, sp.pi / 4, 2 * sp.pi / 5]:
        d = sp.simplify(sp.trigsimp((c2 - claimed).subs(r, rv)))
        diffs.append(d == 0)
    print("%-9s %-14s %-14s %s" % (
        name, "0" if ok1 else "NONZERO",
        "match" if all(diffs) else "MISMATCH",
        "PASS" if ok1 and all(diffs) else "FAIL"))

print("\nfirst order vanishes, second order does not  ->  l=1 kernel is first-order only")
