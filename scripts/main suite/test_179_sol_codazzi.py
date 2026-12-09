#!/usr/bin/env python3
"""
test_179 -- THE FOURTH LEG IS THE ORIGINAL CRITERION: direct Codazzi on Sol^3

The exclusion pincer uses three CHEAP NECESSARY conditions -- the branch gate
(det M < 0), Chern-Lashof (J < 2 pi^2) and the Alexandrov-Fenchel/a1 bound.  On
Sol^3 all three are silent: det M = +1 > 0 so the gate passes, M is indefinite
so AF does not apply, and Chern-Lashof is one-directional.

But none of those is the realizability criterion.  The criterion is

    F(g) = Cod( K~(g) ) ,      K~ = sqrt(det M) M^{-1},

and on the nondegenerate branch it is computable directly.  Gauss holds by
construction wherever det M > 0, so F(g) = 0 tests Codazzi alone.  Sol is on
that branch, so the criterion applies with no extra hypothesis.

MODEL.  Sol^3 with the standard left-invariant metric
    ds^2 = e^{2z} dx^2 + e^{-2z} dy^2 + dz^2 .

PRE-REGISTERED:
  P0  positive control: on the round S^3 the same pipeline returns Cod = 0.
  P1  background check on Sol: Ric = diag(0,0,-2) in the orthonormal frame,
      R = -2, M = diag(-1,-1,+1), det M = +1  (matching the Milnor computation).
  P2  the branch is nondegenerate (det M > 0) so K~ is defined, and
      adj(K~) = M identically, i.e. GAUSS HOLDS.
  P3  M is INDEFINITE, so the leaf would be non-convex: the AF/a1 leg is
      inapplicable and the gate is silent.  This is why the pincer fails.
  P4  the decisive one: Cod(K~) != 0 on Sol.  If so Sol is EXCLUDED by the
      framework's own criterion, cleanly, with no certificate needed.
"""
import sys
import sympy as sp

FAILURES = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAILURES.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""),
          flush=True)


def machinery(g, X, label):
    """Ric, R, M = -G (mixed), det M, K~ = sqrt(det M) M^-1 (mixed and lowered),
    and the Codazzi tensor of K~."""
    n = len(X)
    gi = g.inv()
    Gam = [[[sp.simplify(sum(gi[l, m] * (sp.diff(g[m, i], X[j])
                                         + sp.diff(g[m, j], X[i])
                                         - sp.diff(g[i, j], X[m]))
                             for m in range(n)) / 2)
             for j in range(n)] for i in range(n)] for l in range(n)]
    Ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            acc = 0
            for l in range(n):
                acc += sp.diff(Gam[l][i][j], X[l]) - sp.diff(Gam[l][i][l], X[j])
                for m in range(n):
                    acc += Gam[l][l][m] * Gam[m][i][j] - Gam[l][j][m] * Gam[m][i][l]
            Ric[i, j] = sp.simplify(acc)
    R = sp.simplify(sum(gi[i, j] * Ric[i, j] for i in range(n) for j in range(n)))
    Mmix = sp.simplify(-gi * (Ric - R * g / 2))          # M^a_b
    detM = sp.simplify(Mmix.det())
    Kmix = sp.simplify(sp.sqrt(detM) * Mmix.inv())       # K~^a_b
    Klow = sp.simplify(g * Kmix)                         # K~_ab
    # Codazzi: C_abc = nabla_a K_bc - nabla_b K_ac
    def cov(a, b, c):
        return (sp.diff(Klow[b, c], X[a])
                - sum(Gam[l][a][b] * Klow[l, c] for l in range(n))
                - sum(Gam[l][a][c] * Klow[b, l] for l in range(n)))
    C = {}
    for a in range(n):
        for b in range(n):
            for c in range(n):
                v = cov(a, b, c) - cov(b, a, c)
                # sympy.simplify alone returns FALSE NONZEROS here -- the corpus
                # records this trap. Expand trigonometrically first, then simplify.
                v = sp.simplify(sp.expand_trig(sp.expand(v)))
                if v != 0:
                    v = sp.simplify(sp.radsimp(sp.expand_trig(sp.expand(v))))
                if v != 0:
                    C[(a, b, c)] = v
    return dict(Ric=Ric, R=R, M=Mmix, detM=detM, K=Kmix, Klow=Klow, Cod=C, Gam=Gam,
                g=g, gi=gi, label=label)


# ================= P0: positive control, round S^3 =====================
print("=" * 72)
print("P0 -- POSITIVE CONTROL: round S^3, where Codazzi must vanish")
print("=" * 72)
chi, th, ph = sp.symbols('chi theta phi', real=True)
gS = sp.diag(1, sp.sin(chi) ** 2, sp.sin(chi) ** 2 * sp.sin(th) ** 2)
S = machinery(gS, [chi, th, ph], "round S^3")
print(f"  R = {S['R']},  det M = {S['detM']},  K~ = diag"
      f"({S['K'][0,0]}, {sp.simplify(S['K'][1,1])}, {sp.simplify(S['K'][2,2])})")
check("P0 Cod(K~) = 0 on the round S^3", len(S['Cod']) == 0,
      f"{len(S['Cod'])} nonzero components")

# ================= Sol^3 ==============================================
print()
print("=" * 72)
print("SOL^3 with ds^2 = e^{2z} dx^2 + e^{-2z} dy^2 + dz^2")
print("=" * 72)
x, y, z = sp.symbols('x y z', real=True)
gSol = sp.diag(sp.exp(2 * z), sp.exp(-2 * z), 1)
L = machinery(gSol, [x, y, z], "Sol^3")

print(f"  Ricci (mixed) = diag("
      f"{sp.simplify((L['gi']*L['Ric'])[0,0])}, "
      f"{sp.simplify((L['gi']*L['Ric'])[1,1])}, "
      f"{sp.simplify((L['gi']*L['Ric'])[2,2])})")
print(f"  R     = {L['R']}")
print(f"  M     = diag({sp.simplify(L['M'][0,0])}, {sp.simplify(L['M'][1,1])}, "
      f"{sp.simplify(L['M'][2,2])})")
print(f"  det M = {L['detM']}")

Rok = sp.simplify(L['R'] + 2) == 0
Mok = all(sp.simplify(L['M'][i, i] - v) == 0 for i, v in enumerate((-1, -1, 1)))
check("P1 Sol background matches the Milnor computation",
      Rok and Mok and sp.simplify(L['detM'] - 1) == 0,
      "R = -2, M = diag(-1,-1,+1), det M = +1")

# P2 -- Gauss holds by construction
adjK = sp.simplify(L['K'].adjugate())
check("P2 adj(K~) = M identically, so GAUSS HOLDS on the branch",
      sp.simplify(adjK - L['M']) == sp.zeros(3, 3),
      f"K~ = diag({sp.simplify(L['K'][0,0])}, {sp.simplify(L['K'][1,1])}, "
      f"{sp.simplify(L['K'][2,2])}); principal curvatures (-1,-1,+1)")

# P3 -- indefinite, hence the pincer is silent
eigs = sorted([sp.simplify(L['M'][i, i]) for i in range(3)], key=lambda v: float(v))
indef = eigs[0] < 0 and eigs[-1] > 0
check("P3 M is INDEFINITE, so the gate passes and AF is inapplicable", indef,
      f"eigenvalues {eigs}: two negative, one positive; det M > 0 but not convex")

# P4 -- the decisive test
print()
print("=" * 72)
print("P4 -- THE CRITERION ITSELF:  Cod(K~) on Sol")
print("=" * 72)
if L['Cod']:
    nm = ['x', 'y', 'z']
    for (a, b, c), v in sorted(L['Cod'].items()):
        print(f"  C_{nm[a]}{nm[b]}{nm[c]} = {v}")
    norm = sp.simplify(sum(v ** 2 for v in L['Cod'].values()))
    print(f"\n  sum of squares of the nonzero components = {norm}")
else:
    print("  Cod(K~) vanishes identically.")
check("P4 Cod(K~) != 0 on Sol: EXCLUDED by the criterion itself",
      len(L['Cod']) > 0,
      f"{len(L['Cod'])} nonzero components")

print()
print("=" * 72)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
READING.  The three-leg pincer is a set of cheap NECESSARY screens, and on Sol
all three are silent for stated reasons.  But the pincer was never the criterion.
On the nondegenerate branch the criterion is computable directly, Gauss holds by
construction, and Codazzi decides.

So the 'fourth leg' the atlas needs is not a new certificate.  It is the
operator the programme is built on, applied where the screens run out.  The
screens exist because they are cheap and apply to whole families at once; when
they fail, the fallback is F(g) = Cod(K~(g)) itself, at the cost of one
symbolic computation per geometry.

That also scopes the INDEF zone correctly: it is the region where the cheap
screens are exhausted, NOT a region of undecidability.  The maths paper's own
Section 3 Example lives there and is realizable; Sol lives there and is not.
Membership of the zone carries no information -- only the criterion does.
""")
sys.exit(1 if FAILURES else 0)
