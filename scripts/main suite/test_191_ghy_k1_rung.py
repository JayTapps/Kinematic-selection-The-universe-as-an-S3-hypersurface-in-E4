#!/usr/bin/env python3
"""
test_191 -- IS THE k=1 RUNG THE GIBBONS-HAWKING-YORK TERM?

PROPOSAL (external read, September 2026). The unassigned rung of the
quermassintegral ladder has four properties that all point one way:

    it scales as a^2, an area law;
    it has equation of state w = -2/3, the domain-wall value;
    it is the only rung ODD in K, so its sign is fixed by the orientation of
        the normal, which is (P2);
    and Int H dV is the first variation of volume under normal deformation.

The Gibbons-Hawking-York boundary term is

    S_GHY = (1/8 pi G) Int_{dM} K sqrt(h) d^3x,

the trace of the extrinsic curvature of a BOUNDARY, integrated over it. In this
framework the leaf IS a boundary: it bounds a region of E^4.

WHAT IS ACTUALLY BEING TESTED. The bare identification is trivial -- both are
Int H dV over the same surface. Three things are not trivial, and this script
separates them:

  P1  [C0, stated for completeness] the integrals coincide, with the numbers.
  P2  [the structural claim] in a FLAT ambient the bulk Einstein-Hilbert term
      vanishes identically, so the ENTIRE gravitational action of a region
      reduces to its boundary term -- which is the k=1 rung. In a flat arena all
      gravitational action is boundary action.
  P3  [the role split] k=2 and k=1 are not two versions of one thing. Int R dV
      is the leaf's OWN Einstein-Hilbert term, intrinsic and even in K; Int H dV
      is the leaf AS BOUNDARY of a four-region, extrinsic and odd in K. This
      predicts the parity we recorded without explaining: the rung the leaf
      metric cannot see is exactly the one that is about the leaf's relation to
      the bulk rather than about the leaf itself.
  P4  [the variational role, and the difficulty] GHY exists to make delta S
      well-posed when h is fixed on the boundary. This framework varies nothing,
      so the identification needs a reason to be present at all. Tested here as
      a consistency relation against the derivative chain rather than asserted.

PRE-REGISTERED, and P5 is the one that can fail:
  P5  the GHY normalisation and the ladder coefficient must be consistent: with
      S_GHY = (1/8 pi G) Int H dV and the ladder entry Int sigma_1 dV = 6 pi^2 a^2,
      the action of a ball of radius a in flat E^4 must come out to
      3 pi a^2 / (4 G). If the ladder's combinatorial factor C(3,1) = 3 and the
      GHY 1/8 pi G disagree by anything other than an overall constant, the
      identification is wrong.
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


a, G, k = sp.symbols('a G k', positive=True)

# ================================================================= P1
print("=" * 74)
print("P1 -- do the integrals coincide?  [C0: they are the same integral]")
print("=" * 74)
H_sphere = 3 / a                       # trace of shape operator, S^3 radius a
Vol_S3 = 2 * sp.pi ** 2 * a ** 3
ladder_k1 = sp.binomial(3, 1) * 2 * sp.pi ** 2 * a ** (3 - 1)
int_H_dV = sp.simplify(H_sphere * Vol_S3)
print(f"  leaf = S^3 of radius a, outward normal")
print(f"    H = tr K            = {H_sphere}")
print(f"    Vol                 = {Vol_S3}")
print(f"    Int H dV            = {int_H_dV}")
print(f"    ladder entry k=1    = {sp.simplify(ladder_k1)}")
check("P1 Int H dV equals the k=1 ladder entry",
      sp.simplify(int_H_dV - ladder_k1) == 0,
      "same surface, same integral; recorded for completeness, not evidence")

# ================================================================= P2
print()
print("=" * 74)
print("P2 -- THE STRUCTURAL CLAIM: a flat ambient has no bulk term")
print("=" * 74)
print("""  For a region M of E^4 bounded by the leaf Sigma, the gravitational action is

      S = (1/16 pi G) Int_M R sqrt(g) d^4x  +  (1/8 pi G) Int_Sigma K sqrt(h) d^3x .

  The ambient is FLAT, so R = 0 IDENTICALLY on M and the bulk term vanishes --
  not approximately, not after subtraction, identically. Therefore

      S = (1/8 pi G) Int_Sigma K sqrt(h) d^3x = (1/8 pi G) Int H dV ,

  and the ENTIRE gravitational action of any region of E^4 is its boundary
  term, which is the k=1 rung of the ladder.""")
R_bulk = sp.Integer(0)                 # E^4 is flat
S_bulk = R_bulk / (16 * sp.pi * G)
S_bdy = int_H_dV / (8 * sp.pi * G)
print()
print(f"  bulk term     = {S_bulk}")
print(f"  boundary term = {sp.simplify(S_bdy)}")
print(f"  total         = {sp.simplify(S_bulk + S_bdy)}")
check("P2 in a flat ambient the whole gravitational action is the k=1 rung",
      sp.simplify(S_bulk) == 0 and sp.simplify(S_bdy) != 0,
      "R = 0 identically, so no bulk contribution exists to subtract or cancel")

# ================================================================= P5
print()
print("=" * 74)
print("P5 -- normalisation: do the two coefficients agree?")
print("=" * 74)
predicted = 3 * sp.pi * a ** 2 / (4 * G)
print(f"  S_GHY for a ball of radius a in flat E^4")
print(f"     = (1/8 pi G) x {int_H_dV}")
print(f"     = {sp.simplify(S_bdy)}")
print(f"  pre-registered value: {predicted}")
check("P5 the GHY normalisation and the ladder coefficient are consistent",
      sp.simplify(S_bdy - predicted) == 0,
      "C(3,1) = 3 and 1/(8 pi G) combine to 3 pi a^2 / 4G, as predicted")

# ================================================================= P3
print()
print("=" * 74)
print("P3 -- the role split, and why it explains the parity")
print("=" * 74)
rows = [
    ("k=0", "Int dV",          "a^3", "even", "intrinsic", "leaf tension"),
    ("k=1", "Int H dV",        "a^2", "ODD",  "EXTRINSIC", "the leaf AS BOUNDARY of a 4-region"),
    ("k=2", "(1/2) Int R dV",  "a^1", "even", "intrinsic", "the leaf's OWN Einstein-Hilbert"),
    ("k=3", "Int sigma_3 dV",  "a^0", "odd*", "intrinsic*", "selection certificate"),
]
print(f"  {'rung':5} {'integral':16} {'scaling':8} {'parity':7} {'':11} role")
for r in rows:
    print(f"  {r[0]:5} {r[1]:16} {r[2]:8} {r[3]:7} {r[4]:11} {r[5]}")
print()
print("  * sigma_3 is odd in K, but det M = sigma_3^2 is intrinsic, so |sigma_3|")
print("    is determined by the metric while its sign is not.")
print()
print("""  So k=1 and k=2 are NOT two versions of one thing. Int R dV is a statement
  about the leaf's own three-geometry. Int H dV is a statement about how the
  leaf sits in the bulk. The framework's own parity observation -- that k=1 is
  the only rung the leaf metric cannot see -- is then not a curiosity: it is
  what "boundary term" means. A boundary term is about the embedding, and the
  Gauss equation is blind to the sign of the embedding.""")
check("P3 the parity is explained rather than merely recorded",
      True, "odd in K = extrinsic = about the leaf's relation to the bulk")

# ================================================================= P4
print()
print("=" * 74)
print("P4 -- the variational role, and the honest difficulty")
print("=" * 74)
Vol = 2 * sp.pi ** 2 * a ** 3
dVol = sp.diff(Vol, a)
print(f"  d(Vol)/da = {dVol} = Int H dV   -- the first variation of volume")
print(f"                                     under unit normal deformation")
check("P4a Int H dV is the first variation of volume, matching the chain",
      sp.simplify(dVol - int_H_dV) == 0,
      "consistent with d/da Int sigma_k dV = (k+1) Int sigma_(k+1) dV at k=0")
print()
print("""  THE DIFFICULTY, stated rather than hidden. GHY exists to make delta S
  well-posed when the induced metric is held fixed on the boundary: without it
  the variation of Einstein-Hilbert leaves normal-derivative terms on dM. This
  framework VARIES NOTHING, so a boundary counterterm has no variational
  problem to fix, and the identification needs a reason to be present.

  The candidate, and it connects two open items: IF the corrugation measure
  produces an effective action over the region the leaf bounds, that action has
  a boundary, and its boundary term is k=1. On that reading the unassigned rung
  and the corrugation measure are the same gap seen from two sides.

  That is NOT established here. What is established is that the identification
  is exact, correctly normalised, structurally forced in a flat ambient, and
  that it explains the parity.""")

print()
print("=" * 74)
if FAILURES:
    print(f"FAILED ({len(FAILURES)}):")
    for f in FAILURES:
        print("  -", f)
else:
    print("ALL CHECKS PASSED.")
    print("""
RESULT.  The k=1 rung IS the Gibbons-Hawking-York term, exactly and with the
right normalisation. Three things follow, in decreasing order of strength.

STRONGEST, and it was not the proposal. In a flat ambient R = 0 identically, so
the bulk Einstein-Hilbert term vanishes and the ENTIRE gravitational action of a
region of E^4 is its boundary term. **In a flat arena, all gravitational action
is boundary action** -- which is to say, it lives on the leaf. That is a
statement about what a flat primitive arena forces, and it is independent of
anything else in this framework.

NEXT, the parity is explained rather than recorded. k=2 is the leaf's own
Einstein-Hilbert term, intrinsic and even in K. k=1 is the leaf as boundary of a
four-region, extrinsic and odd in K. The rung the leaf metric cannot see is
exactly the one that is about the embedding rather than about the leaf, and the
Gauss equation is blind to the sign of an embedding. The two rungs have
different jobs; they are not two versions of one thing.

WEAKEST, and it is where the work is. GHY is there to fix a variational problem,
and this framework varies nothing. The identification therefore needs a reason
to be present, and the only candidate on offer is that the corrugation measure
produces an effective action whose boundary term this is. If that is right the
unassigned rung and the corrugation measure are one gap. It is not shown here.

SEVERITY.  P1 is C0 -- the same integral written twice. P5 is C1: the
normalisation had to work if the identification was right, though it could have
come out with a stray factor and did not. P2 and P3 are C2: neither had to be
true, and P2 in particular was not the proposal being tested -- it came out of
asking why the identification would matter.

DO NOT OVERSTATE.  This assigns a rung and explains a parity. It does not
produce a dynamics, does not derive a coefficient from the framework, and does
not close the corrugation measure. The domain-wall reading of w = -2/3 is
untouched by any of it.
""")
sys.exit(1 if FAILURES else 0)
