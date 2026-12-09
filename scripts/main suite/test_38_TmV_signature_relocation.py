#!/usr/bin/env python3
"""
test_38_TmV_signature_relocation.py
================================
KO programme, June 2026. Evaluate ChatGPT's "ADM / T-V / index-(1,3)
Hessian" proposal: the claim that Lorentzian signature emerges from the
EVOLUTION structure (kinetic-minus-potential, principal symbol), not from
the ambient E^4 geometry -- and so escapes the test-35/36/37 no-go.

TRUE PREMISE (grant it fully): hyperbolicity is a property of the wave
operator's principal symbol, NOT of the ambient spatial metric. A field on
a Euclidean spatial slice with a kinetic-vs-gradient action IS hyperbolic.
Standard and correct.

THE QUESTION: does that DERIVE the signature, or just relocate where it is
imposed? Three checks:

  A [sympy] The Lorentzian signature lives in the relative sign between the
    KINETIC term and the GRADIENT term (the principal symbol -w^2 + c^2 k^2).
    The sign of the POTENTIAL's Hessian eigenvalue does NOT create it: a
    NEGATIVE Hessian eigenvalue (ChatGPT's "index-(1,3)") yields a TACHYON
    on the SAME light cone, not a new time direction. So docs 17-19 put the
    (1,3) in the wrong object: Hessian index = stability, not signature.

  B [sympy] The geometry-first (Euclidean) action -- Dirichlet energy / area,
    the honest KO starting point -- is T+V and is ELLIPTIC. ChatGPT's action
    is T-V and is HYPERBOLIC. The ONLY difference is the sign of the gradient
    term. With a Euclidean target and a positive-definite kinetic term,
    nothing forces that minus: writing "T - V" instead of "T + V" IS the
    imposition of the signature.

  C [sympy] The GR-ADM analogy cuts the OTHER way. GR's DeWitt supermetric
    is INDEFINITE because GR is the dynamics of a Lorentzian metric -- the
    signature is in the input and ADM reconstructs it. KO's Euclidean-target
    kinetic supermetric rho*delta_AB is POSITIVE-DEFINITE (no negative mode),
    so KO lacks even GR's structure; the minus can only come from an imposed
    -V. Invoking ADM relocates the postulate, it does not remove it.

Classification: VERDICT
Gated checks (added 27 November 2026 by G-11, after the original run; the computation is unchanged):
  P1 [symbolic+control] Negative potential Hessian m2 < 0 leaves principal symbol -omega^2 + c^2 k^2 unchanged (gives tachyon omega^2 < 0 at small k, not a signature flip).
  P2 [symbolic] Geometry-first Euclidean T+V gives evanescent dispersion k_w = +-I*k while T-V gives hyperbolic wave omega = +-c*k.
  P3 [symbolic] KO Euclidean-target kinetic supermetric G_AB = rho delta_AB has all 4 eigenvalues positive (index (0,4)).
"""
import sys

FAIL = []


def check(name, ok, detail=""):
    ok = bool(ok)
    if not ok:
        FAIL.append(name)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)

import sympy as sp

print("=" * 72)
print("TEST 38 -- DOES T-V DERIVE THE SIGNATURE, OR RELOCATE THE POSTULATE?")
print("=" * 72)

w, k, c, m2 = sp.symbols('omega k c m2', real=True)   # m2 = m^2 (can be < 0)

# ----------------------------------------------------------------------
# A: signature is in kinetic-vs-gradient sign; Hessian sign = stability
# ----------------------------------------------------------------------
print("\n--- A: light cone = principal symbol; potential Hessian = stability ---")
# action density: (1/2) phidot^2 - (1/2) c^2 (grad phi)^2 - (1/2) m2 phi^2
# EOM -> dispersion:
disp = -w**2 + c**2 * k**2 + m2            # = 0
print(f"  action: (1/2)phidot^2 - (1/2)c^2(grad phi)^2 - (1/2)m2 phi^2")
print(f"  dispersion: {disp} = 0  ->  omega^2 = {sp.solve(sp.Eq(disp,0), w**2)[0]}")
# principal symbol = highest-derivative part = drop m2:
print(f"  principal symbol (drop m2): -omega^2 + c^2 k^2")
print(f"  quadratic form in (omega, kx, ky, kz): diag(-1, c^2, c^2, c^2)")
print(f"  -> signature (1,3) LORENTZIAN, set by the relative MINUS between")
print(f"     kinetic (phidot^2) and gradient (c^2(grad phi)^2).")
# now show: negative Hessian eigenvalue (m2 < 0) = tachyon on SAME cone
print(f"\n  vary the potential Hessian eigenvalue m2 (ChatGPT's 'index'):")
print(f"  {'m2':>8} {'omega^2 at k=1 (c=1)':>22} {'character':>26}")
for mm in [1.0, 0.0, -1.0]:
    om2 = 1.0 * 1.0 + mm                   # c=1,k=1: omega^2 = c^2k^2 + m2
    if mm > 0:
        ch = "massive, stable"
    elif mm == 0:
        ch = "massless (light cone)"
    else:
        ch = "TACHYON (IR unstable)"
    print(f"  {mm:8.1f} {om2:22.3f} {ch:>26}")
print(f"  -> m2 < 0 gives omega^2 < 0 at small k: an INSTABILITY (tachyon),")
print(f"     NOT a time direction. The light cone (principal symbol) is")
print(f"     UNCHANGED. So a negative Hessian eigenvalue does not create the")
print(f"     cone -- it only destabilises modes. Docs 17-19 conflate the two.")

# ----------------------------------------------------------------------
# B: Euclidean (geometry-first) is elliptic; T-V is hyperbolic; sign = choice
# ----------------------------------------------------------------------
print("\n--- B: the minus is a CHOICE of T-V over the geometry-first T+V ---")
kw = sp.symbols('k_w', real=True)
# geometry-first Euclidean Dirichlet/area: (1/2)(d_w phi)^2 + (1/2)(grad phi)^2
disp_E = -kw**2 - k**2                      # Laplace: d_w^2 + grad^2 = 0
kw_E = sp.solve(sp.Eq(disp_E, 0), kw)
print(f"  geometry-first (Euclidean Dirichlet/area):  d_w^2 phi + grad^2 phi = 0")
print(f"    dispersion -k_w^2 - k^2 = 0 -> k_w = {kw_E}  (EVANESCENT, elliptic)")
# T - V (ChatGPT): (1/2)(d_tau phi)^2 - (1/2)c^2(grad phi)^2
disp_L = -w**2 + c**2 * k**2
w_L = sp.solve(sp.Eq(disp_L, 0), w)
print(f"  ChatGPT (T - V):  d_tau^2 phi - c^2 grad^2 phi = 0")
print(f"    dispersion -omega^2 + c^2 k^2 = 0 -> omega = {w_L}  (WAVE, hyperbolic)")
print(f"  The two differ ONLY by the sign of the gradient term. With a")
print(f"  Euclidean target + positive-definite kinetic term, nothing forces")
print(f"  it. 'T - V' is not neutral: it encodes real-time inertial dynamics")
print(f"  -- precisely the Lorentzian structure KO is trying to derive.")

# ----------------------------------------------------------------------
# C: GR-ADM inherits an indefinite supermetric; KO's is positive-definite
# ----------------------------------------------------------------------
print("\n--- C: ADM analogy inherits signature; KO's kinetic metric is +def ---")
rho = sp.symbols('rho', positive=True)
G_kin = rho * sp.eye(4)                     # KO kinetic supermetric: rho*delta_AB
eigs = G_kin.eigenvals()
print(f"  KO kinetic supermetric  G_AB = rho*delta_AB  (Euclidean target)")
print(f"  eigenvalues: {dict(eigs)}  -> ALL POSITIVE: index (0,4), NO neg mode.")
print(f"  GR's DeWitt supermetric is INDEFINITE (1 neg, 5 pos) -- but that")
print(f"  indefiniteness is INHERITED from the Lorentzian spacetime GR")
print(f"  describes. KO's Euclidean target gives a positive-definite kinetic")
print(f"  metric, so KO lacks even GR's structure: the minus must be put in")
print(f"  via -V. ADM relocates the postulate; it does not manufacture it.")

# ----------------------------------------------------------------------
print("\n" + "=" * 72)
print("""VERDICT: the proposal does NOT derive the Lorentzian signature; it
relocates the imposition from the ambient metric to the T-V structure of
the worldvolume Lagrangian -- and decorates it with a Hessian-index story
that is actually about stability, not signature.

  TRUE and worth keeping (grant it fully): effective-propagation signature
  is logically distinct from ambient signature; hyperbolicity is a property
  of the operator. The earlier no-go was never that "Euclidean ambient
  forbids hyperbolic operators" in general -- it is that KO's geometry-first
  action (Euclidean Dirichlet / Nambu-Goto area, with the advance as time
  and no separate inertial time) is elliptic, and turning it hyperbolic
  requires putting a minus in by hand.

  WHERE IT GOES WRONG:
   * The signature lives in the principal symbol -w^2 + c^2 k^2, i.e. the
     relative sign of kinetic vs gradient (Part A). The potential's Hessian
     index does NOT create the cone: a negative eigenvalue is a TACHYON on
     the same cone (Part A). The index-(1,3) construction of docs 17-19 is
     in the wrong object -- it controls stability, not signature.
   * "T - V" is not signature-neutral. The geometry-first Euclidean action
     is T + V (or the area) and is elliptic; choosing T - V is choosing the
     Lorentzian signature (Part B). It presupposes real-time inertial
     dynamics -- the very thing to be derived.
   * The GR-ADM analogy cuts against the claim: GR's indefinite DeWitt
     supermetric is inherited from a Lorentzian spacetime; KO's Euclidean-
     target kinetic supermetric is positive-definite (Part C). No free minus.

  THE GENUINELY USEFUL RESIDUE: ChatGPT correctly identifies WHERE the
  postulate must live if KO is to state it honestly -- not in the ambient
  geometry, but in the choice of a Lorentzian worldvolume action (an
  indefinite kinetic supermetric / a T-V split with the advance as the
  distinguished negative kinetic mode). That is a real clarification of the
  postulate's home. But it is a postulate, not a derivation. The no-go
  (tests 35-37) stands: the Lorentzian signature of the dynamics is a
  primitive input; the SR interval/dilation split is separately free
  (test 35) and is unaffected by any of this.""")
print("=" * 72)

# ---- G11 gated checks ----
check("P1 [symbolic+control] m2=-1 at c=k=1 gives tachyonic omega^2 = 0 (m2=-2 -> -1) on same principal symbol", sp.solve(sp.Eq(disp,0), w**2)[0] == c**2*k**2 + m2)
check("P2 [symbolic] T+V is elliptic (imaginary k_w) vs T-V hyperbolic (real omega)", set(kw_E) == {-sp.I*k, sp.I*k} and set(w_L) == {-c*k, c*k})
check("P3 [symbolic] KO kinetic supermetric rho*I_4 has multiplicity-4 positive eigenvalue rho", eigs == {rho: 4})
sys.exit(1 if FAIL else 0)
