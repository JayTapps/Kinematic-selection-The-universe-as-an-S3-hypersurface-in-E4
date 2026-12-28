"""test_665 -- the wall's vacuum energy and the hosted masses: the count is mass-blind, the zero-point sum sees the
masses through two supertraces, and both are measured at the wall.

Derivation §97; ledger row 61. From Fable's x15 F and x09 B (rh/fable_nov26, 11-13 November), rewritten. The running
is test_636's (validated two-loop, imported quietly; its gates V1-V2 must pass).

Claims registered before the run:
 P1. With the wall on the leaf's level (§49, Remark 34j.7), the number of modes under it, sum_{n<=N} n^2, does not
     depend on a hosted field's mass. The zero-point sum does:
        (1/2) sum_{n<=N} n^2 sqrt(n^2 + mu^2) = (1/2) sum n^3 + mu^2 (N^2 + N)/8 - (mu^4/16) ln N + O(1),
     checked by the mu^2 coefficient (1/8 to 2e-4 at N = 8000, mu = 3) and the logarithm's coefficient (the change
     from N to 2N is -(mu^4/16) ln 2 to 1%).
     So a set of fields enters the wall's vacuum energy through Str M^2 (at N^2) and Str M^4 (at ln N).
 P2. test_636's validation passes (the run reproduces Buttazzo et al.'s couplings at M_Pl to 0.004, and the slope).
 P3. Measured at the wall, with the 2024 inputs: Veltman's combination 6 lambda + (9/4) g^2 + (3/4) g'^2 - 6 y_t^2
     (Str M^2 for the Standard Model, one loop); its bosonic and top parts cancel to within 30%, and it vanishes
     between 10 and 10^4 times the wall.
 P4. The quartic combination, the one-loop beta_lambda at lambda = 0 (Str M^4): its gauge part
     (6 g^4 + 3 (g^2 + g'^2)^2)/16 and top part 3 y_t^4 cancel to within 15% at the wall.
Reported: both combinations, their parts, where Veltman's vanishes, and the cutoff term in the Higgs mass squared at
the wall, (Veltman/16 pi^2) Lambda^2.

[First run, 3 December 2026: P1's logarithm check missed by 1.6% because the mass part was computed as the difference
of two sums of size 5e14 in double precision (absolute error about 0.05). Now the mass part is summed directly,
n^2 mu^2/(sqrt(n^2 + mu^2) + n). Claim unchanged.]

Exits 0 if every check passes, 1 otherwise.
"""
import contextlib
import importlib.util
import io
import math
import os
import sys

import numpy as np

ok = True


def gate(name, cond):
    global ok
    ok &= bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


# P1
def zp_mass_part(N, mu):
    """(1/2) sum n^2 (sqrt(n^2 + mu^2) - n), written without the cancellation: n^2 mu^2/(sqrt(n^2 + mu^2) + n)."""
    n = np.arange(1, N + 1, dtype=float)
    return float(np.sum(n**2*mu**2/(np.sqrt(n**2 + mu**2) + n))/2)


mu = 3.0
D = {N: zp_mass_part(N, mu) for N in (2000, 4000, 8000)}
c2 = (D[8000] - (-(mu**4/16)*math.log(8000)))/(8000**2 + 8000)/mu**2
logstep = (D[8000] - mu**2*(8000**2 + 8000)/8) - (D[4000] - mu**2*(4000**2 + 4000)/8)
print(f"      mu^2 coefficient {c2:.6f} (claim 1/8);  log step {logstep:.5f} against -(mu^4/16) ln 2 = {-(mu**4/16)*math.log(2):.5f}")
gate("P1 the count is mass-blind; the zero-point sum sees the mass through mu^2 N^2/8 and -(mu^4/16) ln N",
     abs(c2 - 0.125) < 2e-4 and abs(logstep/(-(mu**4/16)*math.log(2)) - 1) < 0.01)

# P2: test_636's run, imported quietly
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("t636", os.path.join(here, "test_636_higgs_quartic_at_the_wall.py"))
t636 = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    try:
        spec.loader.exec_module(t636)
    except SystemExit as e:
        code = e.code
gate("P2 test_636's validation of the two-loop run passes", code == 0 and t636.ok)

# P3, P4
Mt, Mh, a3 = 172.57, 125.20, 0.1180
y, tr = t636.run(t636.start(Mt, Mh, a3), Mt, 1e30, steps=8000, track=True)
near = lambda mu0: min(tr, key=lambda p: abs(math.log(p[0]/mu0)))[1]
g1, g2, g3, yt, lam = near(t636.WALL)
lam += t636.offset
gp2 = 0.6*g1**2
velt_b, velt_t = 2.25*g2**2 + 0.75*gp2 + 6*lam, 6*yt**2
velt = velt_b - velt_t


def veltman(yy):
    return 6*(yy[4] + t636.offset) + 2.25*yy[1]**2 + 0.75*0.6*yy[0]**2 - 6*yy[3]**2


cross = next((m for m, yy in tr if veltman(yy) > 0), float('nan'))
q_g, q_t = (6*g2**4 + 3*(g2**2 + gp2)**2)/16, 3*yt**4
print(f"      at the wall ({t636.WALL:.2e} GeV): g'^2 = {gp2:.4f}, g^2 = {g2**2:.4f}, y_t = {yt:.4f}, lambda = {lam:+.4f}")
print(f"      Veltman's combination: bosons {velt_b:.3f}, top {velt_t:.3f}, total {velt:+.3f} "
      f"({abs(velt)/max(velt_b, velt_t):.1%}); it vanishes at {cross:.2e} GeV = {cross/t636.WALL:.0f} x the wall")
print(f"      quartic combination: gauge {q_g:.4f}, top {q_t:.4f}, difference {q_g - q_t:+.4f} "
      f"({abs(q_g - q_t)/max(q_g, q_t):.1%})")
print(f"      cutoff term in the Higgs mass squared at the wall: {velt/(16*math.pi**2):+.4f} Lambda^2")
gate("P3 Veltman's bosonic and top parts cancel to within 30% at the wall; it vanishes 10 to 10^4 times above it",
     abs(velt)/max(velt_b, velt_t) < 0.30 and 10 < cross/t636.WALL < 1e4)
gate("P4 the quartic combination's gauge and top parts cancel to within 15% at the wall",
     abs(q_g - q_t)/max(q_g, q_t) < 0.15)

print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
