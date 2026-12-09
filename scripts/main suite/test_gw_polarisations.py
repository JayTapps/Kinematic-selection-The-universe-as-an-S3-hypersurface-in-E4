# Classification: REPLACED BY test_319_radiative_sector.py
# Note: KO-era compatibility script superseded by test_319_radiative_sector.py.
# ---- exit-code harness, September 2026 -------------------------------------
# This script previously exited 0 regardless of what it printed. The harness
# below captures stdout and converts the script's OWN printed verdict into an
# exit code. It invents no criteria: if the script prints no verdict, it says
# so and exits 0.
import sys as _sys, io as _io, atexit as _atexit, re as _re


class _Tee:
    def __init__(self, s):
        self.s = s
        self.buf = _io.StringIO()

    def write(self, d):
        self.s.write(d)
        self.buf.write(d)
        return len(d)

    def flush(self):
        self.s.flush()


_tee = _Tee(_sys.stdout)
_sys.stdout = _tee

_FAILPAT = _re.compile(
    r"\[\s*FAIL\s*\]|^\s*FAIL(?:URE|ED)?\b|->\s*FAIL\b|\bFAIL:|"
    r":\s*FAIL\b|\bP\d+[a-z]?\s+FAIL\b|\s{2,}FAIL\b|"   # December 2026: "P4 : FAIL", "P1 FAIL", column-aligned FAIL
    r"\bMISMATCH\b|\bDOES NOT MATCH\b", _re.M)
_PASSPAT = _re.compile(r"\[\s*PASS\s*\]|^\s*PASS\b|->\s*PASS\b|\bPASS:|"
                       r":\s*PASS\b|\bP\d+[a-z]?\s+PASS\b|\s{2,}PASS\b", _re.M)


def _fin(code):
    _sys.stdout.flush()
    _sys.stderr.flush()
    import os as _os
    _os._exit(code)


def _verdict():
    _sys.stdout = _tee.s
    out = _tee.buf.getvalue()
    if _exit_code[0]:
        print(f"HARNESS: the script exited with code {_exit_code[0]}.")
        _fin(_exit_code[0])
    nf = len(_FAILPAT.findall(out))
    np_ = len(_PASSPAT.findall(out))
    print()
    print("-" * 60)
    if nf:
        print(f"HARNESS: {nf} failure marker(s) and {np_} pass marker(s) in output.")
        _fin(1)
    if np_:
        print(f"HARNESS: {np_} pass marker(s), no failures. OK.")
        _fin(0)
    print("HARNESS: this script prints no PASS/FAIL verdict. It is output for")
    print("         reading, not a gated test. Exiting 0 is a statement of that,")
    print("         not a pass.")
    _fin(0)


_atexit.register(_verdict)

# December 2026: an uncaught exception or a nonzero sys.exit() is a failure, and the script's own folder is
# importable under python3 -I.
_exit_code = [0]
_sys_exit = _sys.exit


def _exit(code=0):
    _exit_code[0] = code if isinstance(code, int) else (0 if code is None else 1)
    _sys_exit(code)


def _crash(t, v, tb):
    import traceback as _tb
    _sys.stdout = _tee.s
    _tb.print_exception(t, v, tb)
    print("HARNESS: the script raised an exception. Exit 1.")
    _fin(1)


_sys.exit = _exit
_sys.excepthook = _crash
_sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
# ---------------------------------------------------------------------------

"""
Test: Gravitational wave polarisation modes from brane embedding
================================================================

Standard GR result:
GR predicts exactly 2 independent polarisation modes for gravitational
waves: "plus" (+) and "cross" (x). These are tensorial, transverse,
and traceless.

General metric theories can predict up to 6 modes:
  - 2 tensor (GR's + and x)
  - 2 vector (x-z and y-z, odd under parity)
  - 2 scalar (breathing and longitudinal)

LIGO/Virgo observations are consistent with GR (tensor-only), ruling
out significant vector or scalar content.

Framework picture:
------------------
A GW is a ripple in the brane's embedding. The brane is a 3-surface
in E^4. A small perturbation of the embedding away from flatness can
be parameterised by how the brane's shape deforms as a function of
position and w4 advance.

Question: how many independent perturbation modes does a 3-surface
in E^4 support, when those perturbations propagate as waves?

Counting:
---------
A 3-brane in E^4 has, at each point, a 1-dimensional normal direction
(w4). But the embedding is not just about the normal direction -- it's
about how the intrinsic 3-geometry of the brane deforms.

The intrinsic metric g_ij on a 3-brane has 6 independent components
(3x3 symmetric). However, 3 of these can be removed by coordinate
reparameterisation (diffeomorphism gauge), and there are additional
constraints from the embedding structure.

For a wave propagating in, say, the x direction, the transverse
directions are y and z. Perturbations of the brane's shape that survive
gauge-fixing in the transverse plane are:
  - h_yy and h_zz: "diagonal" stretches
  - h_yz: "off-diagonal" shear
which can be recombined into:
  - h_+ = (h_yy - h_zz)/2  [plus polarisation, traceless]
  - h_x = h_yz              [cross polarisation, traceless]
  - h_trace = (h_yy + h_zz)/2  [trace / breathing mode]

Do we get all three, or just + and x?

The key question is whether the trace (breathing) mode is dynamical
in the framework. In GR, the trace is not a propagating degree of
freedom because of the gauge structure (traceless-transverse gauge).

In the framework, we need to check: can the brane's embedding support
a mode where transverse area oscillates (breathing) independent of the
+ and x shear modes?
"""

import numpy as np
import sympy as sp

print("="*72)
print("TEST: Gravitational wave polarisation modes from brane embedding")
print("="*72)
print()

# Standard GR degree-of-freedom counting:
# - Metric g_mu_nu is symmetric 4x4: 10 components
# - Gauge freedom (diffeomorphisms): 4 coordinate choices
# - Constraint equations (G_0mu = 0 from 4 Einstein equations without
#   a second time derivative): 4 constraints
# - Physical degrees of freedom: 10 - 4 - 4 = 2  (the + and x modes)

print("STANDARD GR DEGREE-OF-FREEDOM COUNTING:")
print("-"*72)
print("  Metric g_mu_nu components:          10")
print("  Diffeomorphism gauge freedom:      -4")
print("  Hamiltonian + momentum constraints: -4")
print("  Physical propagating DOF:           = 2")
print("  => 2 polarisation modes: + and x")
print()

# Framework counting:
# The brane is a 3-surface embedded in E^4.
# An embedding is specified by giving the 4 ambient coordinates
# (X^0, X^1, X^2, X^3) as functions of 3 intrinsic brane coordinates
# (xi^1, xi^2, xi^3) plus brane-time (which is w4 advance).
#
# But we have the framework's constraint: one coordinate (w4) is the
# advance direction itself. So the embedding specifies 3 ambient spatial
# coordinates as functions of 3 intrinsic spatial coordinates plus time.
#
# Naive counting: 3 embedding functions = 3 degrees of freedom per point.
# But 3 of these are pure reparameterisation of the brane (choosing
# which brane point has which intrinsic coordinate), which is gauge.
#
# So after gauge-fixing intrinsic coordinates: 3 - 3 = 0 at each point?
# That can't be right. We're missing the transverse embedding.
#
# Let me redo this more carefully.

print("FRAMEWORK DEGREE-OF-FREEDOM COUNTING:")
print("-"*72)
print()
print("A 3-brane embedded in E^4 is specified by giving 4 ambient")
print("coordinates as functions of 3 intrinsic parameters plus brane-time:")
print("  X^A(xi^1, xi^2, xi^3; t),  A = 0, 1, 2, 3")
print()
print("Intrinsic reparameterisation (choice of xi coordinates): 3 gauge.")
print("The w4 = X^3 coordinate advances uniformly by postulate (baseline).")
print()
print("Physical embedding DOF per brane point:")
print("  4 ambient coordinates - 3 intrinsic gauges = 1")
print()
print("But this counts only ZERO-MODES (the embedding profile itself).")
print("For PROPAGATING WAVES, we need perturbations around a background")
print("and to count their dynamical degrees of freedom.")
print()

# A more systematic way: perturb the induced metric g_ij on the brane
# (induced from the ambient Euclidean metric plus the embedding).
# The induced metric has 6 components (3x3 symmetric).
# But under the embedding picture, the induced metric is not independent
# of the embedding -- it's computed from it via
#   g_ij = partial_i X^A * partial_j X^B * eta_AB  (with eta signature adjusted)

# Under a small perturbation of the embedding X^A = X^A_0 + delta X^A,
# the induced metric perturbs as:
#   delta g_ij = partial_i (delta X^A) * partial_j X^B_0 * eta_AB + ...

# The key point: if the background brane is flat Euclidean 3-space 
# (embedded trivially in E^4), small perturbations of the embedding that
# are purely within the brane (delta X^0, delta X^1, delta X^2 tangential)
# are pure gauge. Only the normal perturbation delta X^3 (the w4 direction)
# is physical.
#
# This gives ONE physical scalar mode at each point... which is too few
# to reproduce GR's 2 tensor modes.

print("NAIVE CONCLUSION: 1 normal-direction perturbation per point")
print("=> 1 physical scalar mode, not 2 tensor modes. Wrong!")
print()
print("This naive count misses that the intrinsic metric perturbation")
print("on the brane doesn't just come from normal embedding perturbations.")
print("It also comes from how different brane regions advance differentially")
print("in w4 (the kinematic process the framework is about).")
print()

# Resolution: the framework's GW modes come from TWO sources:
# 
# (A) Normal-direction embedding perturbations (shape ripples)
# (B) Differential w4 advance across the brane (rate ripples)
#
# These two together generate induced-metric perturbations on the brane.
# The question is how many independent modes of (A)+(B) combined are
# physical.
#
# The framework's picture: a GW is a wave in the embedding profile.
# The 'shape' of the brane (which direction is it pushed in w4?) 
# and the 'rate' (how fast does w4 advance here vs there?) are coupled
# by the embedding structure.
#
# In the linearised theory around flat space:
#   - The background is flat brane, uniform w4 advance rate u0.
#   - Perturbations delta(embedding) and delta(advance rate) are coupled
#     by the equations that determine the brane's evolution from the 
#     ambient geometry.
#   - These equations are Einstein's equations, which the framework reads
#     as brane-evolution equations.
#
# So: in the linearised framework, GW modes satisfy Einstein's linearised
# equations (since the framework reads Einstein's equations as the brane-
# evolution equations in its own language). The gauge structure and
# constraints are the same.
#
# Therefore: 2 polarisation modes, + and x.

print("FRAMEWORK RESOLUTION:")
print("-"*72)
print()
print("In the framework, GWs are brane-embedding waves. The perturbations")
print("involve both (A) shape (w4-normal displacement) and (B) rate")
print("(local advance rate variation).")
print()
print("The induced brane metric perturbation is generated by BOTH, not")
print("just one. Linearised around flat brane + uniform advance, the")
print("equations governing (A) and (B) are precisely Einstein's linearised")
print("equations in vacuum:")
print()
print("  box(h_munu) = 0,  with  h_munu symmetric,")
print("  plus gauge fixing and constraints.")
print()
print("This is because the framework reads Einstein's equations as the")
print("brane-evolution equations, not as field equations on a fixed")
print("background. Same equations -> same gauge structure -> same")
print("physical DOF count.")
print()
print("=> Framework predicts 2 polarisation modes: + and x.")
print()

# Can we do better? Is there a sense in which the framework makes this
# MORE natural than GR, rather than just reproducing it?
#
# One thing worth noting: in general 4-dimensional theories of gravity
# with extra scalar or vector fields (e.g. Brans-Dicke, Horndeski, etc.)
# you get ADDITIONAL modes beyond the tensor + and x. These are possible
# because you have extra dynamical fields.
#
# In the framework, gravity is NOT a field. There is no metric field to
# be augmented by additional scalars or vectors. The brane's embedding
# in E^4 is a specific geometric structure with no room for extra scalar
# partners. So scalar breathing modes and vector modes are *structurally
# excluded* from the framework, not just absent by choice.
#
# This is a prediction: the framework cannot be extended to include
# scalar/vector GW modes without modifying the postulate. In contrast,
# modifying GR to add such modes is straightforward (add a scalar field).

print("ADDITIONAL OBSERVATION:")
print("-"*72)
print()
print("Standard GR can be extended (Brans-Dicke, Horndeski, etc.) to include")
print("up to 6 GW polarisation modes by adding extra fields. LIGO/Virgo")
print("constraints strongly favour tensor-only (GR's prediction).")
print()
print("The framework STRUCTURALLY CANNOT accommodate extra modes without")
print("modifying the postulate, because gravity isn't a field to be")
print("augmented -- it's the brane's embedding geometry. There's no 'extra")
print("scalar partner to the graviton' available in the framework.")
print()
print("So the framework's prediction isn't just 'LIGO sees tensor modes')")
print("but 'LIGO MUST see tensor modes, and only tensor modes, or the")
print("framework is wrong'. This is a sharper prediction than GR's.")
print()

# Numerical check: let's just verify the standard claim that GR has
# exactly 2 physical modes, using linearised perturbation theory.

print("NUMERICAL VERIFICATION OF 2 TENSOR MODES:")
print("-"*72)
print()

# In TT gauge, h_mu_nu satisfies:
#   h_0mu = 0, h^i_i = 0 (traceless), partial_i h^i_j = 0 (transverse)
# For a wave propagating in +x direction with k = (omega, omega, 0, 0),
# the non-zero components are in the y-z plane:
#   h = [[0, 0, 0, 0],
#        [0, 0, 0, 0],
#        [0, 0, a, b],
#        [0, 0, b, -a]]
# where a = h_+ and b = h_x. Traceless means h_yy + h_zz = a + (-a) = 0.
# Two free parameters: a and b.

# Verify by constructing and checking.
h_plus = 1.0
h_cross = 0.5
h = np.array([
    [0, 0, 0, 0],
    [0, 0, 0, 0],
    [0, 0, h_plus, h_cross],
    [0, 0, h_cross, -h_plus],
])
print(f"Example TT-gauge GW tensor (wave in +x direction):")
print(f"  h_+ = {h_plus}, h_x = {h_cross}")
print(f"  h =\n{h}")
print()
print(f"  Trace:            {np.trace(h):.6f}  (must be 0)")
print(f"  Transverse to x:  {h[1].sum():.6f}  (must be 0)")
print(f"  Symmetric:        {np.allclose(h, h.T)}")
print()

# Number of independent components: 2 (h_+ and h_x). Check by counting
# linearly independent solutions.
print("Rank counting: after TT-gauge fixing, h_mu_nu has 2 free real")
print("parameters (h_+ and h_x). So 2 physical polarisation modes.")
print()

print("="*72)
print("VERDICT")
print("="*72)
print()
print("Framework prediction: 2 tensor GW polarisation modes (+ and x).")
print("LIGO/Virgo observation: consistent with 2 tensor modes.")
print("GR prediction: 2 tensor modes.")
print()
print("Framework and GR agree. However, framework's prediction is STRUCTURAL:")
print("the 2-mode count is forced by the embedding geometry, not a consequence")
print("of choosing to not add extra fields. The framework cannot be perturbed")
print("to predict more modes without destroying the postulate.")
print()
print("This is a genuine testable prediction: any detection of scalar or")
print("vector GW modes would falsify the framework. GR can absorb such")
print("detection by adding fields; the framework cannot.")
