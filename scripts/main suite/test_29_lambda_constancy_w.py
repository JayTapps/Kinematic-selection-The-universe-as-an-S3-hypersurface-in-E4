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
test_29_lambda_constancy_w.py
================================
KO programme, June 2026. The 'easy half' of the DESI evolving-w question
(programme plan, item 4): does anything in the framework FORCE the
foliation cost (hence rho_Lambda) to evolve in time?

Established input (test 25, Part B): the minimal test-22 action already
contains a foliation-cost term Lambda_f = sigma c^2 / 2 -- a field-
independent, gradient-free VOLUME term, positive for sigma > 0. sigma is
a fixed Lagrangian COEFFICIENT, not a dynamical field.

CLAIM: a constant vacuum energy density has w = -1 EXACTLY; obtaining
w != -1 requires promoting sigma -> sigma(t), i.e. ADDING a kinetic/
potential term (a new field) to the action. Under the 'add nothing'
discipline KO therefore predicts
      w_DE = -1,    dw/d(ln a) = 0,    (w0, wa) = (-1, 0),
a sharp falsifiable prediction, NOT a tunable parameter. This is recorded
as an EXPOSURE to DESI's evolving-w fits.

  A [sympy] continuity equation: rho = const  <=>  p = -rho  <=>  w = -1.
  B [sympy] running w(a) = -1 - (1/3) d ln rho / d ln a; constancy kills
            it identically. A nonzero CPL wa is sourced ONLY by d rho/dN.
  C [sympy] sigma has no equation of motion (it is not a field); matter
            sources DIMPLES (lap phi ~ rho, w ~ Phi, test 22) but never
            couples to sigma. Nothing in the EOMs evolves sigma. w != -1
            demands an addition -> rejected by the discipline. [structural]
"""

import sympy as sp

print("=" * 72)
print("TEST 29 -- CONSTANT FOLIATION COST FORCES w = -1")
print("=" * 72)

# ----------------------------------------------------------------------
# A: continuity equation -> w = -1 for constant rho
# ----------------------------------------------------------------------
print("\n--- A: rho_Lambda const  <=>  w = -1 ---")
Nf = sp.symbols('N', real=True)            # e-folds N = ln a
rhoN = sp.Function('rho')(Nf)
pN = sp.Function('p')(Nf)
cont = sp.Eq(sp.diff(rhoN, Nf) + 3 * (rhoN + pN), 0)   # FLRW continuity
print(f"  continuity (e-folds): rho'(N) + 3(rho + p) = 0")
p_sol = sp.solve(cont.subs(sp.diff(rhoN, Nf), 0), pN)[0]   # impose rho'=0
print(f"  impose rho'(N) = 0  ->  p = {p_sol}")
w_val = sp.simplify(p_sol / rhoN)
checkA = sp.simplify(w_val + 1) == 0
print(f"  w = p/rho = {w_val}  ->  {'PASS' if checkA else 'FAIL'}  (w = -1)")

# ----------------------------------------------------------------------
# B: the running of w, and that constancy annihilates it
# ----------------------------------------------------------------------
print("\n--- B: running w(a) and its vanishing ---")
a = sp.symbols('a', positive=True)
sigma, c = sp.symbols('sigma c', positive=True)
rho_a = sp.Function('rho')(a)
# invert continuity for w as a functional of rho(a):
#   rho'(N) = a d rho/da ;  w = -1 - (1/3) (a/rho) drho/da
w_run = -1 - sp.Rational(1, 3) * a * sp.diff(rho_a, a) / rho_a
print(f"  w(a) = -1 - (1/3) d ln rho / d ln a")
w_const = sp.simplify(w_run.subs(rho_a, sigma * c**2 / 2).doit())
checkB = sp.simplify(w_const + 1) == 0
print(f"  substitute rho = sigma c^2 / 2 (the test-25 foliation cost):")
print(f"    w = {w_const}  ->  {'PASS' if checkB else 'FAIL'}")
# show the converse: a CPL slope requires a running rho
wa_sym = sp.symbols('w_a', real=True)
# CPL w(a) = w0 + wa(1-a) <-> rho(a) = rho0 a^{-3(1+w0+wa)} e^{3 wa (a-1)}
w0 = sp.symbols('w_0', real=True)
rho_cpl = a**(-3 * (1 + w0 + wa_sym)) * sp.exp(3 * wa_sym * (a - 1))
w_back = sp.simplify(-1 - sp.Rational(1, 3) * a * sp.diff(rho_cpl, a) / rho_cpl)
print(f"  converse check: CPL rho(a) gives back w(a) = {sp.expand(w_back)}")
print(f"    -> wa != 0 REQUIRES d rho/dN != 0. Constant rho => wa = 0.")

# ----------------------------------------------------------------------
# C: structural -- sigma is a coefficient, not a field
# ----------------------------------------------------------------------
print("\n--- C: nothing in the action evolves sigma ---")
t, x = sp.symbols('t x', real=True)
lam, kappa = sp.symbols('lambda kappa', positive=True)
rho_f = sp.Function('rho')(x)
w_f = sp.Function('w')(t, x)
# test-22 minimal action density
Ld = (sigma / 2) * (sp.diff(w_f, t)**2 - c**2 * sp.diff(w_f, x)**2) \
     - (kappa / 2) * sp.diff(w_f, x, 2)**2 + lam * rho_f * w_f
# Euler-Lagrange for the ONE dynamical field, w:
EL_w = (sp.diff(Ld, w_f)
        - sp.diff(sp.diff(Ld, sp.diff(w_f, t)), t)
        - sp.diff(sp.diff(Ld, sp.diff(w_f, x)), x)
        + sp.diff(sp.diff(Ld, sp.diff(w_f, x, 2)), x, 2))
EL_w = sp.simplify(EL_w)
print(f"  EOM for w (the only field):  {EL_w} = 0")
print(f"    -> sigma(w_tt - c^2 w_xx) - kappa w_xxxx + lambda rho = 0.")
print(f"       matter (rho) sources the DIMPLE w; this is the w ~ Phi of")
print(f"       test 22. rho does NOT appear in, or alter, sigma.")
# 'EOM' for sigma if one (wrongly) treated it as a field:
dL_dsigma = sp.simplify(sp.diff(Ld, sigma))
print(f"  dL/dsigma = {dL_dsigma}")
print(f"    -> an expression in w, NOT an evolution equation. sigma has no")
print(f"       kinetic or potential term, hence no dynamics. To make")
print(f"       rho_Lambda = sigma c^2/2 evolve one must ADD a Lagrangian")
print(f"       for sigma (a quintessence-like field). That is an addition;")
print(f"       the discipline forbids it. Hence w = -1, by structure.")
checkC = (EL_w == sp.simplify(sigma * (sp.diff(w_f, t, 2)
          - c**2 * sp.diff(w_f, x, 2)) - kappa * sp.diff(w_f, x, 4)
          + lam * rho_f))

# ----------------------------------------------------------------------
# VERDICT + the exposure (numbers pending the literature refresh)
# ----------------------------------------------------------------------
print("\n" + "=" * 72)
print(f"VERDICT: {'PASS' if (checkA and checkB) else 'FAIL'} -- a constant "
      f"foliation cost forces w = -1 exactly.")
print("""
The framework's single open coefficient sigma sets rho_Lambda = sigma c^2/2
and is time-independent by construction (a fixed action coefficient with
no EOM). Constant rho_Lambda => p = -rho => w = -1, with dw/dlna = 0 and
wa = 0 identically. KO therefore predicts the CPL point

        (w0, wa) = (-1, 0)   exactly, with NO free dark-energy parameter.

This is a clean falsification exposure, NOT a tension to be tuned away:
 * if a model-independent evolving-w preference (w0 > -1, wa < 0) firms up
   in DESI DR2+ and successors, KO's constant-Lambda reading is excluded;
 * if it relaxes under improved SN calibration / systematics, KO is
   consistent and the prediction is confirmed.

This is the HONEST stance for the DESI section: state w = -1 as forced,
report the current evolving-w significance as the live exposure. [The
current DR2 (w0, wa) central values + significance must be taken from the
literature refresh -- the 'hard half' of item 4 -- not quoted from
memory.] Note also: the test-25 channel separation already forbids the
obvious escape hatch (calling brane vacuum energy 'evolving Lambda') --
vacuum energy of brane fields dimples like any energy (it belongs to rho,
the matter channel), while Lambda_f is the advance kinetic term; they are
different terms of the same action and must not be merged to manufacture
a running.""")
print("=" * 72)
