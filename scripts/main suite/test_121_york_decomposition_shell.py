# Classification: REPLACED BY test_348_second_variation_conformal.py
# Note: MB_bundle README: superseded by test_348_second_variation_conformal.py (and test_336_round_sphere_linearisation.py P5).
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

import sympy as sp
chi, th = sp.symbols('chi theta', real=True)
"""
York-decompose  k_ab = f(chi) T_ab[Y]  on the unit S^3  (gamma = dchi^2 + sin^2 chi ghat).
Everything is built on ONE S^2 harmonic Y (Lambda = l(l+1)), so the longitudinal vector is
    W_chi = w1(chi) Y ,   W_a = w2(chi) d_a Y
and the whole decomposition collapses to functions of chi.

Step A: build (LW)_ab = nabla_a W_b + nabla_b W_a  in the same basis and read off its
        four component functions against  {Y gamma_chichi, dY, ghat Y, T[Y]}.
"""
S, C = sp.sin(chi), sp.cos(chi)
w1, w2, f = sp.Function('w1')(chi), sp.Function('w2')(chi), sp.Function('f')(chi)
Lam = sp.Symbol('Lambda', positive=True)

# Christoffels for gamma = dchi^2 + S^2 ghat :  G^chi_ab = -S C ghat_ab,  G^a_chi b = (C/S) delta
# (LW)_chichi = 2 d_chi W_chi
LWcc = 2*sp.diff(w1, chi)                                   # coefficient of Y
# (LW)_chi a = d_chi W_a + d_a W_chi - 2 (C/S) W_a          -> coefficient of dY
LWca = sp.diff(w2, chi) + w1 - 2*(C/S)*w2
# (LW)_ab = 2 nabla_(a W_b) ; split into ghat-trace part and T-part
#   nabla_a W_b = ghat-part: (S C) w1 Y ghat_ab   +  w2 * (nabla-hat_a nabla-hat_b Y)
#   nabla-hat_a nabla-hat_b Y = T_ab[Y] - (Lam/2) ghat_ab Y
LWab_T     = 2*w2                                            # coefficient of T_ab[Y]
LWab_trace = 2*(S*C*w1 - w2*Lam/2)                           # coefficient of ghat_ab Y

print("(LW) components (coefficients in the basis {Y, dY, ghat Y, T[Y]}):")
print("   chichi :", sp.simplify(LWcc))
print("   chi a  :", sp.simplify(LWca))
print("   ab (T) :", sp.simplify(LWab_T))
print("   ab (gh):", sp.simplify(LWab_trace))
print()
print("k has ONLY the T-component (k_chichi = k_chi a = 0, no ghat-trace part).")
print("For k^TT = k - LW to be TT we need LW to match k's non-T structure being zero,")
print("i.e. the longitudinal piece must itself be pure-T -- which forces:")
print("   trace-free :  2(S C w1 - w2 Lam/2) + (LWcc)*S^2 = 0      [tr(LW)=0]")
print("   transverse :  the div equations")
print()
# trace of LW w.r.t. gamma:  LWcc (from chichi, gamma^chichi=1) + (1/S^2)*ghat-trace-part*2
trLW = sp.simplify(LWcc + 2*LWab_trace/S**2)
print("tr(LW) coefficient of Y :", sp.simplify(trLW))
print()
print("=> for LW traceless:  ", sp.simplify(sp.Eq(trLW, 0)))
