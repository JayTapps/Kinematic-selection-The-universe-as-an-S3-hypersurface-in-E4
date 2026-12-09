# Classification: REPLACED BY test_70_sigw_kernel.py
# Note: TEST_INDEX: order-of-magnitude hierarchy pinned by gated test_70_sigw_kernel.py.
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
test_63b — translate the second-order scalar-induced TT amplitude into a corrugation
slope, and settle the budget hierarchy. Closes Paper II 11/13 (the one open number).

Structure (from 63a + standard SIGW):
  - The radial graph carries the INSTANTANEOUS second-order TT, tracefree(df1 df1),
    SMOOTHLY. This is new vs first order: by the star result first-order GW have NO smooth
    codim-1 realization, but the SECOND-order scalar TT does (63a: nonzero TT for non-collinear
    pairs). So the scalar sector is mostly smooth.
  - GR's SIGW is the PROPAGATED solution h^TT = (kernel) * (source). The leftover the leaf
    must carry as a CORRUGATION is (propagated - instantaneous) = the propagation-memory part.
  - Inherit the SIGW amplitude scaling from GR (do not re-derive): solving h'' + 2H h' + k^2 h = S
    with S ~ k^2 Phi^2 gives h^TT ~ Phi^2 ~ zeta^2 at horizon crossing, transfer O(1).

Everything below is an order-of-magnitude budget; the O(1) kernel factor (Kohri-Terada) and the
exact smooth/corrugation split need the full gauge-matched calculation.
"""
import numpy as np

A_s   = 2.1e-9          # scalar amplitude (Planck), P_zeta
zeta  = np.sqrt(A_s)    # rms first-order curvature perturbation
r_now = 0.034           # current 95% upper bound on tensor-to-scalar ratio

# corrugation slope = sqrt(strain)
def slope_primordial(r):           # first-order GW: strain ~ sqrt(r A_s), FULL corrugation (star)
    return (r * A_s)**0.25
def slope_sigw():                   # second-order scalar-induced: strain ~ zeta^2 ~ A_s
    return np.sqrt(A_s)             # = zeta

sp_prim = slope_primordial(r_now)
sp_sigw = slope_sigw()

print(f"zeta_rms = sqrt(A_s)                = {zeta:.3e}")
print(f"primordial corrugation slope (r={r_now}) = (r A_s)^1/4 = {sp_prim:.3e}   [first-order GW, full corrugation]")
print(f"scalar-induced corrugation slope         = sqrt(A_s)   = {sp_sigw:.3e}   [SIGW propagation-memory part]")
print(f"ratio  scalar-induced / primordial       = {sp_sigw/sp_prim:.4f}   (~{sp_prim/sp_sigw:.0f}x smaller)")

# crossover: when would scalar-induced dominate?  ratio = (A_s/r)^1/4
r_cross = A_s
print(f"\nratio = (A_s/r)^1/4  ->  scalar-induced exceeds primordial only if  r < A_s = {r_cross:.1e}")
print("   i.e. NEVER for any realistic r. Primordial first-order GW dominates the budget for all r > A_s.")

# the leaf's actual corrugation budget
print("\n--- budget hierarchy on the leaf ---")
rows = [
    ("first-order primordial GW", "full corrugation (no smooth part, star)", sp_prim),
    ("second-order scalar-induced", "tiny corrugation (propagation part); bulk is smooth radial graph", sp_sigw),
    ("LIGO-band astrophysical", "full corrugation, strain ~1e-21", np.sqrt(1e-21)),
]
for name, kind, s in rows:
    print(f"  {name:28s}: slope ~ {s:.1e}   [{kind}]")

print(f"""
CONCLUSION (closes Paper II 11/13):
  - The second-order scalar-induced TT is carried mostly SMOOTHLY by the radial graph; only its
    propagation-memory part needs a corrugation, of slope ~ sqrt(A_s) ~ {sp_sigw:.0e}.
  - This is ~{sp_prim/sp_sigw:.0f}x below the primordial first-order GW corrugation (~{sp_prim:.0e}),
    which is itself well inside the causal ceiling (c=1).
  - There is no budget WALL (test_59 / plan 5); the corrugation amplitudes are inherited from GR's
    tensor sector with no free parameter, and the only true ceiling is causality, orders away.
  - The 'possible bound on r' (Paper II 11/12) does not survive: slope_primordial ~ r^(1/4) is far
    too flat, and there is no wall to bound against. Retired.

CAVEATS (honest): the O(1) SIGW kernel factor (Kohri-Terada radiation-era) is not pinned here;
the exact smooth-vs-corrugation split needs the full gauge-matched second-order CPT; the curved-S^3
correction to the flat sub-horizon estimate is pending. The SCALING (zeta^2 -> slope ~zeta) is robust.
""")
