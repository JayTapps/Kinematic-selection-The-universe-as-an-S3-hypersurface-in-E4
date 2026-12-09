# Classification: REPLACED BY test_614_bridge_one_leaf.py
# Note: Superseded by test_614_bridge_one_leaf.py (W7 gates Page point, throat area, and thermofield double; 45 also requires matplotlib).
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
test_45_page_curve.py
KO black-hole information: does the Page curve emerge from the monotonic-foliation
/ worldline-projection picture?

KO claim under test:
  - off-leaf interior is in FRONT of the brane in w4 (monotonic advance), not behind;
  - the entangling surface for the off-leaf region is the THROAT (leaf pinch), area A;
  - the "island" = the unswept future segment of the infaller worldline;
  - radiation entropy = swept worldline segment (rises); throat entropy = A/4 (falls);
  - fine-grained S = min(swept, throat) = worldline-continuity purification.

Ingredients & provenance:
  [RE-HOMED]  throat area A(M)=16 pi M^2, S_BH=A/4=4 pi M^2 (Flamm/Schwarzschild slice; certified embedding)
  [RE-HOMED]  Hawking T = 1/(8 pi M)  (conical smoothness of the static section, KO sec 6)
  [BORROWED]  evaporation dM/dt = -k/M^2 (Stefan-Boltzmann, GR+QFT)
  [BORROWED]  area-law entanglement entropy (QFT)
  [KO]        geometric identity: island=unswept worldline, entangling surface=throat

Planck units G=c=hbar=k_B=1.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

M0 = 1.0
# evaporation: M^3 = M0^3 - 3 k t ; set t_evap = 1 -> k = M0^3/3
k = M0**3/3.0; t_evap = M0**3/(3*k)          # = 1
t = np.linspace(0, 0.999999, 4000)
M = M0*(1 - t/t_evap)**(1/3)                  # remaining mass

# throat (off-leaf boundary) entropy  = A/4
S_throat = 4*np.pi*M**2                       # falls M0->0

# swept-worldline (radiation) thermal entropy, integrated:
#   dS_rad/dM = -(32 pi/3) M  =>  S_rad = (16 pi/3)(M0^2 - M^2)
S_rad = (16*np.pi/3)*(M0**2 - M**2)           # rises 0 -> (16pi/3)M0^2

# fine-grained (Page) entropy = worldline continuity = min of the two competing terms
S_fine = np.minimum(S_rad, S_throat)

# analytic Page point: S_rad = S_throat
# (16/3)(M0^2-M^2) = 4 M^2 -> M^2 = (4/7) M0^2
M_page = np.sqrt(4/7)*M0
t_page = t_evap*(1 - (M_page/M0)**3)
S_page = 4*np.pi*M_page**2

S_BH0 = 4*np.pi*M0**2
print(f"S_BH(initial)         = {S_BH0:.4f}   (= A0/4)")
print(f"S_rad(final, thermal) = {(16*np.pi/3)*M0**2:.4f}   (= 4/3 x S_BH0, the Hawking excess)")
print(f"Page point: M_page    = {M_page:.4f} M0   (= sqrt(4/7) M0)")
print(f"            t_page     = {t_page:.4f} t_evap")
print(f"            S_peak     = {S_page:.4f}   (= {S_page/S_BH0:.3f} x S_BH0)")
# unitarity check: does S_fine return to 0 at full evaporation?
print(f"S_fine(end)           = {S_fine[-1]:.4e}   (must -> 0 for unitarity)")
print(f"S_fine monotone up to page, monotone down after: "
      f"{np.all(np.diff(S_fine[t<t_page])>=0) and np.all(np.diff(S_fine[t>t_page])<=0)}")

fig, ax = plt.subplots(figsize=(8,5))
ax.plot(t, S_rad, '--', color='tab:blue', lw=1.6, label=r'$S_{\rm rad}$ (swept worldline, rises)')
ax.plot(t, S_throat, '--', color='tab:red', lw=1.6, label=r'$S_{\rm throat}=A/4$ (off-leaf boundary, falls)')
ax.plot(t, S_fine, '-', color='black', lw=2.6, label=r'$S_{\rm fine}=\min$ (Page curve)')
ax.axvline(t_page, color='gray', ls=':', lw=1)
ax.plot([t_page],[S_page],'o',color='black',ms=7)
ax.annotate('Page time', (t_page, S_page), textcoords='offset points', xytext=(10,8))
ax.set_xlabel(r'$t/t_{\rm evap}$  (monotonic advance in $w_4$)')
ax.set_ylabel('entanglement entropy')
ax.set_title('KO worldline-foliation Page curve\n'+r'$S_{\rm fine}=\min(S_{\rm swept},\,A_{\rm throat}/4)$')
ax.legend(loc='upper right', fontsize=9); ax.set_ylim(0, None); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig('page_curve_ko.png', dpi=130)
print("saved page_curve_ko.png")
