# Classification: REPLACED BY test_617_no_remnants.py
# Note: Superseded by test_617_no_remnants.py (W3 gates evaporation endpoint and healing) and test_601_uniform_star.py (R2 gates Flamm+cap junction; 46 also requires matplotlib).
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
test_46_boundary_evolution.py
KO leaf-boundary evolution: collapse (pinch opens) and evaporation (pinch closes/heals),
as a one-parameter family of STATIC embeddings (non-dynamical stance preserved).

Geometry (Planck units G=c=1):
  Exterior (vacuum, r>=R*): Flamm paraboloid  w_ext(r)=2 sqrt(2M(r-2M)),
        (dw/dr)^2 = 2M/(r-2M),  throat at r=2M (vertical tangent).
  Interior (uniform-density star, r<=R*): spherical cap of radius a, a^2=R*^3/(2M),
        joined C^1 at R* (junction condition a^2=R*^3/2M makes tangents match exactly).
  Embeddability: cap has +curvature (S^3 piece, det M>0); Flamm has +2M^3/r^9>0. Both certified.

Story under test:
  collapse: R* decreases at fixed M -> slice is COMPLETE (no boundary) until R*=2M,
            then a throat forms and the interior pinches OFF the leaf (goes off-leaf).
  evaporation: M decreases (vacuum BH) -> throat radius 2M shrinks -> at M->0 the
            boundary HEALS to a flat complete leaf (no remnant).
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

def flamm(r, M):                      # exterior profile, r>=2M
    return 2*np.sqrt(2*M*(r-2*M))

def collapse_profile(R_star, M, rmax=12.0, n=400):
    a2 = R_star**3/(2*M)
    a = np.sqrt(a2)
    r_in  = np.linspace(0, R_star, n)
    w_s   = flamm(R_star, M)                      # exterior value at surface
    w_in  = w_s + np.sqrt(a2 - R_star**2) - np.sqrt(np.clip(a2 - r_in**2, 0, None))
    r_out = np.linspace(R_star, rmax, n)
    w_out = flamm(r_out, M)
    return np.concatenate([r_in, r_out]), np.concatenate([w_in, w_out]), a

# ---------------- collapse: boundary forms ----------------
M = 1.0
Rs_list = [6.0, 4.0, 3.0, 2.5, 2.1, 2.001]
fig, (axc, axe) = plt.subplots(1, 2, figsize=(13,5.2))
colors = plt.cm.viridis(np.linspace(0,0.9,len(Rs_list)))
for Rs, c in zip(Rs_list, colors):
    r, w, a = collapse_profile(Rs, M)
    axc.plot(r, w, color=c, lw=1.8, label=f'R*={Rs:.3g}M  (R*/2M={Rs/2:.2g})')
    axc.plot([Rs],[flamm(Rs,M)],'o',color=c,ms=4)
axc.axvline(2*M, color='red', ls=':', lw=1.2, label='throat r=2M')
axc.set_title('COLLAPSE: leaf complete (no boundary) until R*=2M,\nthen throat forms and interior pinches off-leaf')
axc.set_xlabel('areal radius r'); axc.set_ylabel('embedding height w (E^4 4th axis)')
axc.legend(fontsize=7.5, loc='upper left'); axc.grid(alpha=0.3); axc.set_xlim(0,12)

# pinch quantifier: neck "openness" = exterior tangent slope at surface (-> inf at R*=2M)
print("COLLAPSE — boundary forms as R*->2M:")
for Rs in Rs_list:
    slope = np.sqrt(2*M/(Rs-2*M))
    print(f"  R*={Rs:6.3f}M  exterior throat-tangent dw/dr|_R* = {slope:8.2f}  "
          f"(-> infinity = pinch) ; complete leaf: {'yes' if Rs>2*M else 'PINCHED'}")

# ---------------- evaporation: boundary closes/heals ----------------
M_list = [1.0, 0.6, 0.3, 0.1, 0.0]
colors2 = plt.cm.plasma(np.linspace(0,0.85,len(M_list)))
print("\nEVAPORATION — throat shrinks and heals as M->0:")
for Mv, c in zip(M_list, colors2):
    if Mv == 0:
        r = np.linspace(0,12,200); w = np.zeros_like(r)
        axe.plot(r, w, color=c, lw=2.4, label='M=0: flat, healed (no remnant)')
    else:
        r = np.linspace(2*Mv, 12, 300); w = flamm(r, Mv)
        axe.plot(r, w, color=c, lw=1.8, label=f'M={Mv:.2g}  throat r={2*Mv:.2g}, A/4={4*np.pi*Mv**2:.2f}')
        axe.plot([2*Mv],[0],'o',color=c,ms=5)
    A4 = 4*np.pi*Mv**2
    print(f"  M={Mv:4.2f}  throat radius={2*Mv:5.2f}  A/4={A4:7.3f}  "
          f"{'HEALED (complete flat leaf)' if Mv==0 else 'boundary present'}")
axe.set_title('EVAPORATION: throat radius 2M shrinks,\nboundary heals to flat complete leaf at M->0')
axe.set_xlabel('areal radius r'); axe.set_ylabel('embedding height w')
axe.legend(fontsize=8, loc='upper right'); axe.grid(alpha=0.3); axe.set_xlim(0,12)
fig.tight_layout(); fig.savefig('boundary_evolution_ko.png', dpi=130)
print("\nsaved boundary_evolution_ko.png")
print("\nUnified picture: boundary ABSENT -> FORMS at horizon crossing (R*=2M, interior off-leaf)")
print("                 -> SHRINKS during evaporation (throat 2M ->0) -> HEALS flat at M=0.")
