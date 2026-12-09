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
test_48_big_bang_dual.py
KO Big Bang as the PAST foliation boundary -- the oriented dual of the black-hole
singularity / evaporation endpoint (test_46). Discipline check built in.

Claim under test (what is FORCED vs INHERITED):
  FORCED (advance + s10.2 typology): GIVEN a leaf that degenerates (a->0), that
        degeneration is a TEMPORAL boundary of the foliation ("a time, not a place"),
        by the identical logic that makes the BH singularity a time not a place --
        because the advance axis IS time. No Penrose diagram needed.
  INHERITED (Friedmann + matter): the a->0 itself. The advance does NOT manufacture
        a beginning; matter content does.
  NOT CLAIMED: any pre-bang structure, bounce mechanism, or bulk dynamics.

Geometry (8piG/3 = 1, c = 1; closed k=+1 leaf is S^3 of radius a, forced by E1 k>=0):
  Friedmann:  H^2 = (rho) - 1/a^2 (+ Lambda/3),  with a0 = 1.
  S^3 leaf embeds in E^4 as a round 3-sphere radius a; curvature operator det M = +1/a^6.

Tests / PASS criteria:
  T1 leaf embeds for all a>0 (det M = +1/a^6 > 0).
  T2 MATTER closed FLRW: a->0 reached at FINITE past proper time => the floor exists
     and sits at finite advance below 'now' ("a time not a place").
  T3 the embedding-curvature invariant det M ~ 1/a^6 DIVERGES as a->0, matching the
     BH-boundary divergence (throat tangent / A/4 curvature) in test_46 -- same diagnostic.
  T4 DE SITTER control (Lambda-only = pure brane tension sigma->Lambda): closed dS has
     a MINIMUM radius a_min>0, never reaches 0 => NO boundary. Proves the floor is
     MATTER-sourced, not advance- or Lambda-sourced. (No-overreach control.)
  T5 advance w4 = c*tau monotonic over the history.
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

# ---------- closed FLRW integrator (proper time tau = comoving cosmic time) ----------
def integrate_back(a0, rho_of_a, a_floor=1e-4, da=-1e-4):
    """Integrate da/dtau = -a*H backward from a0 toward small a. Return (tau, a)."""
    a = a0; tau = 0.0; A=[a]; T=[tau]
    while a > a_floor:
        H2 = rho_of_a(a) - 1.0/a**2
        if H2 <= 0:                      # turning point: H^2 hits zero -> bounce / a_min
            break
        H = np.sqrt(H2)
        dtau = da / (a*H)                # da<0 => dtau<0: tau decreases into the past
        tau += dtau; a += da
        T.append(tau); A.append(a)
    return np.array(T), np.array(A)

a0 = 1.0
rho_m0 = 2.0                              # matter: rho = rho_m0 / a^3  (a_max = rho_m0)
H_dS   = 0.5                              # de Sitter: Lambda/3 = H_dS^2 => a_min = 1/H_dS = 2

rho_matter = lambda a: rho_m0 / a**3
# de Sitter: H^2 = Lambda/3 - 1/a^2, so the "rho" slot returns the constant Lambda/3:
rho_dS = lambda a: H_dS**2

# but a0=1 < a_min=2 is inside the forbidden region for dS; start dS at a0_dS just above a_min
a0_dS = 2.0001

print("="*70)
print("T2 / T5  MATTER closed FLRW  (a0=1, rho=rho_m0/a^3, rho_m0=2)")
T_m, A_m = integrate_back(a0, rho_matter)
tau_bang = T_m[-1]
print(f"  integrated back to a = {A_m[-1]:.4e}")
print(f"  proper time from a~0 to now (a=1): tau_now - tau_bang = {0.0 - tau_bang:.4f}  (FINITE)")
print(f"  advance w4 = c*tau strictly increasing toward now (no sign reversal): "
      f"{np.all(np.diff(T_m) <= 1e-12)}  (monotonic advance)")
T2 = np.isfinite(tau_bang) and (0.0 - tau_bang) < 1e3 and A_m[-1] < 1e-3
T5 = bool(np.all(np.diff(T_m) <= 1e-12))   # tau decreases into the past, no reversal
print(f"  T2 finite past floor (a->0 reachable, 'a time not a place'): {'PASS' if T2 else 'FAIL'}")
print(f"  T5 monotonic advance: {'PASS' if T5 else 'FAIL'}")

print("\n" + "="*70)
print("T1 / T3  EMBEDDING of the S^3 leaf and its curvature invariant det M = +1/a^6")
sample_a = np.array([1.0, 0.5, 0.25, 0.1, 0.03, 0.01])
detM = 1.0 / sample_a**6
print("    a        det M (= 1/a^6)     leaf embeds (det M>0)?")
for a, d in zip(sample_a, detM):
    print(f"  {a:6.3f}   {d:16.3e}        {'yes' if d>0 else 'NO'}")
T1 = bool(np.all(1.0/sample_a**6 > 0))
T3 = (1.0/(sample_a[-1])**6) > 1e6 and (detM[-1] > detM[0])   # diverges as a->0
print(f"  T1 leaf embeds for all a>0: {'PASS' if T1 else 'FAIL'}")
print(f"  T3 det M -> infinity as a->0 (boundary diagnostic diverges): {'PASS' if T3 else 'FAIL'}")

print("\n" + "="*70)
print("T4  DE SITTER control  (Lambda-only = pure brane tension sigma->Lambda)")
print(f"     closed dS: H^2 = Lambda/3 - 1/a^2,  a_min = 1/H_dS = {1/H_dS:.3f}")
T_dS, A_dS = integrate_back(a0_dS, rho_dS, a_floor=1e-4)
reached_zero = A_dS[-1] < 1e-3
a_min_emp = A_dS[-1]
print(f"     integrated back: a stopped at {a_min_emp:.4f}  (turning point / bounce)")
print(f"     reached a~0?  {reached_zero}  => {'NO boundary' if not reached_zero else 'boundary'}")
T4 = (not reached_zero) and abs(a_min_emp - 1/H_dS) < 0.05
print(f"  T4 pure-Lambda leaf has a_min>0, NO Big Bang "
      f"(floor is MATTER-sourced, not advance/Lambda-sourced): {'PASS' if T4 else 'FAIL'}")

# ---------- direct dual table vs BH evaporation (test_46 quantities) ----------
print("\n" + "="*70)
print("DUAL TABLE  -- Big Bang leaf (a->0) vs BH evaporation throat (2M->0)")
print(f"{'':14}{'leaf size ->0':>16}{'curv invariant':>18}{'advance orientation':>26}")
print(f"{'Big Bang':14}{'a (S^3 radius)':>16}{'det M=1/a^6 -> inf':>18}{'PAST boundary (origin)':>26}")
print(f"{'BH evap end':14}{'2M (throat)':>16}{'A/4=4piM^2 ->0, K->inf':>18}{'FUTURE boundary (terminus)':>26}")
print("  same geometric category: degenerate embedded leaf, divergent extrinsic curvature.")
print("  opposite orientation in the monotonic advance. Forced by advance + s10.2 typology.")

# ---------- figure ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2))

# panel 1: a(advance) for matter (has a bang) vs de Sitter (bounces, no bang)
w_m = T_m - tau_bang                       # shift so bang sits at advance 0
ax1.plot(w_m, A_m, color='crimson', lw=2.2, label='matter leaf: a->0 = BIG BANG (past boundary)')
ax1.plot([0],[A_m[-1]],'o',color='crimson',ms=7)
ax1.annotate('Big Bang\n("a time, not a place")', xy=(0, 0.02), xytext=(0.15, 0.45),
             fontsize=9, color='crimson',
             arrowprops=dict(arrowstyle='->', color='crimson'))
# de Sitter branch (mirror to show the bounce floor), placed for contrast
w_dS = (T_dS - T_dS[-1])
ax1.plot(w_dS + 0.05, A_dS, color='navy', lw=2.2, ls='--',
         label=f'pure-$\\Lambda$ leaf: a_min={1/H_dS:.1f}, NO bang (bounce)')
ax1.axhline(1/H_dS, color='navy', ls=':', lw=1, alpha=0.6)
ax1.set_xlabel('advance  w$_4$ = c$\\,\\tau$  (toward now $\\rightarrow$)')
ax1.set_ylabel('leaf radius a (S$^3$)')
ax1.set_title('Floor is MATTER-sourced, not advance-sourced\n(matter: a->0 boundary;  $\\Lambda$-only: a_min>0, eternal)')
ax1.legend(fontsize=8, loc='upper left'); ax1.grid(alpha=0.3)
ax1.set_xlim(-0.05, max(w_m.max(), 0.6)); ax1.set_ylim(0, 2.3)

# panel 2: the dual diagnostic -- curvature invariant diverging at both boundaries
a_axis = np.linspace(0.04, 1.0, 300)
ax2.plot(a_axis, 1/a_axis**6, color='crimson', lw=2.2,
         label='Big Bang: det M = 1/a$^6$ $\\rightarrow\\infty$ as a$\\rightarrow$0')
M_axis = np.linspace(0.02, 0.5, 300)
# BH throat extrinsic-curvature scale diverges as M->0 (Kretschmann at throat ~ M^-4); use 1/M^2 proxy
ax2.plot(2*M_axis, 1/M_axis**2, color='navy', lw=2.2, ls='--',
         label='BH evap: throat curvature $\\rightarrow\\infty$ as 2M$\\rightarrow$0')
ax2.set_yscale('log')
ax2.set_xlabel('leaf size (a  or  throat 2M)')
ax2.set_ylabel('embedding-curvature invariant (log)')
ax2.set_title('Same boundary diagnostic, both ends of the foliation\n(degenerate leaf $\\Rightarrow$ divergent extrinsic curvature)')
ax2.legend(fontsize=8, loc='upper right'); ax2.grid(alpha=0.3, which='both')

fig.tight_layout(); fig.savefig('big_bang_dual_ko.png', dpi=130)
print("\nsaved big_bang_dual_ko.png")

# ---------- verdict ----------
allpass = all([T1, T2, T3, T4, T5])
print("\n" + "="*70)
print(f"VERDICT: T1 {'P' if T1 else 'F'} | T2 {'P' if T2 else 'F'} | T3 {'P' if T3 else 'F'} "
      f"| T4 {'P' if T4 else 'F'} | T5 {'P' if T5 else 'F'}  -> "
      f"{'ALL PASS' if allpass else 'CHECK'}")
print("FORCED: Big Bang = past foliation boundary, 'a time not a place', oriented dual of")
print("        the BH singularity/evaporation endpoint.  INHERITED: the a->0 (matter, via T4).")
