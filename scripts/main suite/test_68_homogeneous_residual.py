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
test_68_homogeneous_residual.py -- size of the statistical residue in the
homogeneous (constant / Bianchi-direction) shear sourced by the second-order
scalar sector.

Claim under test (Paper IV Sec. 4, refinement paragraph):
  A single scalar mode f = a cos(k.x + phi) sources a constant traceless piece
      DC[ tracefree(df x df) ] = (a^2 k^2 / 2) * tracefree(khat x khat),
  which does NOT vanish per realization; it vanishes only in ensemble average
  under isotropy. The weights are positive, so cancellation is purely
  directional: for N independent modes the realization residual is a random
  walk in the 5-dim space of constant traceless tensors,
      |S|_F / Sum_i w_i  =  sqrt(2/3) / sqrt(N)   (equal weights, rms),
  i.e. modes of wavelength lam volume-averaged over a region of size L leave
      residual ~ <|grad f|^2> * (lam/L)^{3/2}.

Checks:
  (1) single-mode DC matches the analytic value on a periodic grid (exact);
  (2) cross-mode terms contribute exactly zero DC on the torus (exact);
  (3) random-walk law: exponent -1/2 and prefactor sqrt(2/3) over an N-sweep.
Then the physical translation at A_s = 2.1e-9.
"""
import numpy as np

rng = np.random.default_rng(68)
PASS = True

def tracefree(M):
    return M - np.trace(M) / 3.0 * np.eye(3)

def fnorm(M):
    return np.sqrt(np.sum(M * M))

# ---------------------------------------------------------------- grid setup
Ng, L = 48, 2.0 * np.pi
x = np.arange(Ng) * (L / Ng)
X, Y, Z = np.meshgrid(x, x, x, indexing="ij")

def grid_dc(modes):
    """volume-average of tracefree(grad f x grad f) for lattice modes
    [(a, kvec(int), phi), ...] using exact analytic gradients."""
    S = np.zeros((3, 3))
    G = [np.zeros_like(X), np.zeros_like(X), np.zeros_like(X)]
    for a, kv, ph in modes:
        arg = kv[0] * X + kv[1] * Y + kv[2] * Z + ph
        s = np.sin(arg)
        for i in range(3):
            G[i] += -a * kv[i] * s
    for i in range(3):
        for j in range(3):
            S[i, j] = np.mean(G[i] * G[j])
    return tracefree(S)

# ---- (1) single mode: grid average vs analytic ------------------------------
a1, kv1, ph1 = 0.37, np.array([3, 1, -2]), 0.83
dc_grid = grid_dc([(a1, kv1, ph1)])
dc_exact = tracefree(0.5 * a1**2 * np.outer(kv1, kv1))
e1 = fnorm(dc_grid - dc_exact)
ok1 = e1 < 1e-12
PASS &= ok1
print(f"(1) single-mode DC vs analytic:  |diff|_F = {e1:.3e}   "
      f"{'PASS' if ok1 else 'FAIL'}")

# ---- (2) cross terms: multi-mode grid vs incoherent mode-sum ---------------
modes, used = [], set()
def canon(kv):
    t = tuple(kv)
    for c in t:
        if c != 0:
            return t if c > 0 else tuple(-k for k in kv)
    return t
while len(modes) < 20:
    kv = rng.integers(-6, 7, 3)
    if not kv.any() or 2 * np.abs(kv).max() >= Ng or canon(kv) in used:
        continue
    used.add(canon(kv))
    modes.append((rng.uniform(0.05, 0.4), kv, rng.uniform(0, 2 * np.pi)))
pred = sum(tracefree(0.5 * a**2 * np.outer(kv, kv)) for a, kv, _ in modes)
e2 = fnorm(grid_dc(modes) - pred)
ok2 = e2 < 1e-12
PASS &= ok2
print(f"(2) 20-mode grid DC vs mode-sum: |diff|_F = {e2:.3e}   "
      f"{'PASS' if ok2 else 'FAIL'}"
      "\n    -> cross-mode terms leave exactly zero DC on the torus;"
      " the residue is the incoherent single-mode sum.")

# ---- (3) random-walk law over N ---------------------------------------------
print("(3) directional random walk, equal weights (rms over 600 trials):")
print("      N      residual R = |S|/Sum w      sqrt(2/3)/sqrt(N)")
Ns, ratios = [4, 16, 64, 256, 1024, 4096], []
for N in Ns:
    vals = []
    for _ in range(600):
        k = rng.normal(size=(N, 3))
        k /= np.linalg.norm(k, axis=1)[:, None]
        S = np.zeros((3, 3))
        for i in range(N):
            S += tracefree(np.outer(k[i], k[i]))
        vals.append(fnorm(S) / N)
    R = np.sqrt(np.mean(np.square(vals)))
    ref = np.sqrt(2.0 / 3.0) / np.sqrt(N)
    ratios.append(R / ref)
    print(f"   {N:6d}      {R:.5e}              {ref:.5e}")
slope = np.polyfit(np.log(Ns), np.log([r * np.sqrt(2/3)/np.sqrt(n)
                                       for r, n in zip(ratios, Ns)]), 1)[0]
ok3 = abs(slope + 0.5) < 0.05 and all(abs(r - 1) < 0.10 for r in ratios)
PASS &= ok3
print(f"    fitted exponent = {slope:+.3f}  (target -0.500);  "
      f"prefactor/sqrt(2/3) in [{min(ratios):.3f}, {max(ratios):.3f}]   "
      f"{'PASS' if ok3 else 'FAIL'}")

# ---- physical translation ----------------------------------------------------
As = 2.1e-9
c0 = np.sqrt(2.0 / 3.0)
print("\nPhysical translation (A_s = 2.1e-9, scale-invariant band logic):")
print(f"  per-log-band gradient power ~ A_s; residual = sqrt(2/3)*A_s/sqrt(N_band)")
for lab, N in [("horizon band (lam ~ L_H)", 4),
               ("lam = L_H/10  (N ~ 10^3)", 1000),
               ("lam = L_H/100 (N ~ 10^6)", 10**6)]:
    print(f"    {lab:28s}: residual ~ {c0*As/np.sqrt(N):.1e}")
q1 = np.sqrt(As)
print(f"  first-order metric quadrupole ~ sqrt(A_s) = {q1:.1e}"
      f"  ->  max residual sits {np.log10(q1/(c0*As/2)):.1f} orders below it")
print("  NOTE: this is a metric-level amplitude in a realization, largely"
      "\n  frozen/gauge at super-horizon; its conversion to a physical shear"
      "\n  sigma/H needs the time-dependent second-order CPT (the gauge-matched"
      "\n  split, Paper IV Sec. 7). It is standard second-order GR content --"
      "\n  dressing -- not a persistent Bianchi background; the filter's"
      "\n  exclusion targets the latter at order one.")

print(f"\n{'PASS' if PASS else 'FAIL'}: homogeneous residue = incoherent "
      "single-mode sum, size sqrt(2/3)*<|grad f|^2>/sqrt(N) ~ (lam/L)^(3/2),"
      "\nmaximal ~ A_s ~ 2e-9 from the few horizon-scale modes: exact-at-order-"
      "one, statistical-at-second-order, as stated in Paper IV Sec. 4.")
