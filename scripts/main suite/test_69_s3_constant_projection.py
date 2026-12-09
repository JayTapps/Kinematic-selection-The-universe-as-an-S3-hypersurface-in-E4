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
test_69_s3_constant_projection.py -- the curved-sphere (S^3) version of
test_68: the homogeneous residue of the second-order scalar sector, computed
with genuine hyperspherical harmonics and projected onto the five constant
transverse-traceless tensors of test_67 (the Bianchi IX directions).

Setup: unit S^3 in R^4, left-invariant orthonormal frame e_1,e_2,e_3;
scalar harmonics = restrictions of harmonic homogeneous polynomials of
degree n (eigenvalue n(n+2), multiplicity (n+1)^2). For a scalar mode f the
second-order traceless content is S = tracefree( grad f  x  grad f ) in
frame components; its homogeneous part is the projection onto the constant
frame tensors T_a (a = 1..5, orthonormal, tr T_a T_b = delta).

Claims under test (Paper IV Sec. 4 refinement, curved case):
  (A) a single harmonic leaves a NONZERO constant projection -- the per-mode
      Bianchi-type shadow exists on the sphere too;
  (B) summing |grad Y x grad Y| over a FULL multiplet (the exact meaning of
      'isotropic ensemble' on the closed sphere) kills the traceless part
      IDENTICALLY -- pointwise, not just on average;
  (C) a random realization within a multiplet leaves a mean-zero residual
      with finite rms -- exact at multiplet level, statistical per
      realization, as stated in the paper.
"""
import numpy as np

rng = np.random.default_rng(69)
PASS = True

# ---------------------------------------------------------------- geometry
def frame(q):
    """left-invariant orthonormal tangent frame at q in S^3 (quaternion units)."""
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    e1 = np.stack([-x,  w,  z, -y], axis=-1)
    e2 = np.stack([-y, -z,  w,  x], axis=-1)
    e3 = np.stack([-z,  y, -x,  w], axis=-1)
    return e1, e2, e3

def frame_grad(q, grad_amb):
    """frame components of the tangential gradient (ambient grad projected)."""
    rad = np.sum(q * grad_amb, axis=-1, keepdims=True)
    g = grad_amb - rad * q
    e1, e2, e3 = frame(q)
    return np.stack([np.sum(e * g, axis=-1) for e in (e1, e2, e3)], axis=-1)

# five constant traceless frame tensors, orthonormal under tr(AB)
T = []
D = np.zeros((3, 3)); D[0, 0], D[1, 1] = 1, -1; T.append(D / np.sqrt(2))
D = np.zeros((3, 3)); D[0, 0], D[1, 1], D[2, 2] = 1, 1, -2; T.append(D / np.sqrt(6))
for (i, j) in [(0, 1), (0, 2), (1, 2)]:
    D = np.zeros((3, 3)); D[i, j] = D[j, i] = 1; T.append(D / np.sqrt(2))
T = np.array(T)                     # (5,3,3)

def S_frame(gf):
    """tracefree(gf x gf) pointwise, gf shape (N,3) -> (N,3,3)."""
    outer = gf[:, :, None] * gf[:, None, :]
    tr = np.trace(outer, axis1=1, axis2=2)
    return outer - tr[:, None, None] * np.eye(3) / 3.0

def project(q, grad_amb):
    """5-vector of volume-averaged projections onto T_a, and <|grad f|^2>."""
    gf = frame_grad(q, grad_amb)
    S = S_frame(gf)
    P = np.array([np.mean(np.sum(Ta * S, axis=(1, 2))) for Ta in T])
    return P, np.mean(np.sum(gf * gf, axis=-1))

# MC points on S^3
Npts = 400_000
q = rng.normal(size=(Npts, 4)); q /= np.linalg.norm(q, axis=1)[:, None]

# ---------------------------------------------------------- harmonic modes
# degree-2 harmonics: f = q^T A q, A traceless symmetric 4x4 (9 of them)
def quad_basis():
    A = []
    d = np.zeros((4, 4)); d[0,0], d[1,1] = 1, -1;               A.append(d/np.sqrt(2))
    d = np.zeros((4, 4)); d[0,0], d[1,1], d[2,2] = 1, 1, -2;    A.append(d/np.sqrt(6))
    d = np.zeros((4, 4)); d[0,0],d[1,1],d[2,2],d[3,3] = 1,1,1,-3; A.append(d/np.sqrt(12))
    for i in range(4):
        for j in range(i+1, 4):
            d = np.zeros((4, 4)); d[i, j] = d[j, i] = 1; A.append(d/np.sqrt(2))
    return np.array(A)              # (9,4,4)

AB = quad_basis()
def f_quad(q, A):     return np.einsum('ni,ij,nj->n', q, A, q)
def grad_quad(q, A):  return 2.0 * np.einsum('ij,nj->ni', A, q)

# ---- (A) single-mode shadow on S^3 ------------------------------------------
A1 = AB[5]                                   # f = sqrt(2) w x  (harmonic)
P1, gp1 = project(q, grad_quad(q, A1))
mc_err = np.sqrt(2.0/3.0) * gp1 / np.sqrt(Npts)          # crude scale for MC noise
ok_A = np.linalg.norm(P1) > 20 * mc_err
PASS &= ok_A
print("(A) single degree-2 harmonic (f ~ wx):")
print(f"    projection 5-vector P = {np.round(P1, 5)}")
print(f"    |P| / <|grad f|^2>    = {np.linalg.norm(P1)/gp1:.4f}"
      f"   (flat single-mode analog sqrt(2/3) = 0.8165)   "
      f"{'PASS' if ok_A else 'FAIL'}  -- the per-mode shadow exists on S^3.")

# ---- (B) full-multiplet cancellation is EXACT (pointwise) -------------------
qs = rng.normal(size=(2000, 4)); qs /= np.linalg.norm(qs, axis=1)[:, None]
# n = 1: the four coordinate functions
Ssum = np.zeros((2000, 3, 3))
for a in range(4):
    ga = np.zeros((2000, 4)); ga[:, a] = 1.0
    Ssum += S_frame(frame_grad(qs, ga))
m1 = np.max(np.abs(Ssum))
# n = 2: the nine quadratic harmonics
Ssum = np.zeros((2000, 3, 3))
for A in AB:
    Ssum += S_frame(frame_grad(qs, grad_quad(qs, A)))
m2 = np.max(np.abs(Ssum))
ok_B = m1 < 1e-12 and m2 < 1e-12
PASS &= ok_B
print("(B) full-multiplet sums, pointwise max |tracefree part|:")
print(f"    n=1 (4 modes): {m1:.3e}    n=2 (9 modes): {m2:.3e}   "
      f"{'PASS' if ok_B else 'FAIL'}")
print("    -> on the closed sphere the 'isotropic ensemble' is exact and"
      "\n       finite: uniform weight over a multiplet kills the homogeneous"
      "\n       shear identically, pointwise, before any volume average.")

# ---- (C) random realizations: mean zero, finite rms -------------------------
Nreal, Ps, gps = 300, [], []
for _ in range(Nreal):
    c = rng.normal(size=9)
    A = np.tensordot(c, AB, axes=(0, 0))
    P, gp = project(q[:100_000], grad_quad(q[:100_000], A))
    Ps.append(P); gps.append(gp)
Ps = np.array(Ps); gbar = np.mean(gps)
mean_norm = np.linalg.norm(np.mean(Ps, axis=0)) / gbar
rms = np.sqrt(np.mean(np.sum(Ps**2, axis=1))) / gbar
ok_C = mean_norm < 3 * rms / np.sqrt(Nreal) and rms > 0.01
PASS &= ok_C
print(f"(C) {Nreal} random n=2 realizations:")
print(f"    |mean P| / <|grad f|^2> = {mean_norm:.4f}  (consistent with 0)")
print(f"    rms |P| / <|grad f|^2>  = {rms:.4f}"
      f"   (flat random-walk analog sqrt(2/3)/sqrt(9) = 0.272)   "
      f"{'PASS' if ok_C else 'FAIL'}")

print(f"\n{'PASS' if PASS else 'FAIL'}: curved-sphere status of the "
      "homogeneous residue confirmed --\nper-mode shadow present; full-"
      "multiplet (exact-isotropy) cancellation identical,\npointwise; single "
      "realizations mean-zero with finite rms. The zero-average\ncondition is "
      "exact at multiplet level and statistical per realization, as\nstated "
      "in Paper IV Sec. 4; the flat-patch estimate of test_68 is the "
      "correct\nlarge-multiplicity limit.")
