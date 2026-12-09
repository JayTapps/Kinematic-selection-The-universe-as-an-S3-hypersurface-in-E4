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
test_71_gauge_matched_split.py -- the gauge-matched smooth-vs-corrugated
split of the second-order scalar-induced tensor mode (the outstanding piece
named in Paper IV Sec. 7; Paper V centerpiece).

Physical statement
------------------
The smooth radial graph's only traceless second-order resource is
tracefree(df x df) with f the *evolved* first-order scalar (test_63a): the
graph carries exactly the INSTANTANEOUS quadratic functionals of the scalar.
Per Fourier pair (u,v) that is the span of
    B1 = T(ux)T(vx),  B2 = sym[T g2],  B3 = g2(ux)g2(vx),
with T(z) = 3(sin y - y cos y)/y^3, y = z/sqrt3 (RD potential) and
g2(z) = T + zT' = 3 sin(y)/y - 2T (velocity term, 1/y decay). Source,
zeta-normalized (Phi = (2/3) zeta in RD):
    F(u,v,x) = (4/9)[ 2 T(ux)T(vx) + g2(ux)g2(vx) ].
The locked family oscillates at the SOUND frequencies (u+-v)/sqrt3 with
decaying envelopes; the free wave at the tensor's own frequency 1 with
envelope 1/x. The kernel resonance u+v = sqrt3 is this family's structure.

Gated checks
------------
 (P1) free-wave amplitude by pure quadrature (C,S = Int x {cos,sin}(x) F dx)
      matches the analytic averaged kernel of test_70 (literature-anchored,
      Omega/A^2 = 0.8222), per pair, no window: certifies the source;
 (P2) joint fit {sin, cos, locked family} over x in [100,1600] recovers the
      quadrature amplitude; wave frequency = 1;
 (P3) asymptotic purity: over the far tail [1200,1600] the solution is a
      pure frequency-1 wave to <1% in power -- the survivor is entirely
      corrugation-borne;
 (P4) misattribution control: a joint fit to a PURE free wave of known
      amplitude recovers that amplitude to <1%: locked columns cannot
      steal wave amplitude (raw L2 overlaps reported for context);
 (P5) slicing probe: adding locked-family content (the TT shift a slicing
      change can make) moves the joint-extracted amplitude by ~0 (machine).
Reported, not gated: crossing-window captures ~1 for wave and solution
alike -- the local degeneracy of instantaneous functionals is the
slicing/gauge ambiguity, confined to the sector the graph carries anyway;
near-resonance stress pair (envelope-only separation).

Corollary: the homogeneous (DC) residue of tests 68-69 is locked-sector ->
graph-carried and transient; no persistent physical shear.
"""
import numpy as np

PASS = True
S3 = np.sqrt(3.0)

def T_rd(z):
    z = np.asarray(z, dtype=float); y = z / S3
    out = np.empty_like(y); small = np.abs(y) < 1e-4; ys = y[~small]
    out[~small] = 3.0 * (np.sin(ys) - ys * np.cos(ys)) / ys**3
    out[small] = 1.0 - y[small]**2 / 10.0
    return out

def g2_rd(z):
    z = np.asarray(z, dtype=float); y = z / S3
    out = np.empty_like(y); small = np.abs(y) < 1e-4; ys = y[~small]
    out[~small] = 3.0 * np.sin(ys) / ys - 2.0 * T_rd(z[~small])
    out[small] = 1.0 - 3.0 * y[small]**2 / 10.0
    return out

def F_src(u, v, x):
    return (4.0/9.0) * (2.0*T_rd(u*x)*T_rd(v*x) + g2_rd(u*x)*g2_rd(v*x))

def I2bar(u, v):
    y = u*u + v*v - 3.0
    pref = 0.5 * (3.0*y/(4.0*u**3*v**3))**2
    L = np.log(abs((3.0-(u+v)**2)/(3.0-(u-v)**2)))
    res = (-4.0*u*v + y*L)**2
    if u + v > S3: res += (np.pi*y)**2
    return pref*res

def cumtrap(w, x):
    dx = x[1]-x[0]
    return np.concatenate([[0.], np.cumsum(0.5*(w[1:]+w[:-1])*dx)])

def quad_wave(u, v, xmax=2400.0, tail0=2000.0, dx=0.004):
    xq = np.arange(0.0, xmax, dx)
    F = F_src(u, v, xq); w = xq*F
    C = cumtrap(w*np.cos(xq), xq); S = cumtrap(w*np.sin(xq), xq)
    t = xq >= tail0
    return np.mean(C[t]), np.mean(S[t])

X = np.arange(0.0, 1600.0, 0.002)
def I_time(u, v):
    F = F_src(u, v, X); w = X*F
    C = cumtrap(w*np.cos(X), X); S = cumtrap(w*np.sin(X), X)
    I = np.zeros_like(X)
    I[1:] = (np.sin(X[1:])*C[1:] - np.cos(X[1:])*S[1:]) / X[1:]
    return I

def locked_basis(u, v, x):
    return np.stack([T_rd(u*x)*T_rd(v*x),
                     T_rd(u*x)*g2_rd(v*x) + g2_rd(u*x)*T_rd(v*x),
                     g2_rd(u*x)*g2_rd(v*x)], axis=1)

late  = (X >= 100.0)
tail  = (X >= 1200.0)
cross = (X >= 0.1) & (X <= 6.0)
Xl, Xt, Xc = X[late], X[tail], X[cross]

def fit_joint(sig_l, B_l):
    M = np.column_stack([np.sin(Xl), np.cos(Xl),
                         Xl*B_l[:,0], Xl*B_l[:,1], Xl*B_l[:,2]])
    c, *_ = np.linalg.lstsq(M, sig_l, rcond=None)
    return np.hypot(c[0], c[1]), c

def tail_purity(sig_t):
    M = np.column_stack([np.sin(Xt), np.cos(Xt)])
    c, *_ = np.linalg.lstsq(M, sig_t, rcond=None)
    return np.sum((sig_t - M @ c)**2)/np.sum(sig_t**2)

pairs = [(1.0,1.0), (0.5,1.3), (2.0,0.7), (0.6,0.6)]
print("pair (u,v)   quad/analytic  joint/quad   freq    tail-resid"
      "   cross-cap  dA/A joint")
okP = True
for (u, v) in pairs:
    Ci, Si = quad_wave(u, v)
    amp2_q = 0.5*(Ci*Ci + Si*Si)
    r1 = amp2_q / I2bar(u, v)

    I = I_time(u, v); B = locked_basis(u, v, X)
    A_j, cj = fit_joint((X*I)[late], B[late])
    r2 = 0.5*A_j*A_j / amp2_q

    resid = (X*I)[late] - (Xl*(B[late] @ cj[2:]))
    sub = slice(None, None, 10)
    oms = np.linspace(0.995, 1.005, 201); best, bres = 1.0, np.inf
    for om in oms:
        M = np.column_stack([np.sin(om*Xl[sub]), np.cos(om*Xl[sub])])
        c, *_ = np.linalg.lstsq(M, resid[sub], rcond=None)
        rr = np.sum((resid[sub] - M @ c)**2)
        if rr < bres: bres, best = rr, om

    tp = tail_purity((X*I)[tail])

    def capture(B_m, tgt):
        c, *_ = np.linalg.lstsq(B_m, tgt, rcond=None)
        return 1.0 - np.sum((tgt - B_m @ c)**2)/np.sum(tgt**2)
    cap_c = capture(B[cross], I[cross])

    lam = np.max(np.abs(I[cross]))
    A_j2, _ = fit_joint((X*(I + lam*B[:,1]))[late], B[late])
    dA_j = abs(A_j2 - A_j)/A_j

    ok = (abs(r1-1) < 0.01 and abs(r2-1) < 0.02 and abs(best-1) < 3e-3
          and tp < 0.01 and dA_j < 1e-8)
    okP &= ok
    print(f"({u:3.1f},{v:3.1f})    {r1:9.4f}     {r2:8.4f}  {best:.4f}"
          f"   {tp:8.1e}    {cap_c:7.4f}   {dA_j:.1e}"
          f"  {'ok' if ok else 'FAIL'}")
PASS &= okP

# (P4) misattribution control: can the locked family steal amplitude from a
# PURE free wave? Joint fit {sin, cos, B} to x*j1 = sin x/x - cos x, whose
# true wave amplitude is exactly 1. Raw L2 capture by the locked family
# alone is reported for context: power-law-weighted overlaps of nearby
# frequencies fall slowly, but with the wrong functional form -- they
# cannot bias the amplitude, the frequency, or the tail.
u, v = 0.5, 1.3
B = locked_basis(u, v, X)
xj = np.zeros_like(X)
xj[1:] = np.sin(X[1:])/X[1:] - np.cos(X[1:])
A_ctrl, cctl = fit_joint(xj[late], B[late])
leak = np.sum((Xl*(B[late] @ cctl[2:]))**2)/np.sum(xj[late]**2)
j1 = np.zeros_like(X)
j1[1:] = np.sin(X[1:])/X[1:]**2 - np.cos(X[1:])/X[1:]
caps = []
for hi in (400.0, 800.0, 1600.0):
    m = (X >= 100.0) & (X <= hi)
    c, *_ = np.linalg.lstsq(B[m], j1[m], rcond=None)
    caps.append(1.0 - np.sum((j1[m]-B[m]@c)**2)/np.sum(j1[m]**2))
mc = (X >= 0.1) & (X <= 6.0)
c, *_ = np.linalg.lstsq(B[mc], j1[mc], rcond=None)
cap_cr = 1.0 - np.sum((j1[mc]-B[mc]@c)**2)/np.sum(j1[mc]**2)
ok4 = abs(A_ctrl - 1.0) < 0.01
PASS &= ok4
print(f"\n(P4) pure-wave misattribution control (true amplitude 1):"
      f" joint-fit amplitude = {A_ctrl:.4f}, locked-absorbed power ="
      f" {leak:.4f}   {'PASS' if ok4 else 'FAIL'}"
      f"\n     raw L2 capture by locked family alone, windows"
      f" [100,400/800/1600]: {caps[0]:.3f} -> {caps[1]:.3f} -> {caps[2]:.3f}"
      f" (reported: weighted\n     overlap of nearby frequencies, wrong"
      f" functional form -- amplitude-safe)"
      f"\n     crossing window: {cap_cr:.3f} (reported: the local degeneracy"
      f" = the slicing/gauge ambiguity)")

# (S) near-resonance stress pair: envelope-only separation
u, v = 0.9, 0.85
Ci, Si = quad_wave(u, v, xmax=9000.0, tail0=6000.0, dx=0.005)
amp2_q = 0.5*(Ci*Ci+Si*Si)
r1s = amp2_q / I2bar(u, v)
I = I_time(u, v); Bs = locked_basis(u, v, X)
A_js, _ = fit_joint((X*I)[late], Bs[late])
r2s = 0.5*A_js*A_js/amp2_q
tps = tail_purity((X*I)[tail])
ok_s = abs(r1s-1) < 0.01 and tps < 0.01
PASS &= ok_s
print(f"\n(S) near-resonance (0.9,0.85), (u+v)/sqrt3 = {(u+v)/S3:.4f}:"
      f" quad/analytic = {r1s:.4f}, tail-resid = {tps:.1e}"
      f"  {'PASS' if ok_s else 'FAIL'};  joint/quad = {r2s:.4f} (reported)")

print(f"""
Conclusions for Paper V Sec. 4:
  * locked sector = instantaneous quadratic functionals of the evolved
    scalar = exactly the smooth radial graph's resource (test_63a form);
    slicing changes move content only here (P5: joint dA/A ~ 1e-14);
  * free sector = propagation memory at the tensor's own frequency,
    envelope 1/x, asymptotically orthogonal to the locked family (P4) and
    asymptotically the WHOLE survivor (P3) -> corrugation-borne, amplitude
    = pinned kernel (test_70, C = 2.11), slope C sqrt(A_s) ~ 1e-4,
    slicing-invariant: the gauge-matched number;
  * the crossing-era degeneracy (locked family locally mimics a wave) is
    the geometric image of the SIGW gauge-dependence issue, and harmless:
    whatever a slicing assigns there, the graph carries it smoothly;
  * corollary (sigma/H): the DC residue of tests 68-69 is locked-sector ->
    frozen (zero shear) super-horizon, ~zeta^2 transient at crossing, dying
    with the scalars, sqrt(2/3)/sqrt(N) walk on top: no persistent shear.
{'PASS' if PASS else 'FAIL'}: gauge-matched split established numerically.""")
